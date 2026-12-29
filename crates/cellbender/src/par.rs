//! Threads for the model's elementwise work, with results that do not depend on the thread count
//! (docs/PLAN.md A5, H5 "Threads"): the work is cut into chunks fixed by the data's shape, never by the
//! number of threads; each chunk writes only its own outputs; any reduction across chunks is done
//! afterwards, in chunk order, on one thread.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

static THREADS: AtomicUsize = AtomicUsize::new(1);

/// The number of threads for the elementwise work (the products use OpenBLAS's own).
pub fn set_threads(n: usize) {
    THREADS.store(n.max(1), Ordering::Relaxed);
}

pub fn threads() -> usize {
    THREADS.load(Ordering::Relaxed)
}

extern "C" {
    fn mallopt(param: i32, value: i32) -> i32;
}

/// Keeps large allocations on the heap and freed memory in the process (glibc's `mallopt`:
/// `M_MMAP_THRESHOLD`, `M_TRIM_THRESHOLD`), so the model's per-step arrays of tens of megabytes reuse
/// memory instead of being mapped and faulted in afresh at every step.
pub fn keep_memory() {
    const M_TRIM_THRESHOLD: i32 = -1;
    const M_MMAP_THRESHOLD: i32 = -3;
    unsafe {
        mallopt(M_MMAP_THRESHOLD, 1 << 30);
        mallopt(M_TRIM_THRESHOLD, i32::MAX);
    }
}

/// A zeroed vector of `n` floats, filled in parallel. With [`keep_memory`], a vector freed earlier is
/// reused without being mapped (and faulted in) again; zeroing it is then the only cost.
pub fn zeros(n: usize) -> Vec<f32> {
    let mut v: Vec<f32> = Vec::with_capacity(n);
    // SAFETY: every element is written below before the vector is used
    unsafe { v.set_len(n) };
    const CHUNK: usize = 1 << 18;
    let sp = Shared::new(&mut v);
    for_each(n.div_ceil(CHUNK), |c| {
        let (a, e) = (c * CHUNK, ((c + 1) * CHUNK).min(n));
        unsafe { sp.slice(a, e - a) }.fill(0.0);
    });
    v
}

/// A job for the pool: `f(i)` for i in 0..n, the indices handed out by `next`.
struct Job {
    f: *const (dyn Fn(usize) + Sync),
    n: usize,
    next: Arc<AtomicUsize>,
}

unsafe impl Send for Job {}
unsafe impl Sync for Job {}

struct PoolState {
    job: Option<Arc<Job>>,
    generation: u64,
    busy: usize,
}

struct Pool {
    workers: usize,
    state: Mutex<PoolState>,
    work: Condvar,
    done: Condvar,
}

fn run(job: &Job) {
    loop {
        let i = job.next.fetch_add(1, Ordering::Relaxed);
        if i >= job.n {
            break;
        }
        // SAFETY: the job's closure outlives the job (for_each waits for every worker)
        unsafe { (*job.f)(i) };
    }
}

fn pool() -> &'static Pool {
    static POOL: OnceLock<&'static Pool> = OnceLock::new();
    POOL.get_or_init(|| {
        let workers = std::thread::available_parallelism().map_or(1, |n| n.get()).max(1) - 1;
        let p: &'static Pool = Box::leak(Box::new(Pool { workers, state: Mutex::new(PoolState { job: None, generation: 0, busy: 0 }), work: Condvar::new(), done: Condvar::new() }));
        for _ in 0..workers {
            std::thread::spawn(move || {
                let mut seen = 0u64;
                loop {
                    let job = {
                        let mut st = p.state.lock().unwrap();
                        while st.generation == seen || st.job.is_none() {
                            st = p.work.wait(st).unwrap();
                        }
                        seen = st.generation;
                        st.job.clone().unwrap()
                    };
                    run(&job);
                    let mut st = p.state.lock().unwrap();
                    st.busy -= 1;
                    if st.busy == 0 {
                        p.done.notify_all();
                    }
                }
            });
        }
        p
    })
}

/// Runs `f(i)` for every i in 0..n, on up to `threads()` threads (a persistent pool); `f` must touch only
/// what chunk `i` owns.
pub fn for_each<F: Fn(usize) + Sync>(n: usize, f: F) {
    let t = threads().min(n);
    if t <= 1 {
        for i in 0..n {
            f(i);
        }
        return;
    }
    let p = pool();
    let helpers = (t - 1).min(p.workers);
    if helpers == 0 {
        for i in 0..n {
            f(i);
        }
        return;
    }
    let fr: &(dyn Fn(usize) + Sync) = &f;
    // SAFETY: the lifetime is erased only while the workers run it; we wait for them below
    let fp: *const (dyn Fn(usize) + Sync) = unsafe { std::mem::transmute::<&(dyn Fn(usize) + Sync), &'static (dyn Fn(usize) + Sync)>(fr) };
    let job = Arc::new(Job { f: fp, n, next: Arc::new(AtomicUsize::new(0)) });
    {
        let mut st = p.state.lock().unwrap();
        st.job = Some(job.clone());
        st.generation += 1;
        // only `helpers` of the workers take part: the others see the job but find no index left
        st.busy = p.workers;
        p.work.notify_all();
    }
    run(&job);
    let mut st = p.state.lock().unwrap();
    while st.busy > 0 {
        st = p.done.wait(st).unwrap();
    }
    st.job = None;
}

/// A pointer that may be shared across the threads of `for_each`, for writes to disjoint parts.
#[derive(Clone, Copy)]
pub struct Shared<T>(pub *mut T);

unsafe impl<T> Send for Shared<T> {}
unsafe impl<T> Sync for Shared<T> {}

impl<T> Shared<T> {
    pub fn new(v: &mut [T]) -> Shared<T> {
        Shared(v.as_mut_ptr())
    }

    /// The raw pointer (a method, so that closures capture the whole `Shared`).
    pub fn ptr(&self) -> *mut T {
        self.0
    }

    /// The sub-slice `[start, start + len)`.
    ///
    /// # Safety
    /// The caller's chunks must not overlap.
    #[allow(clippy::mut_from_ref)]
    pub unsafe fn slice(&self, start: usize, len: usize) -> &mut [T] {
        std::slice::from_raw_parts_mut(self.0.add(start), len)
    }
}

/// `f(row, &mut out[row * width..(row + 1) * width])` for every row, in parallel.
pub fn rows_mut<T: Send, F: Fn(usize, &mut [T]) + Sync>(out: &mut [T], width: usize, f: F) {
    let n = if width == 0 { 0 } else { out.len() / width };
    let sp = Shared::new(out);
    for_each(n, |r| {
        let row = unsafe { sp.slice(r * width, width) };
        f(r, row);
    });
}

/// Column chunks of a width: (start, end) pairs of at most `chunk` columns.
pub fn col_chunks(width: usize, chunk: usize) -> Vec<(usize, usize)> {
    (0..width.div_ceil(chunk)).map(|c| (c * chunk, ((c + 1) * chunk).min(width))).collect()
}

/// Wall time per stage, for profiling (`M51_PROFILE=1`).
pub mod prof {
    use std::sync::Mutex;
    use std::time::Instant;

    static T: Mutex<Vec<(&'static str, f64)>> = Mutex::new(Vec::new());

    pub fn on() -> bool {
        std::env::var_os("M51_PROFILE").is_some()
    }

    pub fn add(name: &'static str, t: Instant) {
        if !on() {
            return;
        }
        let dt = t.elapsed().as_secs_f64();
        let mut v = T.lock().unwrap();
        if let Some(e) = v.iter_mut().find(|e| e.0 == name) {
            e.1 += dt;
        } else {
            v.push((name, dt));
        }
    }

    pub fn report() -> String {
        T.lock().unwrap().iter().map(|(n, t)| format!("{n}\t{t:.3}\n")).collect()
    }
}
