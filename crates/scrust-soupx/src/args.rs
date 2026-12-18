//! The command line and the run's records, for `scrust-soupx` (written for this program: it may not link
//! scrust's GPL-3 code).

use std::collections::HashMap;
use std::path::PathBuf;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use scio::Json;

/// `--name value` pairs and switches.
pub struct Args {
    values: HashMap<String, String>,
    flags: Vec<String>,
}

impl Args {
    pub fn parse(argv: &[String], switches: &[&str]) -> Result<Args, String> {
        let mut values = HashMap::new();
        let mut flags = Vec::new();
        let mut i = 0;
        while i < argv.len() {
            let Some(name) = argv[i].strip_prefix("--") else {
                return Err(format!("unexpected argument {}", argv[i]));
            };
            if switches.contains(&name) {
                flags.push(name.to_string());
                i += 1;
                continue;
            }
            let Some(v) = argv.get(i + 1) else {
                return Err(format!("--{name} needs a value"));
            };
            if values.insert(name.to_string(), v.clone()).is_some() {
                return Err(format!("--{name} given twice"));
            }
            i += 2;
        }
        Ok(Args { values, flags })
    }

    pub fn flag(&self, name: &str) -> bool {
        self.flags.iter().any(|f| f == name)
    }

    pub fn get(&self, name: &str) -> Option<&str> {
        self.values.get(name).map(String::as_str)
    }

    pub fn path(&self, name: &str) -> Result<PathBuf, String> {
        self.get(name).map(PathBuf::from).ok_or_else(|| format!("--{name} is required"))
    }

    pub fn number<T: std::str::FromStr>(&self, name: &str, default: T) -> Result<T, String> {
        match self.get(name) {
            Some(v) => v.parse().map_err(|_| format!("--{name}: not a valid number: {v}")),
            None => Ok(default),
        }
    }

    /// Refuses options not in `known`.
    pub fn only(&self, known: &[&str]) -> Result<(), String> {
        for k in self.values.keys().chain(self.flags.iter()) {
            if !known.contains(&k.as_str()) {
                return Err(format!("unknown option --{k} (see scrust-soupx --help)"));
            }
        }
        Ok(())
    }

    /// `--threads`, by default SLURM_CPUS_PER_TASK or 1.
    pub fn threads(&self) -> Result<usize, String> {
        let default = std::env::var("SLURM_CPUS_PER_TASK").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
        Ok(self.number("threads", default)?.max(1))
    }
}

/// Peak resident set size so far (`VmHWM`), in KiB.
pub fn peak_rss_kib() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    s.lines().find_map(|l| l.strip_prefix("VmHWM:")).and_then(|v| v.trim().trim_end_matches("kB").trim().parse().ok())
}

/// The current time in UTC, ISO 8601 (days to a civil date: Howard Hinnant's algorithm).
pub fn utc_now() -> String {
    let secs = SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let (days, rem) = ((secs / 86400) as i64, secs % 86400);
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + (m <= 2) as i64;
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z", rem / 3600, (rem / 60) % 60, rem % 60)
}

/// Elapsed time and peak memory after each phase.
pub struct Phases {
    start: Instant,
    marks: Vec<(String, f64, Option<u64>)>,
}

impl Phases {
    pub fn new() -> Phases {
        Phases { start: Instant::now(), marks: Vec::new() }
    }
    pub fn mark(&mut self, name: &str) {
        self.marks.push((name.to_string(), self.start.elapsed().as_secs_f64(), peak_rss_kib()));
    }
    pub fn elapsed(&self) -> f64 {
        self.start.elapsed().as_secs_f64()
    }
    pub fn to_json(&self) -> Json {
        Json::Object(
            self.marks
                .iter()
                .map(|(n, t, r)| (n.clone(), Json::obj(vec![("elapsed_s", Json::Num(*t)), ("peak_rss_kib", r.map(|v| Json::Int(v as i64)).unwrap_or(Json::Null))])))
                .collect(),
        )
    }
}

/// The machine: host, CPU model, kernel (no BLAS: SoupX uses none).
pub fn fingerprint() -> Json {
    let read = |p: &str| std::fs::read_to_string(p).unwrap_or_default();
    let cpu = read("/proc/cpuinfo").lines().find_map(|l| l.strip_prefix("model name").map(|v| v.trim_start_matches([' ', '\t', ':']).to_string())).unwrap_or_default();
    Json::obj(vec![
        ("host", Json::Str(read("/proc/sys/kernel/hostname").trim().to_string())),
        ("cpu_model", Json::Str(cpu)),
        ("kernel", Json::Str(read("/proc/sys/kernel/osrelease").trim().to_string())),
    ])
}
