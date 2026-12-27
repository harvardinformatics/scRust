"""numpy's np.sort / np.argsort (kind='quicksort') vectors for crates/cellbender/tests/npsort.rs.
Run in CellBender's image (numpy 1.21.6). Usage: python -I validation/python/m49_npsort_vectors.py <outdir> <h5> [<h5> ...]
Each case: <name>.in, <name>.arg (int64 indices), <name>.sort, raw little-endian; cases.tsv lists them."""
import sys, os
import numpy as np
import h5py

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
cases = []

def emit(name, a):
    a = np.ascontiguousarray(a)
    assert a.dtype in (np.int64, np.float64) and a.ndim == 1
    arg = np.argsort(a)  # default kind
    srt = np.sort(a)
    assert arg.dtype == np.int64
    a.astype('<' + a.dtype.str[1:]).tofile(os.path.join(out, name + '.in'))
    arg.astype('<i8').tofile(os.path.join(out, name + '.arg'))
    srt.astype('<' + a.dtype.str[1:]).tofile(os.path.join(out, name + '.sort'))
    cases.append((name, 'i64' if a.dtype == np.int64 else 'f64', a.size))

rng = np.random.default_rng(20261226)
sizes = list(range(0, 21)) + [16, 17, 31, 32, 33, 100, 1000, 10**4, 10**5, 10**6]
for n in sizes:
    for hi in (1, 2, 3, 5, 10, 100, 1 << 40):
        reps = 8 if n <= 100 else (3 if n <= 10**5 else 1)
        for r in range(reps):
            emit(f'i64_n{n}_r{hi}_{r}', rng.integers(0, hi, n, dtype=np.int64) - (hi // 2 if r % 2 else 0))

# structured inputs (sorted, reversed, equal, organ pipe, sawtooth, median-of-3 killer)
def killer(n):
    # Musser's median-of-3 killer adapted: forces poor pivots
    a = np.zeros(n, dtype=np.int64)
    k = n // 2
    for i in range(1, k + 1):
        if i % 2 == 1:
            a[i - 1] = i
            a[i] = k + i
        a[k + i - 1] = 2 * i
    return a[:n]

for n in (16, 17, 100, 1000, 10**4, 10**5, 10**6):
    ar = np.arange(n, dtype=np.int64)
    emit(f'i64_sorted_{n}', ar)
    emit(f'i64_reverse_{n}', ar[::-1].copy())
    emit(f'i64_equal_{n}', np.full(n, 7, dtype=np.int64))
    h = (n + 1) // 2
    emit(f'i64_organ_{n}', np.concatenate([np.arange(h), np.arange(n - h)[::-1]]).astype(np.int64))
    emit(f'i64_saw_{n}', (ar % 37).astype(np.int64))
    emit(f'i64_killer_{n}', killer(n))
    emit(f'i64_sorted_ties_{n}', np.sort(rng.integers(0, 10, n, dtype=np.int64)))
    emit(f'i64_rev_ties_{n}', np.sort(rng.integers(0, 10, n, dtype=np.int64))[::-1].copy())
    emit(f'i64_extremes_{n}', rng.choice(np.array([np.iinfo(np.int64).min, -1, 0, 1, np.iinfo(np.int64).max]), n))

# Search random small arrays for ones that reach the heapsort fallback is hard; the killer and
# organ-pipe inputs are meant to. Add many killer variants of small sizes too.
for n in range(17, 300, 7):
    emit(f'i64_killer_{n}', killer(n))
    emit(f'i64_organ_{n}', np.concatenate([np.arange((n + 1) // 2), np.arange(n - (n + 1) // 2)[::-1]]).astype(np.int64))

# float64: ties, NaN (several payloads), +-0, +-inf
specials = np.array([np.nan, -0.0, 0.0, np.inf, -np.inf, 1.0, -1.0, 0.5], dtype=np.float64)
nan2 = np.frombuffer(np.array([0x7ff8000000000001], dtype='<u8').tobytes(), dtype='<f8')[0]
nneg = np.frombuffer(np.array([0xfff8000000000000], dtype='<u8').tobytes(), dtype='<f8')[0]
specials = np.concatenate([specials, [nan2, nneg]])
for n in sizes:
    reps = 8 if n <= 100 else (3 if n <= 10**5 else 1)
    for r in range(reps):
        emit(f'f64_n{n}_spec_{r}', rng.choice(specials, n))
        emit(f'f64_n{n}_ties_{r}', rng.integers(0, 5, n).astype(np.float64) * 0.25 - 0.5)
        x = rng.standard_normal(n)
        x[rng.random(n) < 0.1] = np.nan
        x[rng.random(n) < 0.1] = -0.0
        x[rng.random(n) < 0.1] = 0.0
        emit(f'f64_n{n}_mix_{r}', x)
for n in (17, 100, 1000, 10**5):
    emit(f'f64_killer_{n}', killer(n).astype(np.float64))
    emit(f'f64_reverse_{n}', np.arange(n, dtype=np.float64)[::-1].copy())
    emit(f'f64_allnan_{n}', np.full(n, np.nan))

# the real case: per-barcode UMI counts of 10x raw matrices (sum over features, int64)
for path in sys.argv[2:]:
    with h5py.File(path, 'r') as f:
        g = f['matrix']
        data = g['data'][:].astype(np.int64)
        indptr = g['indptr'][:].astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(data)])
    umi = cs[indptr[1:]] - cs[indptr[:-1]]
    tag = os.path.basename(os.path.dirname(os.path.realpath(path)))
    tag = 'testdata' if 'testdata' in path else 'osativa_sc109'
    emit(f'real_{tag}_umi', umi.astype(np.int64))
    print(tag, umi.size, 'barcodes,', int((umi > 0).sum()), 'nonzero', flush=True)

with open(os.path.join(out, 'cases.tsv'), 'w') as f:
    for c in cases:
        f.write('%s\t%s\t%d\n' % c)
print('numpy', np.__version__, len(cases), 'cases')
