# M49 (validation/slurm/m49_vectors.sbatch; run in data/cellbender/m49/npmath): numpy 1.21.6's float64 np.log / np.exp in CellBender's image, test vectors for
# crates/cellbender/tests/npmath.rs. Writes <set>_x.f64 and <set>_{log,exp}.f64 (raw little-endian
# float64) into the current directory, and checks the scalar, 0-d, short-array and strided routes.
import numpy as np, sys
print("numpy", np.__version__)
rng = np.random.default_rng(20261226)
def bits_pos(n, expo_lo, expo_hi):
    e = rng.integers(expo_lo, expo_hi + 1, n, dtype=np.uint64)
    m = rng.integers(0, 1 << 52, n, dtype=np.uint64)
    return ((e << np.uint64(52)) | m).view(np.float64)
def neighbours(v, k):
    b = np.array([v]).view(np.int64)[0]
    return np.arange(b - k, b + k + 1, dtype=np.int64).view(np.float64)
def save(name, x, fns):
    x = np.ascontiguousarray(x, dtype=np.float64)
    x.astype('<f8').tofile(name + "_x.f64")
    with np.errstate(all='ignore'):
        for fn in fns:
            getattr(np, fn)(x).astype('<f8').tofile(name + "_" + fn + ".f64")
    print(name, len(x), fns)

ints = np.arange(1, 5_000_001, dtype=np.int64)
save("ints", ints.astype(np.float64), ["log"])
assert (np.log(ints) == np.log(ints.astype(np.float64))).all()
print("ints: int64 array == float64 array")

lx = np.concatenate([
    np.exp(rng.uniform(np.log(1e-300), np.log(1e300), 3_500_000)),
    rng.uniform(0.9, 1.1, 1_500_000),
    1.0 + rng.uniform(-1, 1, 500_000) * 2.0 ** rng.integers(-53, -4, 500_000),
    bits_pos(1_000_000, 0, 0),                      # subnormals
    bits_pos(1_000_000, 0, 2046),                   # any finite positive
    rng.uniform(0, 10, 1_000_000),
    rng.uniform(0.93, 0.94, 500_000), rng.uniform(1.06, 1.07, 500_000),
    neighbours(0.9375, 2000), neighbours(1.0 + 2.0 ** -4 + 2.0 ** -8 * 9 / 16, 2000), neighbours(1.0, 2000),
    neighbours(2.0, 1000), neighbours(np.finfo(np.float64).tiny, 1000), neighbours(np.finfo(np.float64).max, 1000)[:1001],
    rng.integers(1, 1 << 40, 500_000).astype(np.float64),
])
save("lograndom", lx, ["log"])

ex = np.concatenate([
    rng.uniform(-750, 710, 5_000_000),
    rng.uniform(-1e-3, 1e-3, 500_000),
    rng.choice([-1.0, 1.0], 1_000_000) * np.exp(rng.uniform(np.log(1e-25), 0, 1_000_000)),
    rng.uniform(709.7, 709.8, 250_000), rng.uniform(-745.2, -745.1, 250_000),
    rng.uniform(-745.2, -708, 500_000),            # subnormal results
    neighbours(float.fromhex('0x1.62e42fefa39efp+9'), 2000), neighbours(float.fromhex('-0x1.74910d52d3053p+9'), 2000),
    neighbours(2.0 ** -54, 2000), -neighbours(2.0 ** -54, 2000),
    bits_pos(500_000, 0, 2046) * rng.choice([-1.0, 1.0], 500_000),
    rng.uniform(-50, 50, 2_000_000),
    rng.integers(-745, 710, 100_000).astype(np.float64),
])
save("exprandom", ex, ["exp"])

sp = np.array([0.0, -0.0, 1.0, -1.0, np.inf, -np.inf, np.nan, -np.nan, 5e-324, -5e-324, 2.2250738585072014e-308,
               np.finfo(np.float64).max, -np.finfo(np.float64).max, 0.9375, 1.064697265625, 0.5, 2.0, 1e-300, 1e300,
               709.782712893384, 709.7827128933841, -745.1332191019411, -745.1332191019412, -745.1332191019413,
               2.0 ** -54, -(2.0 ** -54), 2.0 ** -55, 710.0, -746.0, 1e-310, -1e-310])
nanpay = np.array([0x7ff0000000000001, 0xfff0000000000001, 0x7ff8000000000123, 0xfff8000000000000], dtype=np.uint64).view(np.float64)
sp = np.concatenate([sp, nanpay])
save("special", sp, ["log", "exp"])

# the other routes numpy takes to the same loop
with np.errstate(all='ignore'):
    for fn, x in (("log", lx), ("exp", ex)):
        f = getattr(np, fn)
        full = f(x)
        sub = x[:200_000]
        ref = full[:200_000]
        sc = np.array([f(np.float64(v)) for v in sub])
        zd = np.array([f(np.array(v)) for v in sub])
        bad_short = 0
        for n in range(1, 16):
            for st in range(0, 30_000, n):
                y = f(x[st:st + n])
                bad_short += int((y.view(np.uint64) != full[st:st + n].view(np.uint64)).sum())
        strided = f(x[::3])
        print(fn, "scalar mismatches", int((sc.view(np.uint64) != ref.view(np.uint64)).sum()),
              "0-d", int((zd.view(np.uint64) != ref.view(np.uint64)).sum()),
              "short arrays 1-15", bad_short,
              "strided input", int((strided.view(np.uint64) != full[::3].view(np.uint64)).sum()))
