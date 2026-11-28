"""Numerical cross-check (not a proof) of first-order strict jamming and saturation.
usage: python check_jamming_lp.py L M mode [seed]
  L    = cavity period (even, >= 4 in the paper; L = 2 is a negative control)
  M    = supercell side, a multiple of L
  mode = backbone | fillB | fillRand   (empty cavities / all state B / random A-B)
Solves the LP: maximise +-c.d over {A d >= 0, -tr E >= 0, one centre pinned, |d|<=1}
with unknowns d = (symmetric strain E, periodic displacements). Optimum 0 for both
signs of a random c means the feasible cone is trivial. Set SKIPLP=1 to run only the
min-distance and largest-void checks. Practical sizes: M=4 (seconds); M>=6 is slow.
"""
import sys, os, itertools, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize
from scipy.spatial import cKDTree

L = int(sys.argv[1]); M = int(sys.argv[2]); mode = sys.argv[3]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rng = np.random.default_rng(seed)
n = M // L
assert M % L == 0 and L % 2 == 0

# ---------- build point sets ----------
g = np.array(list(itertools.product(range(M), repeat=5)), dtype=np.int64)
g = g[g.sum(1) % 2 == 0]
inhole = np.all(g[:, :4] % L <= 1, axis=1) & (g[:, 4] % L == 0)
K = g[~inhole]
Hpts = g[inhole]
print(f"L={L} M={M}: |D5 cell|={len(g)} |K|={len(K)} |holes|={len(Hpts)}")
assert len(Hpts) == 8 * n**5

cav = np.array(list(itertools.product(range(n), repeat=5))) * L   # cavity anchors
if mode == "backbone":
    xi = None
    P = K.astype(float)
elif mode == "fillB":
    xi = np.ones(len(cav), dtype=int)
elif mode == "fillRand":
    xi = rng.integers(0, 2, len(cav))
if xi is not None:
    pts = [K.astype(float)]
    cz = np.array([.5, .5, .5, .5, 0.])
    for a, s in zip(cav, xi):
        if s == 1:
            pts.append((a + cz)[None, :])
        else:
            pts.append(Hpts[np.all((Hpts - a >= 0) & (Hpts - a <= 1), axis=1)].astype(float))
    P = np.vstack(pts)
N = len(P)
print(f"mode={mode} N={N}")

# ---------- contacts (periodic) ----------
tree = cKDTree(P, boxsize=M)
dmin, _ = tree.query(P, k=2)
print("min pair distance:", dmin[:, 1].min(), " sqrt2 =", 2**.5)
pairs = tree.query_pairs(2**.5 + 1e-9, output_type='ndarray')
i, j = pairs[:, 0], pairs[:, 1]
v = P[j] - P[i]
v -= M * np.round(v / M)          # minimal image (M>=4 so unique for contacts)
assert np.allclose((v**2).sum(1), 2.0)
m = len(pairs)
print("contacts:", m, " mean coordination:", 2 * m / N)

# ---------- rigidity matrix: columns = 15 strain + 5N ----------
sym = [(a, b) for a in range(5) for b in range(a, 5)]
rows, cols, vals = [], [], []
for c_, (a, b) in enumerate(sym):
    coef = v[:, a] * v[:, b] * (1 if a == b else 2)
    nz = np.nonzero(coef)[0]
    rows.append(nz); cols.append(np.full(len(nz), c_)); vals.append(coef[nz])
r = np.arange(m)
for a in range(5):
    rows.append(r); cols.append(15 + 5 * j + a); vals.append(v[:, a])
    rows.append(r); cols.append(15 + 5 * i + a); vals.append(-v[:, a])
# volume row: -tr E >= 0
tr_cols = [c_ for c_, (a, b) in enumerate(sym) if a == b]
rows.append(np.full(5, m)); cols.append(np.array(tr_cols)); vals.append(-np.ones(5))
A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                  shape=(m + 1, 15 + 5 * N))
nv = A.shape[1]

# ---------- LP: is the cone {A d >= 0, w(x0)=0} trivial? ----------
bounds = [(-1, 1)] * nv
for a in range(5):
    bounds[15 + a] = (0, 0)       # gauge: pin particle 0
cobj = rng.standard_normal(nv)
worst = 0.0
for sgn in (() if os.environ.get("SKIPLP") else (1, -1)):
    t0 = time.time()
    res = linprog(-sgn * cobj, A_ub=-A, b_ub=np.zeros(m + 1), bounds=bounds, method=os.environ.get("LPMETHOD", "highs"))
    val = -res.fun
    worst = max(worst, abs(val))
    print(f"LP sign {sgn:+d}: status={res.status} max objective={val:.3e} "
          f"max|d|={np.abs(res.x).max():.3e}  ({time.time()-t0:.1f}s)")
print("STRICT-JAMMING CONE TRIVIAL (first order):", "skipped" if os.environ.get("SKIPLP") else worst < 1e-7)

# ---------- saturation: maximise distance to nearest centre ----------
if mode != "backbone":
    Y = rng.random((400000, 5)) * M
    d, _ = tree.query(Y)
    top = np.argsort(d)[-60:]
    best = 0
    f = lambda y: -tree.query(np.mod(y, M))[0]
    for y0 in Y[top]:
        rr = minimize(f, y0, method="Nelder-Mead",
                      options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000))
        if -rr.fun > best:
            best, ybest = -rr.fun, np.mod(rr.x, M)
    print(f"largest hole radius found: {best:.6f} (<sqrt2={2**.5:.6f}?) at {np.round(ybest,4)}")
