"""General-dimension tools for periodic packings in an orthogonal box:
   contacts, first-order strict-jamming LP (with strain, tr E <= 0), and a largest-void search."""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize
from scipy.spatial import cKDTree


def wrap(P, box):
    return np.mod(P, box)


def contacts(P, box, D, tol=1e-7):
    tree = cKDTree(wrap(P, box), boxsize=box)
    pairs = tree.query_pairs(D + tol, output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    v = P[j] - P[i]
    v -= box * np.round(v / box)
    d = np.sqrt((v ** 2).sum(1))
    return i, j, v, d


def jam_lp(P, box, D, seed=0, verbose=True, label=""):
    """Returns (min pair distance, #contacts, worst |objective|, trivial?)."""
    P = wrap(np.asarray(P, float), box)
    N, dim = P.shape
    i, j, v, dist = contacts(P, box, D)
    dmin = dist.min()
    assert dmin > D - 1e-6, f"overlap: min distance {dmin} < D {D}"
    m = len(i)
    sym = [(a, b) for a in range(dim) for b in range(a, dim)]
    ns = len(sym)
    rows, cols, vals = [], [], []
    for c_, (a, b) in enumerate(sym):
        coef = v[:, a] * v[:, b] * (1 if a == b else 2)
        nz = np.nonzero(np.abs(coef) > 1e-12)[0]
        rows.append(nz); cols.append(np.full(len(nz), c_)); vals.append(coef[nz])
    r = np.arange(m)
    for a in range(dim):
        rows.append(r); cols.append(ns + dim * j + a); vals.append(v[:, a])
        rows.append(r); cols.append(ns + dim * i + a); vals.append(-v[:, a])
    tr_cols = [c_ for c_, (a, b) in enumerate(sym) if a == b]
    rows.append(np.full(dim, m)); cols.append(np.array(tr_cols)); vals.append(-np.ones(dim))
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m + 1, ns + dim * N))
    nv = A.shape[1]
    bounds = [(-1, 1)] * nv
    for a in range(dim):
        bounds[ns + a] = (0, 0)
    rng = np.random.default_rng(seed)
    cobj = rng.standard_normal(nv)
    worst, sol = 0.0, None
    for sgn in (1, -1):
        res = linprog(-sgn * cobj, A_ub=-A, b_ub=np.zeros(m + 1), bounds=bounds, method="highs")
        if abs(res.fun) > worst:
            worst, sol = abs(res.fun), res.x
    coord = np.bincount(np.concatenate([i, j]), minlength=N)
    trivial = worst < 1e-7
    if verbose:
        print(f"{label:28s} N={N:5d} contacts={m:6d} coordination min/mean={coord.min()}/{coord.mean():.2f} "
              f"min dist={dmin:.6f}  LP max|obj|={worst:.2e}  strictly jammed (1st order): {trivial}")
    return dict(dmin=dmin, contacts=m, worst=worst, trivial=trivial, sol=sol, ns=ns, coord=coord)


def largest_void(P, box, n_samples=300000, n_refine=60, seed=0, around=None, radius=None):
    P = wrap(np.asarray(P, float), box)
    tree = cKDTree(P, boxsize=box)
    rng = np.random.default_rng(seed)
    dim = P.shape[1]
    if around is None:
        Y = rng.random((n_samples, dim)) * box
    else:
        Y = np.mod(around + (rng.random((n_samples, dim)) * 2 - 1) * radius, box)
    d, _ = tree.query(Y)
    best, where = 0.0, None
    f = lambda y: -tree.query(np.mod(y, box))[0]
    for y0 in Y[np.argsort(d)[-n_refine:]]:
        rr = minimize(f, y0, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000))
        if -rr.fun > best:
            best, where = -rr.fun, np.mod(rr.x, box)
    return best, where
