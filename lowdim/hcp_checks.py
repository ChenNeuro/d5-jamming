"""Numerical cross-checks (not proofs) for the hcp construction of Section 7.

usage: python hcp_checks.py [L]            (numpy, scipy; default L = 4)

Arrangement of the paper: cavity sites c = C-position + L*T in the layers Z = 1 (mod 4).
Checks: geometry of the neighbours used in the saturation proof; the covering statement of that
proof by dense sampling; non-overlap, first-order strict jamming (LP with strain) and largest void
for the backbone, for all cavities substituted, and for random marks; locking of restored and
inserted spheres by backbone contacts.
"""
import itertools
import sys
import numpy as np
from scipy.optimize import linprog
from general_jam import jam_lp, largest_void, wrap

L = int(sys.argv[1]) if len(sys.argv) > 1 else 4
s3, h = 3 ** 0.5, (2 / 3) ** 0.5
E = np.array([(0, 2), (1, -1), (-1, -1)], float)


def real(P):
    P = np.asarray(P, float)
    return np.stack([P[:, 0] / 2, P[:, 1] * s3 / 6, P[:, 2] * h], 1)


def build(nz_periods=1):
    """orthorhombic box: x period L, y period L*sqrt3, z period 4*h*nz_periods (integer coords 2L, 6L, 4)."""
    pts = []
    for Z in range(4 * nz_periods):
        base = (0, 0) if Z % 2 == 0 else (1, 1)
        for i in range(-2 * L, 3 * L):
            for j in range(0, 2 * L):
                X, Y = base[0] + 2 * i + j, base[1] + 3 * j
                if 0 <= X < 2 * L and 0 <= Y < 6 * L:
                    pts.append((X, Y, Z))
    pts = np.array(sorted(set(pts)))
    assert len(pts) == 2 * L * L * 4 * nz_periods
    sites = np.array([(0 + 0, 2, Z) for Z in range(1, 4 * nz_periods, 4)] +
                     [(L, 2 + 3 * L, Z) for Z in range(1, 4 * nz_periods, 4)])
    box_int = np.array([2 * L, 6 * L, 4 * nz_periods])
    return pts, sites, box_int


def pos_span(U):
    m, d = U.shape
    c = np.zeros(m + 1); c[-1] = -1
    A_eq = np.zeros((d + 1, m + 1)); A_eq[:d, :m] = U.T; A_eq[d, :m] = 1
    b_eq = np.zeros(d + 1); b_eq[d] = 1
    A_ub = np.zeros((m, m + 1)); A_ub[:, :m] = -np.eye(m); A_ub[:, -1] = 1
    r = linprog(c, A_ub=A_ub, b_ub=np.zeros(m), A_eq=A_eq, b_eq=b_eq, bounds=[(None, None)] * (m + 1), method="highs")
    return r.status == 0 and -r.fun > 1e-9


pts, sites, box_int = build()
box = real([box_int])[0]
P = real(pts)
C = real(sites)
print(f"L={L}: hcp period box {np.round(box, 4)}, N={len(P)}, cavity sites {len(C)}")


def minimg(v):
    return v - box * np.round(v / box)


cluster_idx = []
for c in C:
    d2 = (minimg(P - c) ** 2).sum(1)
    idx = np.nonzero(d2 < 1 - 1e-9)[0]
    assert len(idx) == 3 and np.allclose(d2[idx], 1 / 3)
    cluster_idx.append(idx)
    rest = np.delete(d2, idx)
    assert rest.min() > 1 - 1e-9, rest.min()
    print(f"  site {np.round(c, 3)}: 3 centres at 1/sqrt3; {int((np.abs(rest - 1) < 1e-9).sum())} at distance 1; next {np.sqrt(rest[rest > 1 + 1e-9].min()):.4f}")
all_cluster = np.concatenate(cluster_idx)
K = np.delete(P, all_cluster, axis=0)

# ---- locking by backbone contacts
c = C[0]
vK = minimg(K - c); cont = vK[np.abs((vK ** 2).sum(1) - 1) < 1e-9]
print(f"  inserted sphere: {len(cont)} backbone contacts, positively spanning: {pos_span(cont)}")
for r in P[cluster_idx[0]]:
    vK = minimg(K - r); cont = vK[np.abs((vK ** 2).sum(1) - 1) < 1e-9]
    print(f"  restored sphere: {len(cont)} backbone contacts, positively spanning: {pos_span(cont)}")

# ---- saturation proof: geometry and covering statement
r1 = P[cluster_idx[0][0]]
e1 = minimg(r1 - c); e1 /= np.linalg.norm(e1)
ep = np.array([-e1[1], e1[0], 0.0])
nb = minimg(K - r1); nb = nb[np.abs((nb ** 2).sum(1) - 1) < 1e-9]
dirs = sorted((round(float(n @ e1), 4), round(float(abs(n @ ep)), 4), round(float(abs(n[2])), 4)) for n in nb)
print(f"  backbone neighbours of a cluster sphere in the frame (e1, |e1_perp|, |z|): {sorted(set(dirs))}")
need = {(0.866, 0.5, 0.0), (round(1 / s3, 4), 0.0, round(h, 4))}
print(f"  directions used in the proof present (s: (sqrt3/2, 1/2, 0), o: (1/sqrt3, 0, sqrt(2/3))): {need <= set(dirs)}")
rng = np.random.default_rng(0)
u = rng.standard_normal((4_000_000, 3)); u *= (rng.random((len(u), 1)) ** (1 / 3)) * (0.5 ** 0.5) / np.linalg.norm(u, axis=1, keepdims=True)
al, be, ze = u @ e1, np.abs(u @ ep), np.abs(u[:, 2]); rho2 = (u ** 2).sum(1)
far_c = rho2 + 2 * al / s3 + 1 / 3 >= 1            # |y - c| >= 1
far_s = (s3 / 2) * al + be / 2 <= rho2 / 2         # |y - s| >= 1
far_o = al / s3 + h * ze <= rho2 / 2               # |y - o| >= 1
print(f"  sampled {len(u):,} points with |y - r1|^2 <= 1/2: points at distance >= 1 from c, s and o simultaneously: {int((far_c & far_s & far_o).sum())}")
t = np.linspace(0.4, 0.5, 1001)
print(f"  max of 17t^2/2 - 8t + 3/2 on [2/5, 1/2]: {np.max(8.5 * t * t - 8 * t + 1.5):.4f};  max of 3t^2/8 - t: {np.max(0.375 * t * t - t):.4f}  (both must be negative)")

# ---- LP and voids on the arrangement of the paper (two periods in z to allow longer modes)
pts2, sites2, box_int2 = build(nz_periods=2)
box2 = real([box_int2])[0]; P2 = real(pts2); C2 = real(sites2)


def subst(marks, insert=True):
    keep = np.ones(len(P2), bool)
    for c_, m in zip(C2, marks):
        if m is None:
            continue
        v = P2 - c_; v -= box2 * np.round(v / box2)
        if m >= 0:
            keep &= ~((v ** 2).sum(1) < 1 - 1e-9)
    Q = P2[keep]
    ins = [c_ for c_, m in zip(C2, marks) if m == 1]
    return np.vstack([Q, np.array(ins)]) if (insert and ins) else Q


print(f"\n  LP tests, box {np.round(box2, 3)} ({len(C2)} cavity sites):")
jam_lp(subst([0] * len(C2)), box2, 1.0, label="  backbone K (all cavities empty)")
allB = subst([1] * len(C2))
jam_lp(allB, box2, 1.0, label="  all cavities in state B")
for t_ in range(3):
    marks = [1 if x else None for x in rng.random(len(C2)) < 0.5]
    jam_lp(subst(marks), box2, 1.0, seed=t_, label=f"  random marks ({sum(m == 1 for m in marks)}/{len(C2)} substituted)")
best, where = largest_void(allB, box2, n_samples=500000)
print(f"  largest void, all substituted: {best:.6f} (radius^2 = {best**2:.6f}); saturated iff < 1")
