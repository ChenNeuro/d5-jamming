"""Images and the variance check for the three-dimensional construction (Section 7 of the paper).

usage: python make_hcp_assets.py          (numpy, scipy, pillow, matplotlib; about a minute)

Unlike the D5 pictures, these are genuine three-dimensional packings: every sphere is drawn with
its true radius 1/2.  Two layers are drawn: a complete layer of type A and, above it, a cavity
layer of type B.  Cavity sites lie at the free positions of type C of that layer, spaced L = 4
apart.  In state A a cavity holds three spheres of the hexagonal close packing (dark), in state B
one sphere at the C position (red).  The layer above the cavity layer is omitted so that the
cavities are visible; in the 'cage' panels the six spheres of the two adjacent layers that touch
an inserted sphere are drawn instead.

The variance panel is a Monte Carlo check of Theorem 7.7: number of centres in balls of radius R
at random positions in a periodic sample (about 77,000 centres, 64 independent mark fields),
compared with the leading term (4 sqrt2 pi / 3) p(1-p) R^3 / L^2 and with the perfect hcp.
"""
import itertools
import os

import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

from render_spheres import View, render, fit

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "assets")
DATA = os.path.join(HERE, "data")
os.makedirs(ASSETS, exist_ok=True)

L, P_SUB = 4, 0.5
S3, H = 3 ** 0.5, (2 / 3) ** 0.5
A1, A2 = np.array([1.0, 0.0]), np.array([0.5, S3 / 2])
BETA = np.array([0.5, S3 / 6])
GREY = np.array([0xA9, 0xB0, 0xB7]) / 255.0
DARK = np.array([0x5E, 0x6B, 0x78]) / 255.0
RED = np.array([0xE6, 0x4B, 0x35]) / 255.0
R0 = 0.5


def scene(marks, ncav=3, span=range(-1, 12)):
    """Layer A at z = 0 and cavity layer B at z = h, for the cavity marks given (None: lattice)."""
    out = []
    sites = {(i, j): 2 * BETA + L * (i * A1 + j * A2) for i in range(ncav) for j in range(ncav)}
    for i, j in itertools.product(span, span):
        t = i * A1 + j * A2
        out.append((t[0], t[1], 0.0, R0, GREY))
        b = t + BETA
        near = [k for k, c in sites.items() if np.linalg.norm(b - c) < 0.9]
        if near:
            k = near[0]
            if marks is not None and marks[k]:
                continue
            out.append((b[0], b[1], H, R0, DARK))
        else:
            out.append((b[0], b[1], H, R0, GREY))
    if marks is not None:
        for k, c in sites.items():
            if marks[k]:
                out.append((c[0], c[1], H, R0, RED))
    return out


rng = np.random.default_rng(20261129)
while True:
    MARKS = {(i, j): int(rng.random() < P_SUB) for i in range(3) for j in range(3)}
    if 3 <= sum(MARKS.values()) <= 5:
        break
print("hcp marks:", MARKS)

lat, sub = scene(None), scene(MARKS)
VIEW = fit(lat, 18, 40, 2400, 1350, margin=50)
img_lat = render(lat, VIEW, zrange=(-0.5, H + 0.5))
img_sub = render(sub, VIEW, zrange=(-0.5, H + 0.5))
img_lat.save(os.path.join(ASSETS, "hcp_lattice.webp"), quality=88, method=6)
img_sub.save(os.path.join(ASSETS, "hcp_subst.webp"), quality=88, method=6)
print("wrote assets/hcp_lattice.webp, assets/hcp_subst.webp")

# the cage: one site, its three cluster spheres, and the six contacts in the adjacent layers
c = np.array([0.0, 0.0])
E = [np.array([0.0, 1 / S3]), np.array([0.5, -0.5 / S3]), np.array([-0.5, -0.5 / S3])]
assert np.allclose(sum(E), 0)
cage = [(*(c - e), s * H, R0, GREY) for e in E for s in (1.0, -1.0)]
state_a = cage + [(*(c + e), 0.0, R0, DARK) for e in E]
state_b = cage + [(0.0, 0.0, 0.0, R0, RED)]
CV = fit(state_a, 20, 14, 900, 760, margin=36)
img_a = render(state_a, CV, zrange=(-H - 0.5, H + 0.5))
img_b = render(state_b, CV, zrange=(-H - 0.5, H + 0.5))
img_a.save(os.path.join(ASSETS, "hcp_cage_three.webp"), quality=90, method=6)
img_b.save(os.path.join(ASSETS, "hcp_cage_one.webp"), quality=90, method=6)
print("wrote assets/hcp_cage_three.webp, assets/hcp_cage_one.webp")


# ----------------------------------------------------------------------------
# Monte Carlo number variance (Theorem 7.7)
# ----------------------------------------------------------------------------
def hcp_box(nx, ny, nz):
    """Integer coordinates X (units 1/2), Y (units sqrt3/6), Z (units h); periods 2L nx, 6L ny, 4 nz."""
    BX, BY, BZ = 2 * L * nx, 6 * L * ny, 4 * nz
    X, Y = np.meshgrid(np.arange(BX), np.arange(BY), indexing="ij")
    X, Y = X.ravel(), Y.ravel()
    pts = []
    for Z in range(BZ):
        if Z % 2 == 0:
            ok = (Y % 3 == 0) & (((X - Y // 3) % 2) == 0)
        else:
            ok = ((Y - 1) % 3 == 0) & (((X - 1 - (Y - 1) // 3) % 2) == 0)
        pts.append(np.stack([X[ok], Y[ok], np.full(ok.sum(), Z)], 1))
    pts = np.concatenate(pts)
    sites = []
    for Z in range(1, BZ, 4):
        for X0, Y0 in ((0, 2), (L, 2 + 3 * L)):
            for i in range(nx):
                for j in range(ny):
                    sites.append((X0 + 2 * L * i, Y0 + 6 * L * j, Z))
    return pts, np.array(sites), np.array([BX, BY, BZ])


def real(p):
    p = np.asarray(p, float)
    return np.stack([p[..., 0] / 2, p[..., 1] * S3 / 6, p[..., 2] * H], -1)


pts, sites, bint = hcp_box(10, 6, 10)
box = real(bint)
Pr, Cr = real(pts), real(sites)
tree0 = cKDTree(Pr, boxsize=box)
clusters = tree0.query_ball_point(Cr, 0.9)
assert all(len(cl) == 3 for cl in clusters)
cl_idx = np.array([list(cl) for cl in clusters], dtype=np.int64)
print(f"variance sample: {len(Pr)} centres, {len(Cr)} cavities, box {np.round(box, 2)}")

RS = np.arange(2, 15, 1.0)
NCFG, NCEN = 64, 1500
acc = np.zeros((2, len(RS), 2))      # [perfect, substituted] x R x (sum, sum of squares)
nobs = 0
for t in range(NCFG):
    m = rng.random(len(Cr)) < P_SUB
    keep = np.ones(len(Pr), bool)
    keep[cl_idx[m].ravel()] = False
    Q = np.vstack([Pr[keep], Cr[m]])
    tq = cKDTree(np.mod(Q, box), boxsize=box)
    cen = rng.random((NCEN, 3)) * box
    for k, tr in enumerate((tree0, tq)):
        for i, R in enumerate(RS):
            n = tr.query_ball_point(cen, R, return_length=True).astype(float)
            acc[k, i, 0] += n.sum()
            acc[k, i, 1] += (n * n).sum()
    nobs += NCEN
var = acc[:, :, 1] / nobs - (acc[:, :, 0] / nobs) ** 2
theory = 4 * 2 ** 0.5 * np.pi / 3 * P_SUB * (1 - P_SUB) / L ** 2
print(" R   Var/R^3 perfect   Var/R^3 substituted   (leading term", f"{theory:.4f})")
for R, a, b in zip(RS, var[0] / RS ** 3, var[1] / RS ** 3):
    print(f"{R:4.0f}   {a:12.4f}   {b:16.4f}")

# ----------------------------------------------------------------------------
# composite figure for the paper and README
# ----------------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8})
fig = plt.figure(figsize=(12, 7.6), dpi=200, facecolor="white", layout="constrained")
gs = fig.add_gridspec(2, 12, height_ratios=[1.0, 1.0])
axA = fig.add_subplot(gs[0, :6]); axB = fig.add_subplot(gs[0, 6:])
axC = fig.add_subplot(gs[1, :3]); axD = fig.add_subplot(gs[1, 3:6]); axE = fig.add_subplot(gs[1, 7:])
for ax, im, title, col in ((axA, img_lat, "hexagonal close packing, two layers", "#0d0d0d"),
                           (axB, img_sub, "after random 3 → 1 substitution", "#E64B35"),
                           (axC, img_a, "state A: three spheres", "#0d0d0d"),
                           (axD, img_b, "state B: one sphere, six contacts", "#E64B35")):
    ax.imshow(im); ax.set_axis_off()
    ax.set_title(title, fontsize=12.5, fontweight="bold", color=col, loc="left", pad=6)
axE.axhline(theory, color="#0d0d0d", lw=1.6, label=f"Theorem 7.7: leading term {theory:.4f}")
axE.plot(RS, var[1] / RS ** 3, "o", ms=5, color="#E64B35", alpha=0.35, mew=0, label="substituted, p = 1/2")
axE.plot(RS, var[0] / RS ** 3, "s", ms=4.5, color="#5E6B78", alpha=0.35, mew=0, label="perfect hcp (decays like 1/R)")
axE.plot(RS, (var[1] - var[0]) / RS ** 3, "o-", ms=6.5, lw=1.2, color="#E64B35", mec="white", mew=0.8,
         label="difference: the substitutions")
axE.set(xlim=(1, 15), ylim=(0, 0.62),
        xlabel="window radius R (sphere diameters)", ylabel="Var(N$_R$) / R$^3$")
axE.legend(frameon=False, fontsize=9.5, loc="upper right")
axE.text(1.3, 0.025, f"Monte Carlo: {NCFG} mark fields x {NCEN} windows", ha="left", fontsize=9, color="#62626e")
axE.set_title("not hyperuniform (L = 4)", fontsize=12.5, fontweight="bold", loc="left", pad=6)
fig.savefig(os.path.join(ASSETS, "hcp.png"), dpi=200, facecolor="white")
print("wrote assets/hcp.png")
with open(os.path.join(DATA, "hcp_variance.txt"), "w", encoding="utf-8") as f:
    f.write(f"# Var(N_R)/R^3, hcp, L = {L}, p = {P_SUB}, {NCFG} mark fields x {NCEN} windows; leading term {theory:.6f}\n")
    f.write("# R  perfect  substituted  difference\n")
    for R, a, b in zip(RS, var[0] / RS ** 3, var[1] / RS ** 3):
        f.write(f"{R:.0f} {a:.6f} {b:.6f} {b - a:.6f}\n")
print("wrote data/hcp_variance.txt")
