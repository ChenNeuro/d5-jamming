"""Generate the images and data used by the project page (index.html) and README.

usage: python make_page_assets.py            (needs numpy, pillow, matplotlib)

What is drawn, exactly
----------------------
All sphere pictures show the three-dimensional cross-section  x4 = 1/2, x5 = 0
of the five-dimensional packing X_xi of the paper, for cavity period L = 4.

* A lattice centre (x1,...,x5) of D5 meets this 3-flat iff x5 = 0 and x4 in {0,1};
  it is then at distance 1/2 from the flat, so it appears as a ball of radius
  sqrt(1/2 - 1/4) = 1/2 centred at (x1,x2,x3).  Every integer point of Z^3 occurs
  exactly once (x4 is fixed by parity): the section of D5 is the simple cubic
  arrangement of touching balls of radius 1/2.
* The eight centres of a cavity cluster H_z are cut at the corners of the unit
  cube 4z + {0,1}^3.
* An inserted centre c_z lies in the flat, so it appears with its full radius
  1/sqrt(2) at the centre of that cube.  All spheres are congruent in R^5; the
  apparent size difference is an effect of the section and is stated in captions.

Only two layers x3 in {0,1} of the section are drawn.  Substitutions are one
draw of independent Bernoulli(1/2) marks (seed below); nothing is retouched.

The structure-factor points are a direct evaluation of
    S(k) = |sum_x exp(-i k.x)|^2 / N
over explicit coordinates of periodic configurations (L = 4, cell 16^5), averaged
over independent Bernoulli(1/2) configurations; error bars are standard errors
of the mean over configurations.  The curve is the diffuse structure factor of
Section 6.3 of the paper, p(1-p)|Delta(k)|^2 / (L^5/2 - 7p).
"""
import itertools
import json
import os

import numpy as np
from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.join(HERE, "assets")
DATA = os.path.join(HERE, "data")
os.makedirs(ASSETS, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

L = 4
P = 0.5
SEED_MARKS = 20261128          # marks of the 3 x 3 cavities drawn in the hero
SEED_SK = 5                    # structure-factor ensemble
N_SK = 400                     # configurations in the ensemble
M_SK = 16                      # supercell side for the ensemble (n = 4)

GREY = np.array([0xA9, 0xB0, 0xB7]) / 255.0     # lattice spheres
DARK = np.array([0x5E, 0x6B, 0x78]) / 255.0     # the eight spheres of a cavity cluster
RED = np.array([0xE6, 0x4B, 0x35]) / 255.0      # inserted sphere
INK = (13, 13, 13)
R_LAT = 0.5
R_NEW = 2 ** -0.5


# ----------------------------------------------------------------------------
# a small orthographic z-buffer renderer for spheres
# ----------------------------------------------------------------------------
class View:
    def __init__(self, phi_deg, eps_deg, width, height, scale, center):
        self.cp, self.sp = np.cos(np.radians(phi_deg)), np.sin(np.radians(phi_deg))
        self.ce, self.se = np.cos(np.radians(eps_deg)), np.sin(np.radians(eps_deg))
        self.W, self.H, self.scale = width, height, scale
        self.cx, self.cy = center

    def view_coords(self, x, y, z):
        X = x * self.cp + y * self.sp                 # screen right
        Yp = -x * self.sp + y * self.cp               # away from the camera, on the ground
        return X, z * self.ce + Yp * self.se, z * self.se - Yp * self.ce   # right, up, towards camera

    def pixel(self, x, y, z):
        X, Y, _ = self.view_coords(x, y, z)
        return ((X - self.cx) * self.scale + self.W / 2, self.H / 2 - (Y - self.cy) * self.scale)


def render(spheres, view, ss=2, zrange=(-0.5, 1.5), background=None):
    """spheres: iterable of (x, y, z, radius, rgb). Returns an RGB PIL image."""
    Wp, Hp, s = view.W * ss, view.H * ss, view.scale * ss
    if background is None:
        rgb = np.ones((Hp, Wp, 3), np.float32)
    else:
        rgb = np.asarray(background.resize((Wp, Hp), Image.LANCZOS), np.float32) / 255.0
        rgb = rgb.copy()
    zbuf = np.full((Hp, Wp), -1e9, np.float32)
    light = np.array([-0.45, 0.55, 0.70])
    light /= np.linalg.norm(light)
    half = light + np.array([0.0, 0.0, 1.0])
    half /= np.linalg.norm(half)
    for x, y, z, r, col in spheres:
        X, Y, D = view.view_coords(x, y, z)
        px = (X - view.cx) * s + Wp / 2
        py = Hp / 2 - (Y - view.cy) * s
        R = r * s
        x0, x1 = max(int(np.floor(px - R)), 0), min(int(np.ceil(px + R)) + 1, Wp)
        y0, y1 = max(int(np.floor(py - R)), 0), min(int(np.ceil(py + R)) + 1, Hp)
        if x0 >= x1 or y0 >= y1:
            continue
        U, V = np.meshgrid((np.arange(x0, x1) + 0.5 - px) / s, -(np.arange(y0, y1) + 0.5 - py) / s)
        q = r * r - U * U - V * V
        inside = q > 0
        nz = np.sqrt(np.where(inside, q, 0.0))
        depth = D + nz
        upd = inside & (depth > zbuf[y0:y1, x0:x1])
        if not upd.any():
            continue
        nu, nv, nd = U / r, V / r, nz / r
        diff = np.clip(nu * light[0] + nv * light[1] + nd * light[2], 0, 1)
        spec = np.clip(nu * half[0] + nv * half[1] + nd * half[2], 0, 1) ** 60
        height = z + r * (nv * view.ce + nd * view.se)            # world height of the surface point
        cue = 0.76 + 0.24 * np.clip((height - zrange[0]) / (zrange[1] - zrange[0]), 0, 1)
        shade = (0.42 + 0.58 * diff) * cue * (0.70 + 0.30 * np.sqrt(nd))
        c = np.clip(np.asarray(col)[None, None, :] * shade[..., None] + 0.22 * spec[..., None], 0, 1)
        rgb[y0:y1, x0:x1][upd] = c[upd]
        zbuf[y0:y1, x0:x1][upd] = depth[upd]
    img = Image.fromarray((rgb * 255 + 0.5).astype(np.uint8), "RGB")
    return img.resize((view.W, view.H), Image.LANCZOS)


def fit(spheres, phi_deg, eps_deg, width, height, margin=40):
    """A view whose frame contains every sphere with the given pixel margin."""
    v = View(phi_deg, eps_deg, width, height, 1.0, (0.0, 0.0))
    box = [np.inf, -np.inf, np.inf, -np.inf]
    for x, y, z, r, _ in spheres:
        X, Y, _d = v.view_coords(x, y, z)
        box = [min(box[0], X - r), max(box[1], X + r), min(box[2], Y - r), max(box[3], Y + r)]
    v.scale = min((width - 2 * margin) / (box[1] - box[0]), (height - 2 * margin) / (box[3] - box[2]))
    v.cx, v.cy = (box[0] + box[1]) / 2, (box[2] + box[3]) / 2
    return v


# ----------------------------------------------------------------------------
# scenes (cross-section x4 = 1/2, x5 = 0; layers x3 in {0, 1})
# ----------------------------------------------------------------------------
NCAV = 3
RANGE = range(-1, L * NCAV - 1)          # x1, x2 = -1 .. 10


def in_cluster(a):
    return a % L in (0, 1)


def slab(marks, x2_values=RANGE):
    """marks[(z1, z2)] = 1 where the cluster is replaced by one sphere, None for the lattice."""
    out = []
    for x1, x2, x3 in itertools.product(RANGE, x2_values, (0, 1)):
        cluster = in_cluster(x1) and in_cluster(x2)
        if cluster and marks is not None and marks[(x1 // L, x2 // L)]:
            continue
        out.append((x1, x2, x3, R_LAT, DARK if cluster else GREY))
    if marks is not None:
        for (z1, z2), m in marks.items():
            if m and (L * z2) in x2_values:
                out.append((L * z1 + 0.5, L * z2 + 0.5, 0.5, R_NEW, RED))
    return out


rng = np.random.default_rng(SEED_MARKS)
MARKS = {(z1, z2): int(rng.random() < P) for z1 in range(NCAV) for z2 in range(NCAV)}
print("marks (z1, z2) -> state B:", MARKS, " substituted:", sum(MARKS.values()), "of", len(MARKS))

# the row shown in the strip: the first row (front to back) containing both states
ROW = next((j for j in range(NCAV) if 0 < sum(MARKS[(i, j)] for i in range(NCAV)) < NCAV), 0)
STRIP_X2 = range(L * ROW, L * ROW + 3)   # cluster rows and one row behind them (front row cut away)

MAIN = fit(slab(None), 25, 45, 2400, 1800, margin=60)
STRIP = fit(slab(None, STRIP_X2), 0, 24, 2400, 620, margin=30)


def boxed(img):
    """Outline, on the main view, the rows that the strip magnifies."""
    d = ImageDraw.Draw(img)
    a, b = -1.55, L * NCAV - 1.45
    y0, y1, zt = L * ROW - 0.55, L * ROW + 2.55, 1.5
    pts = [MAIN.pixel(a, y0, zt), MAIN.pixel(b, y0, zt), MAIN.pixel(b, y1, zt), MAIN.pixel(a, y1, zt)]
    d.line(pts + [pts[0]], fill=INK, width=6, joint="curve")
    return img


def save(img, name, quality=88):
    path = os.path.join(ASSETS, name)
    img.save(path, quality=quality, method=6) if name.endswith(".webp") else img.save(path)
    print("wrote", os.path.relpath(path, HERE), img.size)


hero_lat = boxed(render(slab(None), MAIN))
hero_sub = boxed(render(slab(MARKS), MAIN))
zoom_lat = render(slab(None, STRIP_X2), STRIP)
zoom_sub = render(slab(MARKS, STRIP_X2), STRIP)
save(hero_lat, "hero_lattice.webp"); save(hero_sub, "hero_subst.webp")
save(zoom_lat, "hero_lattice_zoom.webp"); save(zoom_sub, "hero_subst_zoom.webp")

# one cavity, before and after
corners = list(itertools.product((0, 1), repeat=3))
MOTIF = fit([(x, y, z, R_LAT, DARK) for x, y, z in corners], 28, 22, 900, 760, margin=36)
motif_a = render([(x, y, z, R_LAT, DARK) for x, y, z in corners], MOTIF, zrange=(-0.5, 1.5))
ghost = Image.new("RGB", (MOTIF.W, MOTIF.H), "white")
gd = ImageDraw.Draw(ghost)
for p, q in itertools.combinations(corners, 2):
    if sum(abs(a - b) for a, b in zip(p, q)) == 1:
        gd.line([MOTIF.pixel(*p), MOTIF.pixel(*q)], fill=(170, 176, 183), width=3)
for p in corners:                                    # outlines of the eight removed spheres
    cxp, cyp = MOTIF.pixel(*p)
    rr = R_LAT * MOTIF.scale
    n_dash = 44
    for i in range(0, n_dash, 2):
        gd.arc([cxp - rr, cyp - rr, cxp + rr, cyp + rr], 360 * i / n_dash, 360 * (i + 1) / n_dash,
               fill=(120, 130, 140), width=3)
motif_b = render([(0.5, 0.5, 0.5, R_NEW, RED)], MOTIF, zrange=(-0.5, 1.5), background=ghost)
save(motif_a, "motif_eight.webp"); save(motif_b, "motif_one.webp")


# ----------------------------------------------------------------------------
# structure factor: direct sums over explicit configurations
# ----------------------------------------------------------------------------
def theory_S(k, p=P, period=L):
    """Diffuse structure factor along e1: p(1-p)|Delta|^2/(L^5/2-7p), |Delta|^2 = (1 - 8 cos(k/2))^2."""
    return p * (1 - p) * (1 - 8 * np.cos(k / 2)) ** 2 / (period ** 5 / 2 - 7 * p)


n = M_SK // L
grid = np.indices((M_SK,) * 5, dtype=np.int16).reshape(5, -1).T
grid = grid[grid.sum(1) % 2 == 0]
hole = np.all(grid[:, :4] % L <= 1, axis=1) & (grid[:, 4] % L == 0)
backbone = grid[~hole].astype(float)
H = np.array([b + (0,) for b in itertools.product((0, 1), repeat=4) if sum(b) % 2 == 0], float)
C = np.array([[0.5, 0.5, 0.5, 0.5, 0.0]])
anchors = np.array(list(itertools.product(range(n), repeat=5)), float) * L
js = np.array([j for j in range(1, M_SK) if j % n != 0])          # skip Bragg positions of L Z^5
ks = 2 * np.pi * js / M_SK
kvec = np.zeros((len(ks), 5)); kvec[:, 0] = ks
amp_backbone = np.exp(-1j * backbone @ kvec.T).sum(0)             # direct sum over the backbone
rng = np.random.default_rng(SEED_SK)
vals = np.empty((N_SK, len(ks)))
for t in range(N_SK):
    xi = rng.random(len(anchors)) < P
    fill = np.vstack([(anchors[~xi][:, None, :] + H[None]).reshape(-1, 5),
                      (anchors[xi][:, None, :] + C[None]).reshape(-1, 5)])
    amp = amp_backbone + np.exp(-1j * fill @ kvec.T).sum(0)
    vals[t] = np.abs(amp) ** 2 / (len(backbone) + len(fill))
S_mean, S_sem = vals.mean(0), vals.std(0, ddof=1) / np.sqrt(N_SK)
print("k        simulated      s.e.m.     theory")
for k, a, b in zip(ks, S_mean, S_sem):
    print(f"{k:6.3f}   {a:.5f}   {b:.5f}   {theory_S(k):.5f}")
payload = dict(L=L, p=P, cell=M_SK, centres=int(len(backbone) + 4.5 * len(anchors)),
               configurations=N_SK, seed=SEED_SK,
               k=[round(float(v), 6) for v in ks], S=[round(float(v), 6) for v in S_mean],
               sem=[round(float(v), 6) for v in S_sem])
with open(os.path.join(DATA, "sk.js"), "w", encoding="utf-8", newline="\n") as f:
    f.write("window.D5_SK = " + json.dumps(payload) + ";\n")
print("wrote data/sk.js")


# ----------------------------------------------------------------------------
# static figure for the README
# ----------------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.8, "pdf.fonttype": 42})
fig = plt.figure(figsize=(12, 8.4), dpi=200, facecolor="white", layout="constrained")
gs = fig.add_gridspec(2, 12, height_ratios=[1.55, 1.0])
axA = fig.add_subplot(gs[0, :6]); axB = fig.add_subplot(gs[0, 6:])
axC = fig.add_subplot(gs[1, :3]); axD = fig.add_subplot(gs[1, 3:6]); axE = fig.add_subplot(gs[1, 7:])
for ax, im, title, col in ((axA, hero_lat, "D$_5$ lattice packing", "#0d0d0d"),
                           (axB, hero_sub, "after random 8 → 1 substitution", "#E64B35"),
                           (axC, motif_a, "one cavity: eight spheres", "#0d0d0d"),
                           (axD, motif_b, "replaced by one sphere", "#E64B35")):
    ax.imshow(im); ax.set_axis_off()
    ax.set_title(title, fontsize=12.5, fontweight="bold", color=col, loc="left", pad=6)
kk = np.linspace(0, 2 * np.pi, 600)
axE.plot(kk, theory_S(kk), color="#0d0d0d", lw=1.6, label="theory, diffuse part (Sec. 6.3)", zorder=2)
axE.errorbar(ks, S_mean, yerr=S_sem, fmt="o", ms=5.5, color="#E64B35", mec="white", mew=0.8,
             ecolor="#E64B35", elinewidth=1.1, capsize=2.5, zorder=3,
             label=f"direct sum, mean ± s.e.m. (n = {N_SK} configurations)")
axE.axhline(0, color="#5E6B78", lw=1.4, ls=(0, (4, 3)), zorder=1, label="D$_5$ lattice: 0 between Bragg peaks")
s0 = theory_S(0.0)
axE.plot([0], [s0], marker="s", ms=7, color="#0d0d0d", clip_on=False, zorder=4)
axE.text(0.16, s0 + 0.0042, f"S(k → 0) = {s0:.3f} > 0", fontsize=11, fontweight="bold", va="bottom")
axE.set(xlim=(0, 2 * np.pi), ylim=(-0.002, 0.058), xlabel="wavenumber k along e$_1$ (lattice units)",
        ylabel="structure factor S(k)")
axE.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi], ["0", "π/2", "π", "3π/2", "2π"])
axE.legend(frameon=False, fontsize=9.5, loc="upper left", bbox_to_anchor=(0.0, 1.0))
axE.set_title("not hyperuniform (L = 4, p = 1/2)", fontsize=12.5, fontweight="bold", loc="left", pad=6)
fig.savefig(os.path.join(ASSETS, "hero.png"), dpi=200, facecolor="white")
print("wrote assets/hero.png")
