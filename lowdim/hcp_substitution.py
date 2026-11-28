"""hcp 3 -> 1 substitution: larger supercells, many cavities, random marks, controls."""
import itertools, sys
import numpy as np
from general_jam import jam_lp, largest_void, wrap

s3 = 3 ** 0.5
cz = (8 / 3) ** 0.5
D = 1.0


def hcp(n1, n2, n3):
    A = [(0, 0), (0.5, s3 / 2)]
    Bm = [(0.5, s3 / 6), (0.0, s3 / 6 + s3 / 2)]
    pts = []
    for i, j, k in itertools.product(range(n1), range(n2), range(n3)):
        for x, y in A:
            pts.append((x + i, y + j * s3, k * cz))
        for x, y in Bm:
            pts.append((x + i, y + j * s3, k * cz + cz / 2))
    return np.array(pts), np.array([n1, n2 * s3, n3 * cz], float)


def substitute(P, box, sites, insert=True):
    P = wrap(P, box)
    keep = np.ones(len(P), bool)
    for c in sites:
        v = P - c
        v -= box * np.round(v / box)
        close = (v ** 2).sum(1) < D * D - 1e-7
        assert close.sum() == 3, close.sum()
        assert not (close & ~keep).any(), "clusters overlap"
        keep &= ~close
    Q = P[keep]
    if insert and len(sites):
        Q = np.vstack([Q, np.array(sites)])
    return Q


def site_grid(n1, n2, n3, p1, p2, p3):
    """C-sites in B layers on the coarse grid (p1, p2*sqrt3, p3*cz)."""
    return [np.array([i * p1, s3 / 3 + j * p2 * s3, cz / 2 + k * p3 * cz])
            for i in range(n1 // p1) for j in range(n2 // p2) for k in range(n3 // p3)]


rng = np.random.default_rng(3)
print("controls")
sc = np.array(list(itertools.product(range(3), repeat=3)), float)
jam_lp(sc, np.array([3.0, 3, 3]), 1.0, label="  simple cubic (expect False)")
P, box = hcp(4, 2, 2)
jam_lp(P, box, D, label="  perfect hcp 4x2x2")

for (n1, n2, n3), (p1, p2, p3) in (((6, 3, 3), (6, 3, 3)), ((8, 4, 2), (4, 2, 2)), ((8, 4, 4), (4, 2, 2)),
                                   ((6, 4, 4), (3, 2, 2)), ((6, 4, 2), (3, 2, 1)), ((6, 3, 2), (2, 1, 1))):
    P, box = hcp(n1, n2, n3)
    sites = site_grid(n1, n2, n3, p1, p2, p3)
    print(f"\nsupercell {n1}x{n2}x{n3} (N={len(P)}), site grid period ({p1},{p2},{p3}): {len(sites)} cavities")
    try:
        Q = substitute(P, box, sites)
    except AssertionError as e:
        print("   not admissible:", e); continue
    r = jam_lp(Q, box, D, label="  all substituted")
    if not r["trivial"]:
        continue
    for t in range(3):
        marks = rng.random(len(sites)) < 0.5
        Qr = substitute(P, box, [s for s, m in zip(sites, marks) if m])
        jam_lp(Qr, box, D, seed=t, label=f"  random marks #{t} ({marks.sum()}/{len(sites)})")
    best, where = largest_void(Q, box, n_samples=400000)
    print(f"  largest void (all substituted): {best:.6f}   (< 1 means saturated)")
