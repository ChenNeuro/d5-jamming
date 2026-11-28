"""Further checks: larger hcp supercell; hcp void geometry; D4 site (remove 6 -> insert 1)."""
import itertools, sys
import numpy as np
from general_jam import jam_lp, largest_void, wrap
from hcp_substitution import hcp, substitute, site_grid, s3, cz

rng = np.random.default_rng(11)
which = sys.argv[1] if len(sys.argv) > 1 else "all"

if which in ("hcp", "all"):
    n1, n2, n3 = 12, 6, 4
    P, box = hcp(n1, n2, n3)
    sites = site_grid(n1, n2, n3, 3, 2, 2)
    print(f"hcp {n1}x{n2}x{n3}: N={len(P)}, {len(sites)} cavities on grid (3,2,2)")
    for t in range(2):
        marks = rng.random(len(sites)) < 0.5
        Q = substitute(P, box, [s for s, m in zip(sites, marks) if m])
        jam_lp(Q, box, 1.0, seed=t, label=f"  random marks #{t} ({marks.sum()}/{len(sites)})")
    # geometry of the largest void next to one substituted site
    P, box = hcp(6, 4, 4)
    c = np.array([0.0, s3 / 3, cz / 2])
    Q = substitute(P, box, [c])
    best, where = largest_void(Q, box, around=c, radius=2.0, n_samples=600000, n_refine=120)
    v = where - c; v -= box * np.round(v / box)
    print(f"  largest void radius {best:.9f}, radius^2 = {best**2:.9f}; offset from the inserted centre {np.round(v, 6)} (|offset| = {np.linalg.norm(v):.6f})")
    # how many distinct local maxima above the octahedral-hole value 1/sqrt2?
    print(f"  octahedral hole of hcp: {2**-0.5:.6f}; tetrahedral: {(3/8)**0.5:.6f}")

if which in ("D4", "all"):
    D = 2 ** 0.5
    c0 = np.array([-1 / 3, -1.0, 2 / 3, 2 / 3])
    for M, p in ((6, 6), (8, 4), (6, 3)):
        g = np.array(list(itertools.product(range(M), repeat=4)), float)
        P = g[g.sum(1) % 2 == 0]
        box = np.full(4, float(M))
        shifts = [np.array(z, float) * p for z in itertools.product(range(M // p), repeat=4)]
        if p % 2:      # keep only shifts that are lattice vectors (even coordinate sum)
            shifts = [s for s in shifts if int(round(s.sum())) % 2 == 0]
        sites = [np.mod(c0 + s, M) for s in shifts]
        Pw = wrap(P, box)
        keep = np.ones(len(Pw), bool); ok = True; removed = []
        for c in sites:
            v = Pw - c; v -= box * np.round(v / box)
            close = (v ** 2).sum(1) < D * D - 1e-7
            removed.append(int(close.sum()))
            if (close & ~keep).any():
                ok = False
            keep &= ~close
        print(f"\nD4 box {M}^4 (N={len(P)}), site period {p}: {len(sites)} cavities, removed per cavity {sorted(set(removed))}, clusters disjoint: {ok}")
        if not ok:
            continue
        Q = np.vstack([Pw[keep], np.array(sites)])
        r = jam_lp(Q, box, D, label="  all substituted")
        jam_lp(Pw[keep], box, D, label="  cavities empty")
        best, where = largest_void(Q, box, n_samples=400000)
        print(f"  largest void: {best:.6f}  (saturated iff < D = {D:.6f})")
