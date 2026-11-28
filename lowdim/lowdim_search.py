"""Search for 'locked insertion sites' in sphere packings of low dimension.

A site is a point c that is NOT a centre of the packing P (diameter D) such that the centres at
distance exactly D from c positively span R^d.  Removing the cluster C(c) = {x in P : |x-c| < D}
and inserting one sphere at c is then a non-overlapping substitution in which the new sphere is
locked by contacts, exactly as in the D5 construction (there |C| = 8, 16 contacts).

Completeness: if c is such a site, translate so that one contact is the origin; the other
contacts lie within 2D of it.  With V = {v in P - x0 : 0 < |v| <= 2D}, any d-1 further contacts
that are linearly independent determine c up to two choices (d-1 linear equations c.v = |v|^2/2
and |c| = D).  We enumerate all (d-1)-subsets of V.
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import linprog

TOL = 1e-8


def enum_lattice(B, rmax, shift=None):
    """All points n.B + shift with norm <= rmax."""
    d = B.shape[0]
    Binv = np.linalg.inv(B)
    bound = [int(np.ceil((rmax + (0 if shift is None else np.linalg.norm(shift))) * np.linalg.norm(Binv[:, i]))) + 1
             for i in range(d)]
    grids = np.meshgrid(*[np.arange(-b, b + 1) for b in bound], indexing="ij")
    n = np.stack([g.ravel() for g in grids], 1)
    pts = n @ B
    if shift is not None:
        pts = pts + shift
    return pts[(pts ** 2).sum(1) <= rmax ** 2 + TOL]


def from_gram(roots):
    """Orthonormal coordinates for the lattice spanned by the given vectors (rows)."""
    G = roots @ roots.T
    return np.linalg.cholesky(G)


def positively_spans(U):
    """Do the rows of U positively span R^d?  (0 in the interior of their convex hull)"""
    m, d = U.shape
    if m < d + 1 or np.linalg.matrix_rank(U, tol=1e-7) < d:
        return False
    # maximise t subject to sum lam_i u_i = 0, sum lam_i = 1, lam_i >= t
    c = np.zeros(m + 1); c[-1] = -1
    A_eq = np.zeros((d + 1, m + 1)); A_eq[:d, :m] = U.T; A_eq[d, :m] = 1
    b_eq = np.zeros(d + 1); b_eq[d] = 1
    A_ub = np.zeros((m, m + 1)); A_ub[:, :m] = -np.eye(m); A_ub[:, -1] = 1
    r = linprog(c, A_ub=A_ub, b_ub=np.zeros(m), A_eq=A_eq, b_eq=b_eq, bounds=[(None, None)] * (m + 1), method="highs")
    return r.status == 0 and -r.fun > 1e-7


def search(name, B, D, motif=None, vmax=None, verbose=True):
    d = B.shape[0]
    motif = np.zeros((1, d)) if motif is None else np.asarray(motif, float)
    found = {}
    t0 = time.time()
    n_sub = 0
    for j, origin in enumerate(motif):
        # structure seen from this motif point
        P = np.vstack([enum_lattice(B, 2 * D + 1e-6, shift=m - origin) for m in motif])
        nrm = (P ** 2).sum(1)
        P = P[np.argsort(nrm)]; nrm = np.sort(nrm)
        assert nrm[0] < TOL
        V = P[1:]; vn = nrm[1:]
        assert abs(vn.min() - D * D) < 1e-6, (name, vn.min(), D * D)
        if vmax is not None:                       # optional truncation (search then not exhaustive)
            keep = vn <= vmax + TOL; Vs, vs = V[keep], vn[keep]
        else:
            Vs, vs = V, vn
        idx = np.array(list(itertools.combinations(range(len(Vs)), d - 1)), dtype=np.int32)
        n_sub += len(idx)
        for chunk in np.array_split(idx, max(1, len(idx) // 200000)):
            A = Vs[chunk]                                    # (N, d-1, d)
            b = vs[chunk] / 2                                # (N, d-1)
            G = A @ A.transpose(0, 2, 1)                     # Gram of the d-1 vectors
            ok = np.abs(np.linalg.det(G)) > 1e-7
            A, b, G = A[ok], b[ok], G[ok]
            if not len(A):
                continue
            coef = np.linalg.solve(G, b[..., None])[..., 0]
            c0 = np.einsum("ni,nij->nj", coef, A)            # minimum-norm solution, lies in span
            h2 = D * D - (c0 ** 2).sum(1)
            ok = h2 > -TOL
            A, c0, h2 = A[ok], c0[ok], np.clip(h2[ok], 0, None)
            if not len(A):
                continue
            # unit normal to the span of the d-1 vectors: null vector of A
            _, _, vt = np.linalg.svd(A)
            nvec = vt[:, -1, :]
            for sgn in (1.0, -1.0):
                C = c0 + sgn * np.sqrt(h2)[:, None] * nvec
                d2 = ((C[:, None, :] - P[None, :, :]) ** 2).sum(2)
                on = np.abs(d2 - D * D) < 1e-7
                inside = d2 < D * D - 1e-7
                cand = np.nonzero((on.sum(1) >= d + 1) & (inside.sum(1) >= 1))[0]
                for i in cand:
                    c = C[i]
                    if d2[i].min() < 1e-9:
                        continue                              # c is itself a centre
                    S = P[on[i]] - c
                    key = (int(inside[i].sum()), int(on[i].sum()),
                           tuple(np.round(np.sort(np.sqrt(d2[i][inside[i]])), 5)))
                    if key in found:
                        continue
                    if positively_spans(S):
                        nxt = np.sqrt(d2[i][d2[i] > D * D + 1e-7].min())
                        found[key] = dict(c=c + origin, removed=key[0], contacts=key[1], cluster_dist=key[2], next_shell=nxt)
    if verbose:
        tag = "" if vmax is None else f" [TRUNCATED to |v|^2 <= {vmax}: not exhaustive]"
        print(f"\n{name}: d={d}, D^2={D * D:.4g}, {(d - 1)}-subsets tested: {n_sub:,} ({time.time() - t0:.0f}s){tag}")
        if not found:
            print("   no locked insertion site")
        for k, v in sorted(found.items()):
            dist = ", ".join(f"{x:.4f}x{c}" for x, c in zip(*np.unique(np.array(v["cluster_dist"]), return_counts=True)))
            print(f"   SITE: remove {v['removed']} -> insert 1 ; contacts {v['contacts']} ; cluster at distances [{dist}] (D={D:.4f}) ; c ~ {np.round(v['c'], 4)}")
    return found


def Dn(n):
    B = np.zeros((n, n))
    for i in range(n - 1):
        B[i, i], B[i, i + 1] = 1, -1
    B[n - 1, n - 2], B[n - 1, n - 1] = 1, 1
    return B


def An(n):
    R = np.zeros((n, n + 1))
    for i in range(n):
        R[i, i], R[i, i + 1] = 1, -1
    return from_gram(R)


if __name__ == "__main__":
    which = sys.argv[1:] or ["A2", "fcc", "hcp", "bcc", "D4", "A4", "D5"]
    s3, s2 = 3 ** 0.5, 2 ** 0.5
    for w in which:
        if w == "A2":
            search("A2 (triangular)", np.array([[1, 0], [0.5, s3 / 2]]), 1.0)
        elif w == "fcc":
            search("fcc = D3", Dn(3), s2)
        elif w == "hcp":
            a3 = (8 / 3) ** 0.5
            search("hcp", np.array([[1, 0, 0], [0.5, s3 / 2, 0], [0, 0, a3]]), 1.0,
                   motif=[[0, 0, 0], [0.5, s3 / 6, a3 / 2]])
        elif w == "bcc":
            search("bcc", np.array([[2.0, 0, 0], [0, 2, 0], [1, 1, 1]]), s3)
        elif w == "D4":
            search("D4", Dn(4), s2)
        elif w == "A4":
            search("A4", An(4), s2)
        elif w == "D5":
            search("D5 (control)", Dn(5), s2, vmax=4)
        elif w == "A5":
            search("A5", An(5), s2, vmax=4)
        elif w == "D5full6":
            search("D5 (|v|^2<=6)", Dn(5), s2, vmax=6)
