"""Numerical cross-check (not a proof) of Section 6.4: number variance for layered marks.

usage: python check_layered_variance.py [bound|exact|model|all]     (numpy, scipy)

Marks xi_z = eta_{z_1}.  Then  N_R = (D5 lattice count) - sum_a eta_a W_a,  with
W_a = sum over the layer z_1 = a of (#H_z in the ball) - [c_z in the ball].

  bound : checks the chain of inequalities in the proof of the limit-periodic theorem
          for the period-doubling sequence eta_a = v_2(a+1) mod 2:
              Var  >=  (2/9) 2^-J sum_a W_a^2  >=  kappa_4^2 R^8 / (5 L^8),
          and the layer bound W_a >= 3 kappa_4 R^4 / L^4 for |s_a| <= R/2.
  exact : variance from exact four-dimensional lattice-point counts, R <= 160.
  model : variance from the leading term 7 kappa_4 (R^2 - s^2)^2 / L^4, R up to ~8e4.

The variance is taken over window positions t_1 = L m + tau with m running over a long
stretch of the sequence (this samples the Haar phase omega), for a few random (tau, t_perp).
Hyperuniformity would need Var = o(R^5).
"""
import itertools
import sys
import time

import numpy as np
from scipy.signal import fftconvolve

L = 4
K4 = np.pi ** 2 / 2
PHI = (1 + 5 ** 0.5) / 2
rng = np.random.default_rng(7)


def sequences(n):
    a = np.arange(n, dtype=np.int64)
    th = 1 / PHI ** 2
    fib = (np.floor((a + 1) * th) - np.floor(a * th)).astype(np.float64)       # Sturmian (Fibonacci word)
    low = (a + 1) & -(a + 1)                                                   # lowest set bit of a+1
    pd = ((np.log2(low).astype(np.int64)) % 2).astype(np.float64)              # period doubling
    per = (a % 2).astype(np.float64)                                           # periodic control
    iid = (rng.random(n) < 0.5).astype(np.float64)                             # random layers
    return {"periodic(2)": per, "Fibonacci": fib, "period-doubling": pd, "iid layers": iid}


H0 = [(b2, b3, b4, 0.0) for b2, b3, b4 in itertools.product((0, 1), repeat=3) if (b2 + b3 + b4) % 2 == 0]
H1 = [(b2, b3, b4, 0.0) for b2, b3, b4 in itertools.product((0, 1), repeat=3) if (b2 + b3 + b4) % 2 == 1]
CC = (0.5, 0.5, 0.5, 0.0)


def sorted_sq(offset, R):
    """Sorted squared norms of the points L Z^4 + offset inside the 4-ball of radius R."""
    axes = []
    for o in offset:
        lo, hi = int(np.ceil((-R - o) / L)), int(np.floor((R - o) / L))
        axes.append((L * np.arange(lo, hi + 1) + o) ** 2)
    rest = (axes[1][:, None, None] + axes[2][None, :, None] + axes[3][None, None, :]).ravel()
    rest = rest[rest <= R * R]
    out = [d[d <= R * R] for d in (rest + x for x in axes[0])]
    return np.sort(np.concatenate(out))


def layer_index(R):
    J = int(R // L) + 2
    return np.arange(-J, J + 1)


def exact_tables(R, tperp, taus):
    """W_a for anchors with first coordinate s = L j - tau, exact lattice counts."""
    j = layer_index(R)
    res = {tau: np.zeros(len(j)) for tau in taus}
    for group, b1, sign in ((H0, 0.0, 1.0), (H1, 1.0, 1.0), ([CC], 0.5, -1.0)):
        for v in group:
            sq = sorted_sq(np.array(v) - tperp, R)
            for tau in taus:
                rho2 = R * R - (L * j - tau + b1) ** 2
                res[tau] += sign * np.searchsorted(sq, rho2, side="right")
    return res


def model_table(R, tau):
    s = L * layer_index(R) - tau
    r4 = lambda x: np.clip(R * R - x * x, 0, None) ** 2
    return K4 / L ** 4 * (4 * r4(s) + 4 * r4(s + 1) - r4(s + 0.5))


def var_F(eta, W):
    return fftconvolve(eta, W[::-1], mode="valid").var()      # F(m) = sum_j eta[m+j] W[j]


def report(title, rows, Rs):
    print("\n" + title)
    print(f"{'sequence':>16} " + " ".join(f"R={R:<9g}" for R in Rs) + "  local exponents")
    for name, vals in rows.items():
        ex = [np.log(vals[i + 1] / vals[i]) / np.log(Rs[i + 1] / Rs[i]) for i in range(len(Rs) - 1)]
        print(f"{name:>16} " + " ".join(f"{v / R ** 5:<11.3e}" for v, R in zip(vals, Rs)) + "  "
              + " ".join(f"{e:5.2f}" for e in ex))
    print("(entries are Var/R^5; hyperuniform needs this to tend to 0)")


mode = sys.argv[1] if len(sys.argv) > 1 else "all"

if mode in ("bound", "all"):
    pd = sequences(2 ** 17)["period-doubling"]
    print("proof chain for period doubling:  Var >= (2/9) 2^-J sum W^2 >= kappa4^2 R^8/(5 L^8)")
    print(f"{'R':>5} {'J':>3} {'2^J<=5R/L':>10} {'min W/(k4 R^4/L^4), |s|<=R/2':>30} {'Var':>12} {'(2/9)2^-J sum W^2':>18} {'k4^2R^8/(5L^8)':>15}  ok")
    for R in (20, 40, 80, 160):
        tau, tperp = rng.random() * L, rng.random(4) * L
        W = exact_tables(R, tperp, [tau])[tau]
        s = L * layer_index(R) - tau
        assert np.all(W[(s < -R - 1) | (s > R)] == 0)
        nA = (2 * R + 1) / L + 1
        J = int(np.ceil(np.log2(nA)))
        mid = np.abs(s) <= R / 2
        ratio = W[mid].min() / (K4 * R ** 4 / L ** 4)
        var = var_F(pd, W)
        lb1 = 2 / 9 * 2.0 ** -J * (W ** 2).sum()
        lb2 = K4 ** 2 * R ** 8 / (5 * L ** 8)
        ok = (2 ** J <= 5 * R / L) and (ratio >= 3) and (var >= lb1 >= lb2) and (mid.sum() >= R / L - 1)
        print(f"{R:5d} {J:3d} {str(2 ** J <= 5 * R / L):>10} {ratio:30.3f} {var:12.4e} {lb1:18.4e} {lb2:15.4e}  {ok}")

if mode in ("exact", "all"):
    Rs = [20, 40, 80, 160]
    seqs = sequences(2 ** 17)
    rows = {k: [] for k in seqs}
    for R in Rs:
        t0 = time.time()
        taus = list(rng.random(4) * L)
        acc = {k: [] for k in seqs}
        for _ in range(3 if R <= 80 else 2):
            tabs = exact_tables(R, rng.random(4) * L, taus)
            for tau in taus:
                for k, eta in seqs.items():
                    acc[k].append(var_F(eta, tabs[tau]))
        for k in seqs:
            rows[k].append(np.mean(acc[k]))
        print(f"exact R={R} done in {time.time() - t0:.0f}s", flush=True)
    report("exact layer counts", rows, Rs)

if mode in ("model", "all"):
    Rs = [20 * 2 ** i for i in range(13)]            # 20 .. 81920
    seqs = sequences(2 ** 22)
    rows = {k: [] for k in seqs}
    for R in Rs:
        taus = rng.random(3) * L
        for k, eta in seqs.items():
            rows[k].append(np.mean([var_F(eta, model_table(R, tau)) for tau in taus]))
    report("leading-term model, large R (the periodic control hits floating-point noise at the largest R)", rows, Rs)
