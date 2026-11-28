# D5 jamming

Project page for **Saturated, Strictly Jammed Periodic Approximants with a Non-Hyperuniform Random Limit in Dimensions Three and Five**

Yihao Chen, College of Engineering, Peking University

- Project page: https://chenneuro.github.io/d5-jamming/
- Paper (PDF): [d5_jamming.pdf](d5_jamming.pdf); LaTeX source: [d5_jamming.tex](d5_jamming.tex)
- arXiv: link to be added
- Numerical cross-checks: [check_finite.py](check_finite.py), [check_jamming_lp.py](check_jamming_lp.py), [check_bar_nullity.py](check_bar_nullity.py), [check_layered_variance.py](check_layered_variance.py)

![Cross-sections of the D5 lattice packing before and after the eight-to-one substitution, one cavity in both states, and the structure factor, which stays positive as k goes to 0](assets/hero.png)

*Top: a three-dimensional cross-section (x₄ = ½, x₅ = 0) of the five-dimensional packing, two layers deep, before and after one random draw of substitutions at p = ½. Lattice spheres are cut off-centre and look smaller than an inserted sphere, which is cut through its centre; all spheres are congruent. Bottom right: structure factor along a coordinate axis for L = 4, p = ½; points are direct sums over 400 periodic configurations (mean ± s.e.m.), the curve is the diffuse part from Section 6.3.*

![Two layers of the hexagonal close packing before and after random three-for-one substitutions, one cavity in both states between its six contacts, and a Monte Carlo estimate of the number variance](assets/hcp.png)

*The three-dimensional construction (Section 7). Top: a complete A layer and the cavity layer above it, before and after one random draw at p = ½; spheres are drawn at true size. Bottom left: one cavity in both states with the six spheres of the adjacent layers that hold the inserted sphere. Bottom right: Monte Carlo Var(N_R)/R³ (76,800 centres, 64 mark fields × 1,500 windows); the difference between the substituted and the perfect packing approaches the leading term of Theorem 7.7.*

In the root lattice D5, a cluster of eight spheres can be replaced by a single sphere without losing saturation or strict jamming. Doing this at random in the cells of a sublattice gives saturated packings of identical spheres whose periodic approximants are strictly jammed with respect to every period lattice, but whose number variance grows like the window volume. Under the periodic-boundary notion of strict jamming this contradicts, in dimension five, the original Torquato–Stillinger conjecture that strictly jammed saturated packings are hyperuniform. Randomness is not essential: a deterministic, limit-periodic arrangement of the substitutions, in which every bounded patch recurs periodically, has number variance at least cR⁸ (Section 6.4). The same mechanism works in dimension three (Section 7): in the hexagonal close packing, three spheres of a layer are exchanged for one sphere at the unoccupied position of that layer, and the paper proves saturation, strict jamming for every period lattice, and non-hyperuniformity under random exchanges. The later "defect-free" refinement of the conjecture comes without a definition of defect, so no counterexample to it is claimed; dimension two is not addressed.

## Status

Preprint, not yet peer reviewed. The proofs were checked line by line with AI assistance and cross-checked numerically on small cells; what was run, and what was not, is listed in [NOTES.zh.md](NOTES.zh.md) (Chinese). [D5Jamming.lean](D5Jamming.lean) machine-checks the scalar inequalities and finite modular certificates used in the proofs (22 lemmas; compiles with Lean 4.37.0-rc1 and mathlib, no `sorry`, standard axioms only). It does not formalize the geometric reductions, so it is a check of the algebra, not of the theorems.

## Reproducing

Python 3 with numpy and scipy; the figures also need pillow and matplotlib.

```sh
python check_finite.py                      # exact modular certificates, L = 4..12
python check_jamming_lp.py 4 4 backbone     # LP test of strict jamming, ~15 s
python check_jamming_lp.py 4 4 fillB        # same, every cavity substituted
python check_jamming_lp.py 2 4 backbone     # negative control: reports unjamming
python check_bar_nullity.py 8 8             # null space dimension, ~4 min
python check_layered_variance.py            # Section 6.4: proof chain and variance exponents, ~1 min
python make_page_assets.py                  # images and data for the project page
python lowdim/hcp_stress_certificate.py     # Section 7: exact check of the equilibrium stress, L = 4..7
python lowdim/hcp_checks.py                 # Section 7: geometry, saturation inequalities, LP, voids (run inside lowdim/)
python lowdim/lowdim_search.py              # exhaustive search for substitution sites in low dimensions
```

Compile the paper with `pdflatex d5_jamming.tex` (twice) or `latexmk -pdf d5_jamming.tex`.

## Citation

```bibtex
@misc{chen2026d5jamming,
  title  = {Saturated, Strictly Jammed Periodic Approximants with a Non-Hyperuniform Random Limit in Dimensions Three and Five},
  author = {Chen, Yihao},
  year   = {2026},
  note   = {Preprint}
}
```

## About this repository

The project page is a self-contained static site (`index.html`, `assets/`, `data/`). It loads nothing from other servers. Every figure is computed from the construction itself by `make_page_assets.py`.

© 2026 the author.
