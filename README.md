# D5 jamming

Sources for **Saturated, Strictly Jammed Periodic Approximants with a Non-Hyperuniform Random Limit in Dimension Five**

Yihao Chen, College of Engineering, Peking University

- Paper (PDF): [d5_jamming.pdf](d5_jamming.pdf); LaTeX source: [d5_jamming.tex](d5_jamming.tex)
- arXiv: link to be added
- Numerical cross-checks: [check_finite.py](check_finite.py), [check_jamming_lp.py](check_jamming_lp.py), [check_bar_nullity.py](check_bar_nullity.py)
- Research notes, revision log and prior-art search (Chinese): [NOTES.zh.md](NOTES.zh.md)

In the root lattice D5, a cluster of eight spheres can be replaced by a single sphere without losing saturation or strict jamming. Doing this at random in the cells of a sublattice gives saturated packings of identical spheres whose periodic approximants are strictly jammed with respect to every period lattice, but whose number variance grows like the window volume. Under the periodic-boundary notion of strict jamming this contradicts, in dimension five, the original Torquato–Stillinger conjecture that strictly jammed saturated packings are hyperuniform. It does not contradict the later "defect-free" refinement of that conjecture.

## Status

This is a preprint draft. Please read it with the following in mind.

- **Not peer reviewed, and not independently verified.** The proofs have been checked line by line with AI assistance and cross-checked numerically in small cases; no human expert has refereed them yet.
- **Numerical checks are sanity checks, not proofs.** A linear-programming test of first-order strict jamming passes for the smallest supercell (L = M = 4); the bar framework on intact contact lines has a five-dimensional null space for (L, M) = (4,4), (4,8), (8,8); random searches find no void of radius √2. The full linear program for larger cells did not finish.
- **The Lean file is partial and has never been compiled.** [D5Jamming.lean](D5Jamming.lean) states scalar inequalities and finite modular checks for the instance L = 8 only. The paper does not rely on it.
- **Scope.** Strict jamming is proved for periodic packings (all period lattices). For nonperiodic realizations the paper proves rigidity against finitely supported corrections and first-order rigidity against corrections vanishing at infinity; see the paper for what is and is not claimed about infinite packings. Dimensions two and three are not addressed.

## Reproducing the checks

Python 3 with numpy and scipy.

```sh
python check_finite.py                      # exact modular certificates, L = 4..12
python check_jamming_lp.py 4 4 backbone     # LP test of strict jamming, ~15 s
python check_jamming_lp.py 4 4 fillB        # same, every cavity substituted
python check_jamming_lp.py 2 4 backbone     # negative control: reports unjamming
python check_bar_nullity.py 8 8             # null space dimension, ~4 min
```

Compile the paper with `pdflatex d5_jamming.tex` (twice) or `latexmk -pdf d5_jamming.tex`.

## Citation

```bibtex
@misc{chen2026d5jamming,
  title  = {Saturated, Strictly Jammed Periodic Approximants with a Non-Hyperuniform Random Limit in Dimension Five},
  author = {Chen, Yihao},
  year   = {2026},
  note   = {Preprint}
}
```

© 2026 the author.
