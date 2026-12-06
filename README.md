# The weight spectrum of the ternary Reed–Muller codes RM_3(2m−5, m)

**Proves Conjecture 1 of M. Shi, Z. Xing and P. Solé, *Weight spectra of some families of GRM codes*, arXiv:2609.13653,
for c = 5, and determines the exceptional set exactly:**

  wt(RM_3(2m−5, m)) = {0, 18, 24, 27, 30, 32} ∪ [33, 3^m]  for every m ≥ 6.

Author: Nathan Orlando Gowda (Universitas Padjadjaran). Zenodo (all versions): [doi:10.5281/zenodo.24885703](https://doi.org/10.5281/zenodo.24885703); v1.0: doi:10.5281/zenodo.24885704. Note: [paper/sxs_c5.pdf](paper/sxs_c5.pdf) (draft, 6 Dec 2026).

| Statement | Status |
|---|---|
| Weights 19–23 never occur (any m) | PROVEN (counting/second-moment argument; arithmetic core in Lean 4, `lean/`) |
| Weights 25, 26, 28, 29, 31 never occur (any m) | PROVEN, computer-assisted: a projection lemma bounds the dimension of a smallest counterexample by 6, then an exact exhaustive search in two independent implementations (Python and C, identical query counts) |
| Every weight in [33, 3^m] occurs for m ≥ 6 | PROVEN: explicit certified words at m = 6 (`data/cert/`), checked by two degree implementations, plus SXS's three-sum lemma |
| Input 10, 11, 13, 14 ∉ wt(RM_3(2m−4, m)) (SXS, by SMT) | re-checked by two programs of our own |
| c = 6: weights 55, 56, 58, 65 not found at m = 6, 7 | CONJECTURED only (would contradict SXS Conjecture 1 for c = 6); not claimed |

Files: `C5_NOTE.md` (working note with all steps), `code/` (searches, certificate checkers, slice-cost solvers),
`code/exact/` (classification of RM_3(3,4) low weights, exhaustive D = 5, 6 searches), `data/` (logs, certificates),
`lean/` (Lean 4 + Mathlib; `#print axioms`: propext, Classical.choice, Quot.sound; mutation controls fail as intended).

Licence: code MIT; text, data and note CC BY 4.0. Computations and drafting were assisted by an AI system; all results were
checked as described above.
