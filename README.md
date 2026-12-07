# Weight spectra of the ternary Reed–Muller codes RM_3(2m−5, m), and the failure of a conjecture for RM_3(2m−6, m) (v2.3)

**Proves Conjecture 1 of M. Shi, Z. Xing and P. Solé, *Weight spectra of some families of GRM codes*, arXiv:2609.13653,
for c = 5, and determines the exceptional set exactly:**

  wt(RM_3(2m−5, m)) = {0, 18, 24, 27, 30, 32} ∪ [33, 3^m]  for every m ≥ 6.

Author: Nathan Orlando Gowda (Universitas Padjadjaran). Zenodo (all versions): [doi:10.5281/zenodo.24885703](https://doi.org/10.5281/zenodo.24885703); v1.0: doi:10.5281/zenodo.24885704. Paper: [paper/sxs_c56.pdf](paper/sxs_c56.pdf) (v2.1, 7 Dec 2026: data-availability links filled in; v2.0: doi:10.5281/zenodo.24898881). **v2.3 (7 Dec 2026): the counting and arithmetic steps of the weight-55 theorem are now checked in Lean 4 (`c6w55/lean/SxsW55.lean`: pigeonhole counts, the loss table forcing |G| in {48,51,54}, divisibility by 3 via Chevalley–Warning, the slice bound, the 21 admissible triples; two false variants fail); the geometric lemmas and the exhaustive searches are not formalised. v2.2 (7 Dec 2026): 55 is not a weight of any RM_3(2m−6, m), so Conjecture 1 of Shi–Xing–Solé fails for c = 6** (the weight-55 theorem of Section 6; 56, 58, 65 remain open). Proofs of the reductions and the exact computation (two independent programs, C and Python) are in [`c6w55/`](c6w55) (`PROOFS.md`, `RESULT.md`, sources, logs; the control file `../c6exact/sA_bases.txt` used by `l3.c` is large and not included). The paper in `paper/` is now the journal-format text (same mathematics). Number audit: `python -I paper/audit.py` (132 checks). Three strict review rounds applied (paper_r0–r3.tex backups).

| Statement | Status |
|---|---|
| Weights 19–23 never occur (any m) | PROVEN (counting/second-moment argument; arithmetic core in Lean 4, `lean/`) |
| Weights 25, 26, 28, 29, 31 never occur (any m) | PROVEN, computer-assisted: a projection lemma bounds the dimension of a smallest counterexample by 6, then an exact exhaustive search in two independent implementations (Python and C, identical query counts) |
| Every weight in [33, 3^m] occurs for m ≥ 6 | PROVEN: explicit certified words at m = 6 (`data/cert/`), checked by two degree implementations, plus SXS's three-sum lemma |
| Input 10, 11, 13, 14 ∉ wt(RM_3(2m−4, m)) (SXS, by SMT) | re-checked by two programs of our own |
| c = 6: every weight in [51, 3^m] except 55, 56, 58, 65 occurs for m ≥ 7; {27,36,45,48} ⊆ W_6(6) | PROVEN, computer-certified (611 explicit words of RM_3(6,6) checked by two degree programs, three-sum closure in C and Python, induction in Lean) |
| c = 6: SXS Conjecture 1 holds iff 55, 56, 58, 65 are weights of RM_3(8,7) (hence it fails, by the next line) | PROVEN (projection lemma + Ax; counting steps in Lean, `lean/SxsC6.lean`) |
| c = 6: 55 is not a weight of any RM_3(2m−6, m), so SXS Conjecture 1 fails for c = 6 | PROVEN, computer-assisted (reductions by hand, exhaustive search by two independent programs in `c6w55/`; arithmetic in Lean 4, `c6w55/lean/SxsW55.lean`) |
| c = 6: 56, 58, 65 never occur | CONJECTURED (7 independent searches at m = 6, 7); open |

Files: `C5_NOTE.md` (working note with all steps), `code/` (searches, certificate checkers, slice-cost solvers),
`code/exact/` (classification of RM_3(3,4) low weights, exhaustive D = 5, 6 searches), `data/` (logs, certificates),
`lean/` (Lean 4 + Mathlib; `#print axioms`: propext, Classical.choice, Quot.sound; mutation controls fail as intended).

Licence: code MIT; text, data and note CC BY 4.0. Computations and drafting were assisted by an AI system; all results were
checked as described above.
