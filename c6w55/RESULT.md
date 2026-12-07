# c6w55: is 55 a weight of RM_3(8,7)?  (2026-12-07)

**Answer: NO.** No word of RM_3(8,7) has Hamming weight 55. There are two independent implementations: C, and Python/numpy. Every count they share agrees exactly, and neither finds any weight-55 completion. Hence the Shi–Xing–Solé Conjecture 1 **fails for c = 6**.
Status of this claim: **COMPUTED** (exhaustive, double-checked). It rests on the reductions R1–R3 below, which are PROVEN.

## Reductions (full proofs in PROOFS.md)
- **R0 (PROVEN):** A weight-55 word of RM_3(8,7) either has full-dimensional support or gives a weight-55 word of RM_3(6,6). Supports of dimension ≤ 5 are impossible, by divisibility by 3.
- **R1 (PROVEN, given 55 ∉ W(RM_3(6,6))):** Every direction carries at least one pair, and some direction carries exactly one pair (a 2-point line). Projecting along it gives g2 ∈ RM_3(6,6) of weight 54 (equal values) or 53 (opposite values).
- **R2 (PROVEN):** g2 has a direction u with ≤ 3 pairs. Its projection G lies in RM_3(4,5) and |G| ∈ {48, 51, 54}.
- **R3 (PROVEN):** G has a balanced slicing r0, r1, r2 ∈ RM_3(4,4) with Σ C(|r_i|,2) ≤ ⌊40·C(n,2)/121⌋. The slices share one RM(3,4)-coset, and r0+r1+r2 ∈ RM(2,4).
- **Hypothesis of R1 settled (COMPUTED, two programs):** RM_3(6,6) has no word of weight 55. R2 with pair budget 4 again gives |G| ∈ {48, 51, 54}. Then l3w.c (C) and sc_l3w.py (numpy) each find 0 words and agree per G. See PROOFS.md, last section.

## Computation (COMPUTED)
| level | what | C result | second check (Python) |
|---|---|---|---|
| L1 | AGL(4,3)×F3* orbit reps of RM_3(4,4) words of weight ≤ 22 | 311 reps (0:1 9:1 12:1 15:3 16:2 17:2 18:16 19:8 20:23 21:74 22:180). Orbit sums equal the exact A_w (ternary FFT; Σ = 3^50). 229 s | A_w recomputed by MacWilliams from the RM(3,4) distribution; own stabilisers. Orbit sums equal A_w for all w ≤ 22: **True** |
| L2 | G ∈ RM_3(4,5), \|G\| ∈ {48, 51, 54}, from admissible slice triples | 21 triples, 24 r0 reps, Λ total 84,222, 555 G generated, **23 orbit reps** (48:3 51:3 54:17). 533 s. Control 3000/3000 | independent numpy GL(4,3) sweep: per-r0 classes/Λ/keys/generated **identical for all 24 r0**. 555 G. Generated invariant set equals the 23 reps' set: **True** |
| L3 | lifts g2 ∈ RM_3(6,6) of weight 53/54 with ≤ 3 pairs along e6 | g2 words 53:6, 54:274 (orbit reps 53:1, 54:21). 139 s. Controls sA 6000/6000, sB 6000/6000 | independent enumeration: per-G counts **identical for all 23 G** (53:6, 54:274) |
| L4 | lift7 completion of each g2 to weight 55 in RM_3(8,7) | 46,584 completion combos, **0 hits**. Positive control ctl4: 1020/1020 genuine lifts found | independent numpy completion: **0 completions** |

Gate (10^9 objects / 12 h): never approached. The largest level has 74,525 words.

## Reproduce (in this folder)
```
gcc -O3 -march=native -fopenmp -o l1.exe l1.c      (likewise l2, l3, ctl4)
OMP_NUM_THREADS=10 ./l1.exe l1_reps.txt                       > l1_log.txt
./l2.exe l1_reps.txt l2_reps.txt 3000 5                         > l2_log.txt
./ctl4.exe 2024 3000                                            > ctl4_log.txt
./l3.exe l2_reps.txt l3_hits.txt ../c6exact/sA_bases.txt 6000   > l3_log.txt
python sc_l1.py l1_reps.txt                                     > sc_l1_log.txt   (~10 min)
python sc_l3.py l2_reps.txt l3_log.txt                          > sc_l3_log.txt   (~1 min)
python sc_l2.py l1_reps.txt l2_reps.txt l2_log.txt l2_lambda.txt 8 > sc_l2_log.txt (~1.7 h, 8 procs)
./l3w.exe l2_reps.txt 55 4 > l3w_55_4.txt                     (55 not in W(RM_3(6,6)); 53/54 with P=3 validate it)
python sc_l3w.py l2_reps.txt l3w_55_4.txt 55 4 > sc_l3w_55_4.txt
```

## Notes
- Two bugs in the second-check scripts were fixed before the final run. Neither changed any C count.
  - sc_l1.py: one CRT prime was ≡ 2 mod 3, which has no cube root of unity. It was replaced by 2147483563, with an assert added.
  - sc_l3.py: configurations are now enumerated by syndrome hashing instead of 5M linear solves. Solvability is asserted.
- CONJECTURED: nothing in this result depends on a conjecture.
