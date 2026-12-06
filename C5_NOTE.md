# Shi–Xing–Solé Conjecture 1, case c = 5 (RM_3(2m−5, m)) — working note, 6 Dec 2026

Source: Shi, Xing, Solé, arXiv 2609.13653, §7 Conjecture 1. For c = 5: d_5 = 18 and the interval starts at
2d_5 − 3 = 33. The conjecture says that wt(RM_3(2m−5,m)) = {0} ∪ A_5 ∪ [33, 3^m] for m ≥ m_0, with A_5 ⊆ [18, 32].
The paper leaves A_5 undetermined.

Notation: C_c(m) = RM_3(2m−c, m), W_c(m) = its weight set, W_c = ∪_m W_c(m) (increasing in m by lifting).

## Data (COMPUTED; every recorded word's degree checked by exact ternary interpolation)
- Reproduced SXS: W_3(3) = {0,6,8,9,…,27}; W_4(3) = multiples of 3 in [9,27]; W_4(4) = {0,9,12,15,16,…,81}.
- c = 5: W_5(4) = {0,18,24,27,30,33,36,…} (multiples of 3, Ax).
  W_5(5) ∩ [1,40] and W_5(6) ∩ [1,40] = {18,24,27,30,32,33,34,…,40}.
  Missing below 33 at m = 5, 6: 19,20,21,22,23,25,26,28,29,31 (random product search + annealing; not a proof
  of absence).
- **Conjectured A_5 = {18, 24, 27, 30, 32}.** Note that 32 = 2·16 lies below 2d_5 − 3. It comes from x_1·g with g a
  weight-16 word of C_4(m−1), so it exists for every m ≥ 5.

## Theorem 1 (PROVEN, given SXS's theorems for c = 3, 4): weights 19, 20, 21, 22, 23 never occur
For every m ≥ 1, no codeword of RM_3(2m−5, m) has weight 19, 20, 21, 22 or 23.

Inputs (proved in SXS / classical): W_3 ⊆ {0, 6, 8, 9, 10, …} and W_4 ⊆ {0, 9, 12, 15, 16, …} (for all m, by lifting).

**Lemma A (reduction).** If f ∈ C_5(D) vanishes off the hyperplane x_1 = 0, then f = (1 − x_1²)·g with g ∈ C_5(D−1)
and |g| = |f|.
Proof: write f = g_0 + x_1 g_1 + x_1² g_2. Then f|_{1} = f|_{2} = 0 gives g_1 = 0 and g_2 = −g_0, and
deg g_0 ≤ 2D − 5 − 2.

So a weight-w word exists in some C_5(m) iff a *full-span* one exists in some C_5(D) (support affinely spans
AG(D,3)), with 3 ≤ D ≤ w − 1.

**Lemma B (slices).** Fix a direction x_1 and let a, b, c be the restrictions of f to x_1 = 0, 1, 2.
- Each of a, b, c lies in C_3(D−1), since deg ≤ 2D − 5 = 2(D−1) − 3.
- b − a and c − a lie in C_4(D−1): they equal g_1 + g_2 and 2g_1 + g_2.
- a + b + c = 2g_2 lies in C_5(D−1).

If a = 0, then b and c lie in C_4(D−1). For a full-span f, at most one slice of a class is 0.

So for each of the P = (3^D − 1)/2 parallel classes of hyperplanes, the slice sizes (k_1, k_2, k_3) sum to w and are
*admissible*: either all three are in W_3 \ {0}, or exactly one is 0 and the other two are in W_4 \ {0}.

**Counting.** Each point lies on P hyperplanes, and each pair of points lies on (3^{D−1} − 1)/2 = (P − 1)/3 hyperplanes.
Summing over all 3P hyperplanes gives
  3·Σ_classes (k_1² + k_2² + k_3²) = w(w−1)(P−1) + 3wP.

**Admissible splits.**
- w = 19: none. Two parts ≥ 6 summing to 13 must include a 7, and 9 + 10 and 12 + 7 are not in W_4.
- w = 20: only (6,6,8), with Σk² = 136.
- w = 21: (6,6,9) and (0,9,12), with Σk² = 153 and 225.
- w = 22: (6,6,10) and (6,8,8), with 172 and 164.
- w = 23: (6,6,11) and (6,8,9), with 193 and 181.

**Contradictions.**
- w = 19: no class can exist.
- w = 20: 3·136P = 380(P−1) + 60P gives 32P = 380, which is impossible.
- w = 21: both values are ≡ 1 (mod 8), so 3Σ ≡ 3P, while the right side is 161·3P − 420 ≡ 3P + 4 (mod 8).
- w = 22: both values are ≡ 4 (mod 8), so Σ ≡ 4P ∈ {0, 4}, while the right side/3 = 176P − 154 ≡ 6 (mod 8).
- w = 23: both values are ≡ 1 (mod 4), so 3Σ ≡ 3P, while the right side is 575P − 506 ≡ 3P + 2 (mod 4).

Hence no full-span word exists, so by Lemma A no word of these weights exists at all. ∎

Checks:
- `count2.py` uses gcd and coin dynamic programming for all D ≤ w − 1.
- `count2_check.c` is an independent C program: direct enumeration for D ≤ 14.
- `lean/SxsC5.lean` formalizes the arithmetic part: admissible splits by `decide`, then the modular contradiction.
- The same method with W_1 ⊆ {0} ∪ [2, ∞) and W_2 ⊆ {0} ∪ [3, ∞) re-proves that weight 7 is absent from C_3, and with
  W_2, W_3 that weights 10 and 11 are absent from C_4. It does not reach 13 and 14 in C_4, which SXS settled with Z3.

## What is still open for c = 5
- **Absence of 25, 26, 28, 29, 31.** The two- and three-moment relaxations are feasible for these weights, because the
  split sets get rich, for example 25 = 9 + 16 and 6 + 6 + 13. The data say they never occur, but I have no proof.
  Next ideas:
  1. Use the finer slice constraint b − a ∈ C_4 (|b − a| ∈ {0, 9, 12, 15, …}) inside the counting.
  2. Use DGM's classification of minimum-weight words for slices of size 6 and 9.
  3. Count over codimension-2 flats, where the restrictions lie in C_1, so no flat meets the support in exactly 1 point.
## Theorem 2 (PROVEN, computer-certified base): W_5(m) ⊇ [33, 3^m] for every m ≥ 6
- **Base, m = 6.** Every x ∈ [33, 729] has an explicit word of RM_3(7, 6). The list is in `cert/cover_m6.txt`:
  - 680 or more words come from direct search (`cert/m6_all.txt`).
  - The rest are triples (a, b, c) of verified m = 5 words, glued as f = Σ_a δ_a(x_6) h_a (SXS Prop. 1).

  Every word was checked by two degree implementations: the C butterfly in `wdump.c` and the numpy Lagrange
  contraction in `verify_cert.py`. The 17 glued words were also checked directly.
- **Induction.** If W(m) ⊇ {0} ∪ [33, 3^m] with t = 3^m ≥ 66, then every x ≤ 3t is a + b + c with a, b, c taken from
  {0} ∪ [33, t]. Use (x, 0, 0); (t, x − t, 0) or (x − 33, 33, 0); (t, t, x − 2t) or (t, x − t − 33, 33).
  Prop. 1 then puts x in W(m+1).

## Corollary (PROVEN): SXS Conjecture 1 holds for c = 5, in the form in which it is stated
Lifting gives W_5(m) ⊆ W_5(m+1). So W_5(m) ∩ [18, 32] is a nondecreasing sequence of subsets of a finite set, and it is
eventually constant; call the limit A_5. With Theorem 2, wt(RM_3(2m−5, m)) = {0} ∪ A_5 ∪ [33, 3^m] for all m ≥ m_0.
Here {18, 24, 27, 30, 32} ⊆ A_5 ⊆ {18, 24, 27, 30, 32, 25, 26, 28, 29, 31} by Theorem 1. The value of m_0 is not
effective until 25–31 are decided.

**Remark (all c).** The same monotonicity argument shows that, for every c, Conjecture 1 is *equivalent* to:
[2d_c − 3, 3^m] ⊆ W_c(m) for all large m. The low part A_c always stabilises. By the three-sum lemma, the interval
statement follows from one base level m at which the whole of [2d_c − 3, 3^m] is present.


## Proposition 3 (PROVEN): a smallest weight-25 word must meet every hyperplane
Let f be a full-span weight-25 word of RM_3(2D−5, D) with D minimal, and suppose a hyperplane x_1 = 0 misses its
support.

**Setup.**
- The slices u (on x_1 = 1) and v (on x_1 = 2) lie in C_4(D−1), both are nonzero, and y = u + v lies in C_5(D−1).
- Sizes in W_4 force {|u|, |v|} = {9, 16}; after x_1 ↦ −x_1 we may take |u| = 9.
- By DGM (SXS Prop. 6), u = c·1_E with E a 2-flat.
- y ≠ 0. With t = |E ∩ supp y| and z = #{p ∈ E : y(p) = c}, we get 16 = |y − u| = |y| − t + 9 − z, so
  |y| = 7 + t + z ≤ 25.
- Theorem 1 then leaves |y| ∈ {18, 24, 25}.

**Each case fails.**
- **|y| = 25.** This is a weight-25 word in dimension ≤ D − 1, contradicting minimality.
- **|y| = 18 (needs t + z = 11).** By DGM, y is constant (κ and 2κ) on two parallel planes P_1, P_2 of a 3-flat G and
  zero elsewhere.
  - If E ⊄ G, then t ≤ 3.
  - If E is parallel to the P_j, then (t, z) ∈ {(0, 0), (9, 0), (9, 9)}.
  - If E is transversal, then t = 6 and z = 3.

  So t + z ≠ 11.
- **|y| = 24 (needs t = 9).** 24 is the second weight of C_5, because 19–23 are excluded. By Leducq (SXS Prop. 7),
  supp y = {±1}³ × F_3 inside a 4-flat, and that contains no 2-flat. So t ≤ 6.

Hence a minimal weight-25 counterexample meets every hyperplane, so 2D + 1 ≤ 25 and D ≤ 12. Every parallel class then
splits it as (6, 6, 13), (6, 8, 11), (6, 9, 10) or (8, 8, 9). Two-moment counting is feasible in this blocking case,
so it remains open.

The same argument for 26 (split (9, 17)) also needs to know whether 25 occurs. For 28, 29, 31 there are more splits,
(12, ·) and (15, 16), which need the classification of weight-12 and weight-15 words of C_4.

## Further tests (6 Dec, later)
- A pencil LP (codimension-2 cosets as 3×3 grids, with hyperplane and codimension-2 second moments): its real
  relaxation is feasible for 25–31 when D ≥ 4. It does not decide them.
- Blocking-case two-moment test: feasible for every D ≤ (w−1)/2 at w = 25–31.

## Session 3 (user go-ahead, 6 Dec)
- Blocking-case pencil LP (3×3 grids with no empty hyperplane slice): real relaxation still feasible for 24–32.
- **Lemma (PROVEN).** In a blocking weight-25 word, every codimension-2 flat F meets S in at least 2 points.
  The 4 hyperplanes through F give Σ_j |S ∩ H_j| = 25 + 3|S ∩ F|. If S ∩ F = ∅, four sizes from {6,8,9,10,11,13}
  would sum to 25, which is impossible. And |S ∩ F| ≠ 1 because C_1 has d = 2.
- **Lemma (PROVEN).** A blocking weight-25 word has a hyperplane slice of size 6. If every class were (8,8,9), the
  moment identity would give 48P = 600, which is impossible.
- **Sub-case closed (PROVEN).** Let the 6-slice be a = κ(1_{ℓ1} − 1_{ℓ2}) (DGM), and let the other slices be b = a + p
  and e = a + q, with p, q ∈ C_4 and y = p + q ∈ C_5. If y = 0, then |b| + |e| = 2|p| + 12 − 3|O| with O = supp a ∩ supp p.
  Setting this equal to 19 gives 2|p| − 3|O| = 7, which has no solution with |p| ∈ W_4. The case y ≠ 0 needs shapes of
  C_4 words of weight ≤ 19, which are not classified.
- **Tested and refuted: "weight not divisible by 3 ⇒ weight ≥ 2^c".** It fits c = 1, …, 4 exactly (2, 4, 8, 16) and the
  c = 5 data (32), but c = 6, m = 6 has words of weights 52 and 53 (wsearch; degrees verified). So this rule gives
  neither a disproof of SXS at c = 6 nor a proof for c = 5.
- The weight-52/53 words at c = 6 have only two slice patterns over all 364 directions: (9,9,34)/(16,18,18) and
  (9,9,35)/(17,18,18). The weight-25 analogue for c = 5 would be the split (6,6,13).

**Status: A_5 is still open at 25, 26, 28, 29, 31.**

Realistic next steps:
1. An exact m = 5 computation (SAT/SMT: z3 is not installed; installing needs the user's OK). This would only settle m = 5.
2. Classify C_4 words of weight ≤ 19 up to affine equivalence, then glue them in the blocking case.
3. A new idea that bounds the dimension in the blocking case below 12.

## Session 4: the projection lemma (PROVEN) makes the problem finite
**Lemma P (projection).** Let f ∈ C_5(D) and v ≠ 0. In coordinates with v = e_D, write
f = g_0 + x_D g_1 + x_D² g_2. Then F(y) := Σ_{t∈F_3} f(y + t v) = 2 g_2(y), which lies in C_5(D−1), since
deg g_2 ≤ 2D − 7 = 2(D−1) − 5. If every line parallel to v meets S = supp f in at most one point, then |F| = |f|.

**Corollary.** Take a full-span word of weight w with D minimal. If some direction were not of the form x − x′ with
x, x′ ∈ S, then w ∈ W_5(D−1), contradicting minimality. Hence (3^D − 1)/2 ≤ #directions spanned by S ≤ C(w, 2).
- w = 25, 26: C(w,2) ≤ 325 < 364, so D ≤ 5.
- w = 28, 29, 31: C(w,2) ≤ 465 < 1093, so D ≤ 6.

Also D ≥ 5. For D ≤ 4, Ax's theorem makes every weight of RM_3(3,4) (and of the smaller codes) divisible by 3,
and 25, 26, 28, 29, 31 are not.

**Mod-3 projection condition at D = 5.** Projecting along any direction lands in C_5(4), so the projected weight
w − loss_v must be a multiple of 3. Here loss_v = Σ over fibres of (k − [fibre sum ≠ 0]), where k is the fibre's
intersection size with S.

Consequence: whether 25 or 26 occurs is decided exactly by RM_3(5,5) (length 243). Whether 28, 29, 31 occur is decided
by RM_3(5,5) and RM_3(7,6). Both are finite, exact computations.

## Session 5: A_5 decided — 25, 26, 28, 29, 31 never occur (PROVEN, computer-assisted, two implementations)

Notation. S = supp f, |S| = w. For a direction v (one of P_D = (3^D−1)/2), F_v = projection (Lemma P), and
loss_v = w − |F_v| = Σ_{v-lines L} (|L∩S| − [σ_L ≠ 0]), σ_L = Σ_{x∈L} f(x). n_v = #pairs of S on a common v-line;
Σ_v n_v = C(w,2). A line holds ≤ 3 points, so loss_v/2 ≤ n_v ≤ (3/2)·loss_v when n_v > 0 (k=2: loss 1 or 2; k=3: loss 2 or 3).
D(w) = least m with w ∈ W_5(m). For f of weight w in C_5(D(w)): every n_v ≥ 1 (Lemma P), so P_D ≤ C(w,2).

**Lemma Z (no zero projection).** If w ∈ {25,26,28,29,31}, then F_v ≠ 0 for every f ∈ C_5(D) of weight w and every v.
Proof: F_v = 0 means g_2 = 0, so f = g_0 + t g_1 with g_1 ∈ C_4(D−1). A fibre costs 2 if g_1(y) ≠ 0 and 0 or 3
otherwise, so w = 2|g_1| + 3j_0. Since 2|g_1| ≤ 31, |g_1| ∈ W_4 ∩ [0,15] = {0, 9, 12, 15} (SXS Prop. 12), so 3 | w. □

**Lemma M (mod 3).** loss_v ≡ X_v := Σ_{pairs on a common v-line} f(x)f(x′) (mod 3). Since [σ≠0] ≡ σ², we get
|F_v| ≡ Σ_L σ_L² = w + 2X_v. Summing over v and lifting values to ±1: Σ_v X_v = Σ_{all pairs} f f′ = (s² − w)/2, where
s = Σ_{x∈S} f(x) ∈ Z. □

**Classification of RM_3(3,4) = C_5(4) in low weight (COMPUTED, replaces citing DGM/Leducq).**
- `exact/classify34.c`: an exhaustive slice enumeration of all words of weight ≤ 24 finds weights {0, 18, 24} only.
  - 9360 words of weight 18 form the orbit of N18 = (y_0²−1)y_1.
  - 505440 words of weight 24 form the orbit of N24 = y_0y_1y_2.
  - Each orbit was found by BFS under AGL(4,3)×F_3^*.
- `exact/classify_w.c`: canonical counting under the S_3 acting on t-slices, grouped by AGL-invariants. Stabilisers
  come from frame mapping. It reproduces 9360 and 505440.
  - Weight 27 has 1366800 words in exactly 3 orbits: R0 (hyperplane indicators, 240), R1 (18720) and R2 (1347840),
    with representatives in `exact/g2_w27_reps.txt`.
  - Ax's theorem gives 3 | every weight of RM_3(3,4).

**D = 5 (w ∈ {25,26,28,29,31}; D ≥ 5 by Ax).** Every projection lies in C_5(4), with weight in
{18,24,27,30} ∩ [0, w−1] (Lemma Z).
- w = 25, 26: the weight is 18 or 24.
- w = 28, 29: if every weight were 27, then Σ n_v ≤ (3/2)·121·(w−27) < C(w,2), a contradiction. So the weight is 18 or 24.
- w = 31: if every weight were 30, then Σ n_v ≤ (3/2)·121 < 465. So the weight is 18, 24 or 27.

So, in suitable coordinates, f = g_0 + x_5 g_1 + x_5² g_2 with g_2 = −F_v one of N18, N24, R0, R1, R2 (up to scalar).
The exact slice-cost search runs over every g_1 ∈ RM(4,4), every g_0 ∈ RM(5,4) and every x-vector. It is exhaustive.

| w | N18 | N24 | R0 | R1 | R2 |
|---|---|---|---|---|---|
| 24 (control) | hits | hits | – | – | – |
| 25 | 0 | 0 | – | – | – |
| 26 | 0 | 0 | – | – | – |
| 27 (control) | – | – | hits | hits | hits |
| 28 | 0 | 0 | 0 | 0 | 0 |
| 29 | 0 | 0 | 0 | 0 | 0 |
| 30 (control) | – | hits | hits | 0 | hits |
| 31 | 0 (1.59·10⁹ queries, C) | 0 | 0 | 0 | 0 |

The implementations are:
- `slicecost.py`: Python, with meet-in-the-middle syndrome tables.
- `slicecost2.c`: C, with brute-force patterns and an elimination solver for x. It agrees on 21–26.
- `dump_g1.py` + `g0search.c`: C g0 search with direct syndrome tables. It agrees on 24, 25, 28, 29, with identical
  query counts (e.g. 35561187 for w = 28, N18).

Every control hit was rebuilt and its weight and degree were checked directly.

**D = 6 (only w = 28, 29, 31 are possible: P_6 = 364 ≤ C(w,2)).** Assume w ∉ W_5(5) (D minimal). By the above and
Theorem 1, W_5(5) ∩ [0,30] ⊆ {0,18,24,27,30}. By Lemma Z the loss lies in w − {18,24,27,30}. If n_v = 1, the loss is
1 for an equal pair (f(x) = f(x′)) or 2 for an opposite pair. Let a = #{v : n_v = 1}. Then a ≥ 728 − C(w,2).
- **w = 29** (losses 11, 5, 2): every single-pair direction has an opposite pair, so a ≥ 322 distinct opposite pairs.
  But #opposite pairs = |S₊||S₋| ≤ 210. Contradiction.
- **w = 28** (losses 10, 4, 1): every single-pair direction has an equal pair, so ≥ 350 equal pairs. That forces the
  minority sign class to have size p ≤ 1 (p = 2 gives 325 + 1). By Lemma M all losses are ≡ 1, so
  364 ≡ (s² − 28)/2 (mod 3), so s ≡ 0, so 28 − 2p ≡ 0, so p ≡ 2 (mod 3). Contradiction.
- **w = 31** (losses 13, 7, 4, 1): a ≥ 263, so some v has |F_v| = 30. Let g = F_v ∈ RM_3(5,5) (weight 30).
  - For U = ⟨u,v⟩, the projection F_U of g has weight 31 − loss_U with loss_U ∈ {1,4,7,13,31}. Loss 1 would need
    exactly one pair with difference in U. But U holds 4 directions, each with a pair. So every projection of g has
    weight in {0,18,24,27}.
  - If all were in {0,18}, each loss_g ≥ 12 would give n ≥ 6, so Σ n ≥ 726 > C(30,2) = 435. Hence g has a projection
    of weight 24 or 27, so g is (up to AGL(5,3), scalar) one of the 72900 weight-30 words enumerated by
    `g0search` (N24: 13122, R0: 56862, R1: 0, R2: 2916).
  - Along v: |F_v| = 30, so E = 1. Every fibre outside supp g costs 0, so g_1 = g_0 = 0 there. Every fibre over supp g
    costs 1, except one of cost 2. This is a linear problem: g_1 ∈ RM(6,5) with support in supp g, and
    g_0 = g_2(g_1² − 1) + g_2·δ_{y*} ∈ RM(7,5). `d6check.py` solves it for every one of the 72900 words.
    - Control (n = 4, E = 0): 2187, 243, 243 completions for R0, R1, R2, which matches the slice search.
    - Result: **0 completions for all 72900 words**. The E = 0 sanity run finds completions for every word.
    - A second, independent closing: none of the 72900 words has all its projections ≤ 27. The class of possible g
      is therefore already empty before the completion step.

**Cross-checks.**
- w = 25, 26, 28, 29 were run by both the Python and the C implementations, with identical query counts:
  - w = 26 / N18: 1404135;
  - w = 29 / N18: 119174571.
- w = 31 with R0–R2 was run in both; w = 31 with N18 and N24 only in C (Python would take hours).

**THEOREM (A_5 determined).** For every m, RM_3(2m−5, m) has no word of weight 25, 26, 28, 29 or 31. Hence
A_5 = {18, 24, 27, 30, 32}, and with Theorem 2:

  wt(RM_3(2m−5, m)) = {0, 18, 24, 27, 30, 32} ∪ [33, 3^m] for every m ≥ 6.

(32 first occurs at m = 5, so this also holds at m = 5 apart from the interval part.)

Status: PROVEN, computer-assisted. Inputs:
- Theorem 1;
- SXS Prop. 12, used only for W_4 ∩ [0,15] = {0, 9, 12, 15}: this needs 13, 14 ∉ W_4, which SXS settled by SMT;
- Ax's theorem;
- the computations above.

DGM and Leducq are no longer needed, because the computer classification replaces them.

**Dependencies closed (session 6, 6 Dec 2026).**
- **13, 14 ∉ W_4 rechecked independently (also 10, 11).** The projection lemma holds for C_4 as well, and
  C(14,2) = 91 < 121, so a smallest such word has D ≤ 4. Two programs computed all weights ≤ 16 of RM_3(4,4):
  - `exact/c4low.c`: 16 orbits of RM(2,3) by BFS, all 3^17 g_1, exact syndrome DP for g_0.
    Result: {0, 9, 12, 15, 16}.
  - `exact/c4low_b.py`: every g_2 with no symmetry, linear-algebra g_1, batched DP.
    Result: none of 10, 11, 13, 14.

  So W_4 ∩ [0,15] = {0, 9, 12, 15} for all m. Lemma Z no longer depends on SXS's SMT run.
- **Lean (`lean/SxsA5.lean`, 7 min, standard axioms only).** It checks:
  - the pigeonhole lemma (≥ 2P − Σn single-pair directions), proved for general n : Fin P → ℕ;
  - the dimension caps;
  - the Lemma Z arithmetic;
  - the per-line bounds;
  - D = 5 for 28/29/31;
  - D = 6: the loss sets, the opposite-pair count for 29, the equal-pair + mod-3 step for 28, and the 31 steps.

  `SxsA5Mut.lean`: 4 false variants all fail.
- **Prior-work gate (6 Dec 2026).**
  - arXiv 2609.13653 has only v1 (12 Sep 2026). Its results stop at c = 4, and its conclusion lists c ≥ 5 as open.
  - Semantic Scholar shows 0 citers.
  - arXiv feeds after 2026-09-01 ("Reed-Muller" + weight, "generalized Reed-Muller") contain no GRM or ternary
    weight-spectrum paper; only binary RM(m−7, m) papers (2610.36687, 2610.29807).
  - Not covered: the Semantic Scholar keyword search was rate-limited (HTTP 429).

The only remaining inputs are SXS's c = 3, 4 spectra (Props. 8, 12) and Ax's theorem. For SXS Prop. 12, the part this
proof needs is now rechecked.

## Session 7: c = 6 — the SXS interval part appears to FAIL (COMPUTED evidence; partial PROVEN reductions)
SXS Conjecture 1 (verbatim, arXiv 2609.13653v1 §7): for m ≥ m_0(c) ≥ c,
wt = {0} ∪ A_c ∪ [2d_c − 3, 3^m] with A_c ⊆ [d_c, 2d_c − 3). For c = 6: d = 27, so the claimed interval starts at 51.
The paper gives no data for c ≥ 5.

**Data (COMPUTED; every recorded word degree-checked).** The pool search `sxs/c6/pool.c` (≤ 4000 low-weight product
words, all pairwise sums, 2·10⁷ random triples) was run at m = 6 (3 seeds) and m = 7 (4 seeds). In [51, 100] every
weight appears except **55, 56, 58, 65**, identically in all runs. Below 51 the weights are
27, 36, 45, 48 (so A_6 ⊇ {27, 36, 45, 48}). The three-sum lemma cannot create 55, 56, 58 or 65 from these.
Annealing is too weak to count as evidence: it missed 59, which exists.

**Reductions (PROVEN).** Let w ∈ {55, 56, 58, 65}.
- The projection lemma holds for c = 6: F_v ∈ C_6(D−1). C(65,2) = 2080 < P_8 = 3280, so a smallest word has D ≤ 7.
  Ax: 3 | every weight of C_6(5) = RM_3(4,5), so D ≥ 6. **Hence each of these weights occurs for some m iff it occurs
  at m = 7.** The m = 7 searches never find them.
- No zero projection: w = 2|g1| + 3j with g1 ∈ C_5 would need |g1| ∈ W_5 = {0,18,24,27,30,32,33,…} with
  2|g1| ≡ w (mod 3) and |g1| ≤ w/2. No such value exists for any of the four weights (uses A_5, now proven).
- At D = 6 the projections have weight ≡ 0 (mod 3), so loss_v ≡ w (mod 3), and averaging gives a direction with
  loss ≤ 8 (≤ 11 for 65).
- The hyperplane second-moment test (`c6/moment6.py`; slices in W_4, complements in W_5) is feasible for every weight,
  present or missing, so counting alone does not decide them.

**If any of 55, 56, 58, 65 is absent at m = 7, SXS Conjecture 1 is false for c = 6.** The binary analogue
(Carlet–Solé) was just disproved at c = 7 (arXiv 2610.36687).

**What an exact proof needs (not done).**
- D = 6: classify RM_3(4,5) words of weight 48–63 up to AGL(5,3). Then run the slice-cost search with g1 ∈ RM(5,5)
  and g0 ∈ RM(6,5). There are 51 parity checks, so the c = 5 syndrome-table trick fails; use kernel enumeration or
  ISD-style methods.
- D = 7: W_6(6) is needed exactly up to 64 (this includes the A_6 range).
- Both are multi-day computations. Alternatives: a SAT/CP model with strong symmetry breaking, or a new structural
  lemma, e.g. from the rigidity at D = 6 that every 3-dimensional projection lies in RM(0,3), i.e. is constant.
- The general-c interval theorem should NOT be pursued: c = 6 is evidence against it.

## Session 8 (6 Dec 2026): c = 6 reduced to four codewords of RM_3(8,7) (PROVEN); exact absence NOT reached
- Prior-work gate: arXiv 2609.13653 still v1 only; arXiv GRM/ternary-RM feeds to Dec 2026 show no c ≥ 5 result.
  Semantic Scholar citers: not checked (HTTP 429).
- **Theorem (PROVEN, computer-certified).** (1) {27,36,45,48} ⊆ W_6(6); [51,3^m] \ F ⊆ W_6(m) for all m ≥ 7,
  F = {55,56,58,65}. (2) w ∈ F occurs for some m iff at m = 7 (C(65,2) = 2080 < 3280 = P_8), never for m ≤ 5 (Ax).
  (3) SXS Conj 1 for c = 6 ⇔ F ⊆ wt RM_3(8,7); then m_0(6) ≤ 7 and A_6 = W_6(7) ∩ [27,50].
  General: Prop. "every weight is decided at D* = max{D : P_D ≤ C(w,2)}" for every c.
  - Certificate `cert/c6_m6.txt` (611 words): verify_cert.py (numpy Lagrange) and c6x/certchk.c (C butterfly), both
    bad = 0; closure to m = 7 and m = 8 leaves exactly F (C and Python). Induction step (t ≥ 2187) and the
    F-free/full steps, caps, Ax, no-zero-projection, gluing arithmetic: `lean/SxsC6.lean` (exit 0, standard axioms).
- Why the exact answer was not reached: the analogue of the c = 5 D = 5/6 search needs the words of weight ≤ 63 of
  RM_3(4,5) and ≤ 64 of RM_3(6,6) up to AGL; at D = 7 a smallest witness is near-Sidon (≥ 701/646/533/106 single-pair
  directions for 55/56/58/65), so pigeonhole alone does not close it (projections of weight w−1, w−2 all exist).
  Tried by hand (no contradiction): mod-3 line/plane sums of X_v on PG(6,3); 3-dim projections into RM_3(2,4);
  "clean plane" sign counting (contradiction exists IF a plane of PG(6,3) has all 13 directions single-pair, but the
  multi-pair set (≤ 392 points for 55) can block all planes, Bose–Burton bound 121).
- Paper v2 draft: releases_dec6/sxs-c56/paper/sxs_c56.pdf (+ audit.py). v1.0 release untouched.
- Session 8, later: 3 review rounds with parallel referee subagents (proofs, recomputation, literature/editor) applied;
  paper retitled ("... RM_3(2m−5,m), and a finite reduction for RM_3(2m−6,m)"), Computations section + Declarations added.
  New double-checks: Python slicecost.py w=31 N18 (5h09) = C exactly (134217 g1, 1592973459 queries, 0 hits); Python
  w=30 hit/query counts = C for N24, R0, R1, R2; projcheck.c (C) confirms none of the 72900 candidates has all
  projections ≤ 27; classify_w reproduces 9360/505440. Weight-27 classification of RM_3(3,4) still single-program
  (used only for w=31) — stated in the paper. audit.py: 110 checks, bites on a planted error.
