# Proofs of the reductions used for "55 is not a weight of RM_3(8,7)" (2026-12-07)

**Notation.**
- RM_3(r,m) is the set of functions F_3^m → F_3 given by reduced polynomials (every exponent ≤ 2) of total degree ≤ r.
- |f| is the number of points where f is nonzero, i.e. the size of supp f.
- W(r,m) is the set of weights of RM_3(r,m).
- A *direction* is a nonzero v up to sign. F_3^m has (3^m−1)/2 directions: 1093 for m=7, 364 for m=6, 121 for m=5.
- For a set S and a direction v, pairs_v(S) is the number of unordered pairs {p,q} ⊂ S with q − p ∈ ⟨v⟩. A v-line meeting S in j points contributes C(j,2), so a 3-point line contributes 3.

## Lemma A (line sums)
**Statement.** Let f ∈ RM_3(r,m) and let v be a direction. Set F_v(x) = Σ_{t∈F_3} f(x+tv). Then F_v is constant on v-lines and, as a function on F_3^m/⟨v⟩ ≅ F_3^{m−1}, lies in RM_3(r−2, m−1).

**Proof.**
1. An affine change of coordinates preserves degree, so we may take v = e_m.
2. Write f = a(x') + x_m b(x') + x_m² c(x'), with deg c ≤ r−2.
3. Since Σ_t 1 = 0, Σ_t t = 0 and Σ_t t² = 2 in F_3, we get F_v = 2c = −c. ∎

## Lemma B (Ax)
**Statement.** The number of zeros of a polynomial of degree d in m variables over F_q is divisible by q^{⌈m/d⌉−1}.

**Consequences.**
- Every weight in W(4,5) is divisible by 3. Here ⌈5/4⌉−1 = 1, and |f| = 3^5 − #zeros.
- Every weight in W(2,4) is divisible by 3. Here ⌈4/2⌉−1 = 1.

## Lemma C (support in a subspace)
**Statement.** Suppose f ∈ RM_3(r,m) has support in an affine subspace U of dimension d. Identify U with F_3^d. Then f|_U ∈ RM_3(r − 2(m−d), d).

**Proof.**
1. Take coordinates with U = {x_{d+1} = … = x_m = 0}. Then f = f|_U(x') · Π_{i>d}(1 − x_i²) as functions.
2. The right side is a reduced polynomial.
3. Its top-degree part is ± (top part of f|_U) · Π_{i>d} x_i², of degree deg f|_U + 2(m−d).
4. By uniqueness of reduced polynomials, deg f = deg f|_U + 2(m−d) ≤ r. ∎

## R0 (dimension of the support) — PROVEN
**Statement.** Let f ∈ RM_3(8,7) with |f| = 55. Then either the affine span of supp f is all of F_3^7, or 55 ∈ W(6,6).

**Proof.** Let d be the dimension of the affine span of supp f. By Lemma C, f|_U lies in:
- RM_3(6,6) if d = 6;
- RM_3(4,5) if d = 5;
- RM_3(2,4) if d = 4;
- RM_3(0,3) if d = 3 (weights 0 or 27);
- the zero code if d ≤ 2.

For d ≤ 5 the weight 55 is impossible: it is not divisible by 3 (Lemma B) and it is not 0 or 27. ∎

## R1 (single-pair direction) — PROVEN, given 55 ∉ W(6,6)
**Statement.** Let f ∈ RM_3(8,7) with |f| = 55, and assume 55 ∉ W(6,6). Then:
- (a) for every direction v, pairs_v(supp f) ≥ 1;
- (b) some direction v has pairs_v = 1. That is, exactly one v-line meets supp f in 2 points and every other v-line in ≤ 1 point;
- (c) for such a v, g2 := −F_v ∈ RM_3(6,6) has weight 54 if the two values on the pair line are equal and 53 if they are opposite.

**Proof.**
- (a) Suppose pairs_v = 0. Then every v-line meets supp f in ≤ 1 point, so F_v(line) = f(p) ≠ 0 exactly on the 55 lines that meet the support. Hence |F_v| = 55. By Lemma A, F_v ∈ RM_3(6,6), contradicting the assumption.
- (b) Every pair {p,q} determines exactly one direction, so Σ_v pairs_v = C(55,2) = 1485 < 2·1093. Hence some v has pairs_v ≤ 1, and by (a) pairs_v = 1. A 3-point line would contribute 3 pairs, so the single pair is a 2-point line.
- (c) The 53 one-point lines give nonzero sums. The pair line gives a+a = −a ≠ 0 if the values are equal, and a−a = 0 if they are opposite. ∎

**Remarks.**
- Part (a) also covers the hyperplane case from the reviewer's note. If supp f lies in a hyperplane H, every direction v ⊄ H has pairs_v = 0, so (a) excludes it under the same assumption. R0 shows there is no other low-dimensional case.
- The assumption 55 ∉ W(6,6) is not taken from the literature. It is settled by computation; see the section below.

**Completion step (COMPUTED, validated).** Given g2, the remaining step is to decide whether some f of weight 55 exists with −F_v = g2 and the fibre pattern of (c). This is a finite linear-algebra search, implemented in comp.h (shear-reduced) and lift7.c. Its positive controls recovered 1020/1020 (ctl4) and 257/257 (selftest7) genuine lifts. This step is a computation, not a proof.

## R2 (few pairs in RM_3(6,6)) — PROVEN
**Statement.** Let g ∈ RM_3(6,6) with |g| = k, and let P be the least integer with C(k,2) < (P+1)·364. Then some direction u of F_3^6 has pairs_u(supp g) ≤ P. In coordinates with u = e6, write g = A + tB + t²G. Then:
- G = −F_u ∈ RM_3(4,5) (Lemma A);
- B ∈ RM_3(5,5) and A ∈ RM_3(6,5) (degree count);
- |G| = k − loss, where each 2-point line loses 1 (equal values) or 2 (opposite values), and each 3-point line loses 2 (values a,a,−a) or 3 (a,a,a);
- |G| ≡ 0 mod 3 (Lemma B).

**Proof.**
- Σ_u pairs_u = C(k,2) < (P+1)·364, so some u has pairs_u ≤ P.
- Line sums: a 2-point line sums to 2a = −a ≠ 0 (equal values) or to 0 (opposite values). A 3-point line sums to a+a+(−a) = a ≠ 0 or to 3a = 0. Only two nonzero values exist, so these are all the cases.
- A, B and G are read off from the reduced polynomial in t. ∎

**Instances.**
- k ∈ {53, 54}: C(54,2) = 1431 < 4·364 = 1456, so P = 3. The loss is at most 6 (three opposite 2-point lines; one 3-point line loses at most 3). So |G| ∈ [47, 54] ∩ 3ℤ = **{48, 51, 54}**.
- k = 55: C(55,2) = 1485 < 5·364 = 1820, so P = 4. The loss is at most 8 (four opposite 2-point lines; with a 3-point line at most 3+2). So |G| ∈ [47, 55] ∩ 3ℤ = **{48, 51, 54}** again.

## R3 (balanced slices) — PROVEN
**Statement.** Let G ∈ RM_3(4,5) with |G| = n. Some nonzero linear functional λ, up to scaling, cuts F_3^5 into slices S_i = {λ = i} with Σ_i C(|r_i|,2) ≤ ⌊40·C(n,2)/121⌋, where r_i = G|_{S_i} ∈ RM_3(4,4). Moreover, in coordinates with λ = t, we have G = a + t b + t² c with a ∈ RM(4,4), b ∈ RM(3,4) and c ∈ RM(2,4). Hence:
- r0 = a, r1 = a+b+c and r2 = a+2b+c;
- r1−r0 and r2−r0 lie in RM(3,4), so the three slices share one RM(3,4)-coset;
- r0+r1+r2 = 2c ∈ RM(2,4).

**Proof.**
- Restricting to an affine hyperplane does not raise degree, so each r_i ∈ RM_3(4,4).
- Count pairs (point pair, functional class) with both points in the same slice. For a fixed pair {p,q}, the functionals λ with λ(p−q) = 0 form a 4-dimensional space: 80 nonzero functionals, i.e. 40 classes. Summing over the 121 classes gives 40·C(n,2). The minimum is at most the average.
- The slice identities come from substituting t = 0, 1, 2 and using t² = 1 at t = 2. ∎

Combined with the computed weight set of RM_3(4,4) in low weights (L1), R3 limits the slice-weight triples for n ∈ {48, 51, 54} to 21 admissible ones, every slice of weight ≤ 22.

## Closing the hypothesis 55 ∉ W(6,6) — COMPUTED (two independent programs)
**Claim.** RM_3(6,6) has no word of weight 55.

**Method.**
1. Suppose g ∈ RM_3(6,6) has |g| = 55.
2. R2 with k = 55 gives a direction e6 with ≤ 4 pairs and G = −F_{e6} ∈ RM_3(4,5) with |G| ∈ {48, 51, 54}.
3. By R3 and L1/L2, every such G is AGL(5,3)×F_3*-equivalent to one of the 23 L2 representatives (L2_reps; L2 itself was double-checked).
4. Such an equivalence extends to an affine map of F_3^6 that fixes the e6-direction.
5. Hence it suffices to enumerate, for each of the 23 representatives G, all g = A + tB + t²G with |g| = 55 and ≤ 4 pairs on e6-lines. This is the L3 enumeration with weight target W = 55 and pair budget P = 4: B modulo shears, all fibre-type deviations, all configurations of the outside opposite-pair points.

**Programs.**
- l3w.c: C. Configurations by direct loops; plain recursion; every emitted word rebuilt and re-checked for weight, degree ≤ 6, projection and pair count.
  - Validation: `l3w l2_reps.txt 53 3` and `l3w l2_reps.txt 54 3` reproduce the per-G counts of l3.c exactly (6 and 274; 0 differences over 23 G). The P=4 runs at W=53/54 give the same 6 and 274.
- sc_l3w.py: numpy. Independent recursion and syndrome-hash configuration search; generalised from sc_l3.py.
- Control: in 401 real weight-53/54 words of RM_3(6,6) (sA/sB samples), no direction has exactly 4 pairs. This is consistent with the P=4 runs adding no words.

**Result.** Both programs find **0 words**, so **55 ∉ W(6,6)**.
- `./l3w.exe l2_reps.txt 55 4` → `l3w_55_4.txt`: 0 words (badchk 0, 6.8M search nodes, 5 s).
- `python sc_l3w.py l2_reps.txt l3w_55_4.txt 55 4` → `sc_l3w_55_4.txt`: 0 words; per-G counts identical to C for all 23 G.
- Cross-check: at P=4, W=54 and W=53, the two programs agree on every G (274 and 6 words).

Together with R0 and R1 this closes the hyperplane / zero-pair case. Every hypothetical weight-55 word of RM_3(8,7) has full-dimensional support and a single-pair direction, so the L1–L4 search in RESULT.md is exhaustive.
