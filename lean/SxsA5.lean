import Mathlib

/-! Counting steps in the proof that weights 25, 26, 28, 29, 31 never occur in RM_3(2m-5, m)
(and that 10, 11, 13, 14 never occur in RM_3(2m-4, m)). The geometric facts are stated in the comments;
the arithmetic and the pigeonhole steps are checked here.

Notation: S = support (|S| = w), P_D = (3^D-1)/2 directions, n_v = pairs of S on a common v-line,
Σ_v n_v = C(w,2); loss_v = w - |F_v| = Σ_lines (|L∩S| - [σ_L ≠ 0]). -/

namespace SxsA5

/-! ### 1. Pigeonhole: if every direction holds a pair, many directions hold exactly one. -/
theorem single_pair_dirs {P : ℕ} (n : Fin P → ℕ) (h : ∀ i, 1 ≤ n i) :
    2 * P ≤ (∑ i, n i) + (Finset.univ.filter (fun i => n i = 1)).card := by
  have key : ∀ i, 2 ≤ n i + (if n i = 1 then 1 else 0) := by
    intro i; have := h i; split_ifs with h1 <;> omega
  have hs : ∑ _i : Fin P, 2 ≤ ∑ i, (n i + if n i = 1 then 1 else 0) :=
    Finset.sum_le_sum (fun i _ => key i)
  rw [Finset.sum_add_distrib, ← Finset.card_filter] at hs
  simpa [Finset.sum_const, Finset.card_univ, Fintype.card_fin, mul_comm] using hs

/-! ### 2. Dimension caps (projection lemma: P_D ≤ C(w,2) for a smallest counterexample). -/
theorem cap_c5_small : ∀ w ∈ ({25, 26} : Finset ℕ), w.choose 2 < (3 ^ 6 - 1) / 2 := by decide
theorem cap_c5_large : ∀ w ∈ ({28, 29, 31} : Finset ℕ), w.choose 2 < (3 ^ 7 - 1) / 2 := by decide
theorem cap_c4 : ∀ w ∈ ({10, 11, 13, 14} : Finset ℕ), w.choose 2 < (3 ^ 5 - 1) / 2 := by decide

/-! ### 3. Lemma Z: a zero projection gives w = 2|g1| + 3j with |g1| ∈ W_4 ∩ [0,15] = {0,9,12,15}. -/
theorem lemmaZ : ∀ w ∈ ({25, 26, 28, 29, 31} : Finset ℕ), ∀ g ∈ ({0, 9, 12, 15} : Finset ℕ),
    ∀ j < 12, 2 * g + 3 * j ≠ w := by decide

/-! ### 4. Per-line bound: a line with k ∈ {2,3} points of S has C(k,2) pairs and loss k - b (b ∈ {0,1}),
and 2 C(k,2) ≤ 3 (k - b), 2 (k - b) ≤ ... i.e. loss/2 ≤ pairs ≤ (3/2) loss. -/
theorem line_bounds : ∀ k ∈ ({2, 3} : Finset ℕ), ∀ b ∈ ({0, 1} : Finset ℕ),
    2 * k.choose 2 ≤ 3 * (k - b) ∧ (k - b) ≤ 2 * k.choose 2 := by decide

/-! ### 5. D = 5. Projections have weight in {18,24,27,30} ∩ [0,w-1] (Ax + Lemma Z). If none had weight 18 or 24
(resp. 18, 24, 27 for w = 31), every loss would be w-27 (resp. 1), and 2 Σ n ≤ 3 Σ loss contradicts Σ n = C(w,2). -/
theorem d5_28_29 : ∀ w ∈ ({28, 29} : Finset ℕ), 3 * (121 * (w - 27)) < 2 * w.choose 2 := by decide
theorem d5_31 : 3 * (121 * 1) < 2 * (31 : ℕ).choose 2 := by decide

/-! ### 6. D = 6 (P = 364). Losses lie in w - {18,24,27,30}; a single-pair direction has loss 1 (equal pair)
or 2 (opposite pair). -/
def losses (w : ℕ) : Finset ℕ := ({18, 24, 27, 30} : Finset ℕ).filter (· < w) |>.image (w - ·)
theorem losses_29 : 1 ∉ losses 29 ∧ 2 ∈ losses 29 := by decide
theorem losses_28 : 2 ∉ losses 28 ∧ ∀ l ∈ losses 28, l % 3 = 1 := by decide
theorem losses_31 : 2 ∉ losses 31 ∧ 1 ∈ losses 31 := by decide

/-- w = 29: at least 2·364 - C(29,2) = 322 single-pair directions, each an opposite pair; but p(29-p) ≤ 210. -/
theorem d6_29 : ∀ p ≤ 29, p * (29 - p) < 2 * 364 - (29 : ℕ).choose 2 := by decide

/-- w = 28: ≥ 350 equal pairs, and every loss ≡ 1 (mod 3). By Lemma M, Σ_v loss_v ≡ (#equal - #opposite)
(mod 3), i.e. eq + 2·opp ≡ 364 (mod 3). No sign split p satisfies both. -/
theorem d6_28 : ∀ p ≤ 28, 2 * 364 - (28 : ℕ).choose 2 ≤ (28 - p).choose 2 + p.choose 2 →
    ((28 - p).choose 2 + p.choose 2 + 2 * (p * (28 - p))) % 3 ≠ 364 % 3 := by decide

/-- w = 31: some direction has loss 1, i.e. a projection g of weight 30. -/
theorem d6_31_exists : 0 < 2 * 364 - (31 : ℕ).choose 2 := by decide

/-- w = 31: every projection of g has weight 31 - loss_U with loss_U ∈ {1,4,7,13,31}; loss_U = 1 would allow
one pair in U, but U holds 4 directions, each with a pair. If all projections of g (121 directions of F_3^5)
had weight in {0, 18}, each loss would be ≥ 12, so each would hold ≥ 6 pairs: 121·6 > C(30,2). -/
theorem d6_31_g : 121 * 6 > (30 : ℕ).choose 2 ∧ 1 < 4 := by decide

end SxsA5

#print axioms SxsA5.single_pair_dirs
#print axioms SxsA5.d6_28
#print axioms SxsA5.d6_29
#print axioms SxsA5.lemmaZ
