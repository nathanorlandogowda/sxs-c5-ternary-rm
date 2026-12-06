import Mathlib

/-! Counting steps for the case c = 6 of the Shi–Xing–Solé conjecture (RM_3(2m-6, m)).
F = {55, 56, 58, 65} are the four weights in [51, 100] that the searches never find.

1. Dimension cap: a smallest word of weight w ∈ F lives in dimension D with (3^D-1)/2 ≤ C(w,2), so D ≤ 7.
2. Ax: every weight of RM_3(4,5) = C_6(5) is divisible by 3, and no w ∈ F is, so D ≥ 6.
3. No zero projection: w = 2a + 3j with a ∈ W_5 ∩ [0, w/2] = {0,18,24,27,30,32} is impossible for w ∈ F.
4. Induction steps (three-sum lemma) for the interval [51, 3^m] with and without F. -/

namespace SxsC6

def Fset : Finset ℕ := {55, 56, 58, 65}

theorem cap7 : ∀ w ∈ Fset, (3 ^ 7 - 1) / 2 ≤ w.choose 2 := by decide
theorem cap8 : ∀ w ∈ Fset, w.choose 2 < (3 ^ 8 - 1) / 2 := by decide
theorem not_div3 : ∀ w ∈ Fset, w % 3 ≠ 0 := by decide

theorem no_zero_proj_small : ∀ w ∈ Fset, ∀ a ∈ ({0, 18, 24, 27, 30, 32} : Finset ℕ),
    ∀ j < 23, 2 * a + 3 * j ≠ w := by decide
theorem no_zero_proj_large (w a j : ℕ) (hw : w ≤ 65) (ha : 33 ≤ a) : 2 * a + 3 * j ≠ w := by omega

/-- "good" weights: [51, ∞) minus F. -/
def G (x : ℕ) : Prop := 51 ≤ x ∧ x ≠ 55 ∧ x ≠ 56 ∧ x ≠ 58 ∧ x ≠ 65

/-- Induction step without F: if t = 3^m ≥ 2187 and every good x ≤ t is a weight at level m, every good
x ≤ 3t is a sum of three terms, each 0 or a good number ≤ t. -/
theorem step_without_F (t x : ℕ) (ht : 2187 ≤ t) (hx : G x) (hx3 : x ≤ 3 * t) :
    ∃ a b c, a + b + c = x ∧ (a = 0 ∨ (G a ∧ a ≤ t)) ∧ (b = 0 ∨ (G b ∧ b ≤ t)) ∧
      (c = 0 ∨ (G c ∧ c ≤ t)) := by
  unfold G at *
  by_cases h1 : x ≤ t
  · exact ⟨x, 0, 0, by omega, Or.inr ⟨hx, h1⟩, Or.inl rfl, Or.inl rfl⟩
  by_cases h2 : x ≤ t + 150
  · exact ⟨t - 150, x - t + 150, 0, by omega, Or.inr ⟨by omega, by omega⟩,
      Or.inr ⟨by omega, by omega⟩, Or.inl rfl⟩
  by_cases h3 : x ≤ 2 * t
  · exact ⟨t, x - t, 0, by omega, Or.inr ⟨by omega, by omega⟩, Or.inr ⟨by omega, by omega⟩, Or.inl rfl⟩
  by_cases h4 : x ≤ 2 * t + 150
  · exact ⟨t, t - 150, x - 2 * t + 150, by omega, Or.inr ⟨by omega, by omega⟩,
      Or.inr ⟨by omega, by omega⟩, Or.inr ⟨by omega, by omega⟩⟩
  · exact ⟨t, t, x - 2 * t, by omega, Or.inr ⟨by omega, by omega⟩, Or.inr ⟨by omega, by omega⟩,
      Or.inr ⟨by omega, by omega⟩⟩

/-- Induction step with the full interval [51, t] (used if all of F occur at m = 7). -/
theorem step_full (t x : ℕ) (ht : 102 ≤ t) (hx : 51 ≤ x) (hx3 : x ≤ 3 * t) :
    ∃ a b c, a + b + c = x ∧ (a = 0 ∨ (51 ≤ a ∧ a ≤ t)) ∧ (b = 0 ∨ (51 ≤ b ∧ b ≤ t)) ∧
      (c = 0 ∨ (51 ≤ c ∧ c ≤ t)) := by
  by_cases h1 : x ≤ t
  · exact ⟨x, 0, 0, by omega, Or.inr ⟨hx, h1⟩, Or.inl rfl, Or.inl rfl⟩
  by_cases h2 : x ≤ 2 * t
  · by_cases h : 51 ≤ x - t
    · exact ⟨t, x - t, 0, by omega, Or.inr ⟨by omega, le_refl _⟩, Or.inr ⟨h, by omega⟩, Or.inl rfl⟩
    · exact ⟨x - 51, 51, 0, by omega, Or.inr ⟨by omega, by omega⟩, Or.inr ⟨le_refl _, by omega⟩, Or.inl rfl⟩
  · by_cases h : 51 ≤ x - 2 * t
    · exact ⟨t, t, x - 2 * t, by omega, Or.inr ⟨by omega, le_refl _⟩, Or.inr ⟨by omega, le_refl _⟩,
        Or.inr ⟨h, by omega⟩⟩
    · exact ⟨t, x - t - 51, 51, by omega, Or.inr ⟨by omega, le_refl _⟩, Or.inr ⟨by omega, by omega⟩,
        Or.inr ⟨le_refl _, by omega⟩⟩

/-- Gluing cannot create F: a sum of three weights from {0,27,36,45,48} ∪ G that is ≤ 65 has at most one part
≥ 51 (then it equals that part, which is in G) or at most two nonzero parts from {27,36,45,48}. -/
theorem not_glued : ∀ w ∈ Fset, ∀ a ∈ ({0, 27, 36, 45, 48} : Finset ℕ),
    ∀ b ∈ ({0, 27, 36, 45, 48} : Finset ℕ), a + b ≠ w := by decide
theorem no_three_low (a b c : ℕ) (ha : 27 ≤ a) (hb : 27 ≤ b) (hc : 27 ≤ c) : 65 < a + b + c := by omega
theorem big_part (a b : ℕ) (ha : 51 ≤ a) (hb : 27 ≤ b) : 65 < a + b := by omega

end SxsC6

#print axioms SxsC6.step_without_F
#print axioms SxsC6.step_full
#print axioms SxsC6.cap8
#print axioms SxsC6.no_zero_proj_small
#print axioms SxsC6.not_glued
