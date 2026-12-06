import Mathlib

/-! Arithmetic core of: weights 19..23 never occur in RM_3(2m-5, m).
Geometric input (paper): for a full-span codeword of weight w in RM_3(2D-5, D), every parallel class of
hyperplanes cuts the support into slices (a,b,c), a+b+c = w, with `Ok a b c` (all nonzero: sizes in W3;
one zero: other two in W4), and summing k^2 over all hyperplanes gives
3 * Σ_classes (a^2+b^2+c^2) = w(w-1)(P-1) + 3wP, P = number of classes. -/

namespace SxsC5

def W3 (k : ℕ) : Bool := k == 6 || decide (8 ≤ k)
def W4 (k : ℕ) : Bool := k == 9 || k == 12 || decide (15 ≤ k)
def Ok (a b c : ℕ) : Bool :=
  if a = 0 then (b != 0 && c != 0 && W4 b && W4 c)
  else if b = 0 then (c != 0 && W4 a && W4 c)
  else if c = 0 then (W4 a && W4 b)
  else (W3 a && W3 b && W3 c)

def sq (t : ℕ × ℕ × ℕ) : ℕ := t.1 ^ 2 + t.2.1 ^ 2 + t.2.2 ^ 2

/-- residue of a^2+b^2+c^2 modulo M is forced to r for every admissible split of w -/
def forced (w M r : ℕ) : Bool :=
  (List.range (w+1)).all fun a => (List.range (w+1-a)).all fun b =>
    !(Ok a b (w-a-b)) || ((a^2+b^2+(w-a-b)^2) % M == r)

def noSplit (w : ℕ) : Bool :=
  (List.range (w+1)).all fun a => (List.range (w+1-a)).all fun b => !(Ok a b (w-a-b))

theorem forced_spec {w M r : ℕ} (h : forced w M r = true) (a b c : ℕ) (hs : a + b + c = w)
    (ho : Ok a b c = true) : (a^2+b^2+c^2) % M = r := by
  unfold forced at h
  rw [List.all_eq_true] at h
  have ha : a ∈ List.range (w+1) := List.mem_range.2 (by omega)
  have h2 := h a ha
  rw [List.all_eq_true] at h2
  have hb : b ∈ List.range (w+1-a) := List.mem_range.2 (by omega)
  have h3 := h2 b hb
  have hc : c = w - a - b := by omega
  subst hc
  simp only [ho, Bool.not_true, Bool.false_or, beq_iff_eq] at h3
  exact h3

theorem noSplit_spec {w : ℕ} (h : noSplit w = true) (a b c : ℕ) (hs : a + b + c = w) :
    Ok a b c = false := by
  unfold noSplit at h
  rw [List.all_eq_true] at h
  have h2 := h a (List.mem_range.2 (by omega))
  rw [List.all_eq_true] at h2
  have h3 := h2 b (List.mem_range.2 (by omega))
  have hc : c = w - a - b := by omega
  subst hc
  simpa using h3

theorem f21 : forced 21 8 1 = true := by decide +kernel
theorem f22 : forced 22 8 4 = true := by decide +kernel
theorem f23 : forced 23 4 1 = true := by decide +kernel
theorem f20 : forced 20 1000 136 = true := by decide +kernel
theorem n19 : noSplit 19 = true := by decide +kernel

theorem sum_mod {P M r : ℕ} (s : Fin P → ℕ) (h : ∀ i, s i % M = r % M) :
    (∑ i, s i) % M = (P * r) % M := by
  rw [Finset.sum_nat_mod]
  simp only [h]
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul, Nat.mul_mod, Nat.mod_mod,
    ← Nat.mul_mod]

/-- Main arithmetic theorem: no family of admissible splits satisfies the second-moment identity. -/
theorem no_weight (w : ℕ) (hw : 19 ≤ w ∧ w ≤ 23) (P : ℕ) (hP : 1 ≤ P)
    (cls : Fin P → ℕ × ℕ × ℕ)
    (hsum : ∀ i, (cls i).1 + (cls i).2.1 + (cls i).2.2 = w)
    (hok : ∀ i, Ok (cls i).1 (cls i).2.1 (cls i).2.2 = true)
    (hmom : 3 * (∑ i, sq (cls i)) = w * (w - 1) * (P - 1) + 3 * w * P) : False := by
  have i0 : Fin P := ⟨0, hP⟩
  obtain ⟨h1, h2⟩ := hw
  have key : ∀ M r, forced w M r = true → (∑ i, sq (cls i)) % M = (P * r) % M := by
    intro M r hf
    apply sum_mod
    intro i
    rw [Nat.mod_eq_of_lt (a := r) ?_ |>.symm.trans rfl]
    · unfold sq; rw [forced_spec hf _ _ _ (hsum i) (hok i)]
      by_cases hM : r < M
      · rw [Nat.mod_eq_of_lt hM]
      · exfalso
        have := forced_spec hf _ _ _ (hsum i0) (hok i0)
        have hpos : 0 < M := by
          rcases Nat.eq_zero_or_pos M with h | h
          · subst h; simp at this
            omega
          · exact h
        have := Nat.mod_lt ((cls i0).1 ^ 2 + (cls i0).2.1 ^ 2 + (cls i0).2.2 ^ 2) hpos
        omega
    · by_contra hc
      have := forced_spec hf _ _ _ (hsum i0) (hok i0)
      have hpos : 0 < M := by
        rcases Nat.eq_zero_or_pos M with h | h
        · subst h; simp at hc
        · exact h
      have := Nat.mod_lt ((cls i0).1 ^ 2 + (cls i0).2.1 ^ 2 + (cls i0).2.2 ^ 2) hpos
      omega
  interval_cases w
  · have := noSplit_spec n19 _ _ _ (hsum i0); rw [hok i0] at this; exact absurd this (by decide)
  · have k := key 1000 136 f20
    -- every class has square-sum exactly 136
    have hall : ∀ i, sq (cls i) = 136 := by
      intro i; have := forced_spec f20 _ _ _ (hsum i) (hok i)
      have hlt : sq (cls i) < 1000 := by
        unfold sq
        have := hsum i
        nlinarith [Nat.zero_le (cls i).1, Nat.zero_le (cls i).2.1, Nat.zero_le (cls i).2.2]
      unfold sq at hlt ⊢; omega
    simp only [hall, Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul] at hmom
    omega
  · have k := key 8 1 f21; omega
  · have k := key 8 4 f22; omega
  · have k := key 4 1 f23; omega

end SxsC5

#print axioms SxsC5.no_weight
