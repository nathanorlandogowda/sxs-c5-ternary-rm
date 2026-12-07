import Mathlib

/-! Arithmetic and counting steps of the proof that 55 is not a weight of RM_3(8,7) (c6w55/PROOFS.md).
The exhaustive searches L1–L4 and the l3w search are COMPUTED by two programs; this file checks the
hand-proof parts R0–R3 and Lemma B (Chevalley–Warning). -/

namespace SxsW55Mut

open Finset BigOperators

/-! ## Directions -/
theorem dirs7 : (3 ^ 7 - 1) / 2 = 1093 := by norm_num
theorem dirs6 : (3 ^ 6 - 1) / 2 = 364 := by norm_num
theorem dirs5 : (3 ^ 5 - 1) / 2 = 121 := by norm_num

/-! ## Pigeonhole: if the pair counts over P directions sum to less than (k+1)P, some direction has ≤ k. -/
theorem pigeon (P k : ℕ) (n : Fin P → ℕ) (h : ∑ i, n i < (k + 1) * P) : ∃ i, n i ≤ k := by
  by_contra hc
  push_neg at hc
  have h2 : ∑ _i : Fin P, (k + 1) ≤ ∑ i, n i := Finset.sum_le_sum (fun i _ => hc i)
  simp [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul] at h2
  nlinarith

/-- R1(b): 1485 point pairs over 1093 directions. -/
theorem r1_count : Nat.choose 55 2 < 2 * 1093 := by decide
/-- R2, k ∈ {53,54}: some direction of F_3^6 has ≤ 3 pairs. -/
theorem r2_count : Nat.choose 54 2 < 4 * 364 ∧ Nat.choose 53 2 < 4 * 364 := by decide
/-- R2, k = 55 (weight 55 in RM_3(6,6)): some direction has ≤ 4 pairs. -/
theorem r2_count55 : Nat.choose 55 2 < 4 * 364 := by decide

/-- R1: every direction has ≥ 1 pair (no zero-pair direction) and some has ≤ 1, hence exactly 1. -/
theorem r1_single (n : Fin 1093 → ℕ) (hpos : ∀ i, 1 ≤ n i) (hsum : ∑ i, n i = Nat.choose 55 2) :
    ∃ i, n i = 1 := by
  obtain ⟨i, hi⟩ := pigeon 1093 1 n (by rw [hsum]; decide)
  exact ⟨i, le_antisymm hi (hpos i)⟩

/-- R1(c): 53 one-point lines plus one 2-point line: weight 54 (equal values) or 53 (opposite). -/
theorem r1_weights : 53 + 1 = 54 ∧ 53 + 0 = 53 := by decide

/-! ## R2 loss table.
e = equal 2-point lines (loss 1, 1 pair), o = opposite 2-point lines (loss 2, 1 pair),
a = 3-point lines a,a,-a (loss 2, 3 pairs), b = 3-point lines a,a,a (loss 3, 3 pairs). -/
theorem r2_losses (k : ℕ) (hk : k = 53 ∨ k = 54 ∨ k = 55) :
    ∀ e o a b : ℕ, e + o + 3 * a + 3 * b ≤ (if k = 55 then 4 else 3) →
      (k - (e + 2 * o + 2 * a + 3 * b)) % 3 = 0 →
      k - (e + 2 * o + 2 * a + 3 * b) = 48 ∨ k - (e + 2 * o + 2 * a + 3 * b) = 51 ∨
        k - (e + 2 * o + 2 * a + 3 * b) = 54 := by
  intro e o a b hp hd
  rcases hk with rfl | rfl | rfl <;> simp at hp <;>
    (have : e ≤ 4 := by omega
     have : o ≤ 4 := by omega
     have : a ≤ 1 := by omega
     have : b ≤ 1 := by omega
     interval_cases e <;> interval_cases o <;> interval_cases a <;> interval_cases b <;> omega)

/-! ## R0: supports of dimension ≤ 5 are impossible (weights there are divisible by 3, or 0/27). -/
theorem r0_arith : 55 % 3 ≠ 0 ∧ 55 ≠ 0 ∧ 55 ≠ 27 := by decide

/-! ## Lemma B via Chevalley–Warning: weights of RM_3(r,m) with r < m are divisible by 3. -/
theorem weight_div3 [Fact (Nat.Prime 3)] {m : ℕ} (f : MvPolynomial (Fin m) (ZMod 3)) (hdeg : f.totalDegree < m) (hm : 1 ≤ m) :
    3 ∣ Fintype.card {x : Fin m → ZMod 3 // MvPolynomial.eval x f ≠ 0} := by
  have hz : 3 ∣ Fintype.card {x : Fin m → ZMod 3 // MvPolynomial.eval x f = 0} := by
    have := char_dvd_card_solutions (K := ZMod 3) 3 (f := f) (by simpa using hdeg)
    simpa using this
  have htot : Fintype.card {x : Fin m → ZMod 3 // MvPolynomial.eval x f ≠ 0}
      + Fintype.card {x : Fin m → ZMod 3 // MvPolynomial.eval x f = 0} = 3 ^ m := by
    rw [Fintype.card_subtype_compl, Nat.sub_add_cancel (Fintype.card_subtype_le _)]
    simp [Fintype.card_fun, ZMod.card]
  have h3m : 3 ∣ 3 ^ m := dvd_pow_self 3 (by omega)
  have := (Nat.dvd_add_right hz).mp (by rw [add_comm, htot]; exact h3m)
  exact this

/-! ## R3: balanced slices.  Bound b(n) = ⌊40·C(n,2)/121⌋; every admissible triple has all slices ≤ 22,
and with the computed weight set of RM_3(4,4) in [0,22] (L1, COMPUTED: {0,9,12,15,...,22}) exactly
21 triples remain. -/
def c2 (x : ℕ) : ℕ := x * (x - 1) / 2
theorem c2_eq (x : ℕ) : c2 x = Nat.choose x 2 := by rw [Nat.choose_two_right]; rfl

def bnd (n : ℕ) : ℕ := 40 * c2 n / 121

theorem bnd_vals : bnd 48 = 372 ∧ bnd 51 = 421 ∧ bnd 54 = 473 := by decide

/-- 40 of the 121 hyperplane classes contain a given difference vector (80 functionals vanish on it). -/
theorem r3_classes : (3 ^ 4 - 1) / 2 = 40 := by norm_num

/-- Every slice triple meeting the R3 bound has all three slices of weight ≤ 22. -/
theorem slices_le22 : ∀ n ∈ ({48, 51, 54} : Finset ℕ), ∀ a < 55, ∀ b < 55, a + b ≤ n →
    c2 a + c2 b + c2 (n - a - b) ≤ bnd n → a ≤ 22 ∧ b ≤ 22 ∧ n - a - b ≤ 22 := by decide

/-- Weights of RM_3(4,4) in [0,22]: COMPUTED in L1 (C + Python/MacWilliams, identical). -/
def W4 : Finset ℕ := {0, 9, 12, 15, 16, 17, 18, 19, 20, 21, 22}

def L21 : Finset (ℕ × ℕ × ℕ) :=
  {(12, 18, 18), (15, 15, 18), (15, 15, 21), (15, 16, 17), (15, 16, 20), (15, 17, 19), (15, 17, 22),
   (15, 18, 18), (15, 18, 21), (15, 19, 20), (16, 16, 16), (16, 16, 19), (16, 16, 22), (16, 17, 18),
   (16, 17, 21), (16, 18, 20), (16, 19, 19), (17, 17, 20), (17, 18, 19), (18, 18, 18)}

def adm (n a b : ℕ) : Prop :=
  a ≤ b ∧ b ≤ n - a - b ∧ a + b ≤ n ∧ a ∈ W4 ∧ b ∈ W4 ∧ n - a - b ∈ W4 ∧ c2 a + c2 b + c2 (n - a - b) ≤ bnd n

instance (n a b : ℕ) : Decidable (adm n a b) := by unfold adm; infer_instance

/-- The admissible sorted slice triples are exactly the 21 used by L2. -/
theorem triples_complete : ∀ n ∈ ({48, 51, 54} : Finset ℕ), ∀ a ∈ W4, ∀ b ∈ W4,
    adm n a b → (a, b, n - a - b) ∈ L21 := by decide
theorem triples_sound : ∀ t ∈ L21, adm (t.1 + t.2.1 + t.2.2) t.1 t.2.1 ∧
    t.1 + t.2.1 + t.2.2 - t.1 - t.2.1 = t.2.2 := by decide
theorem L21_card : L21.card = 21 := by decide

end SxsW55

#print axioms SxsW55Mut.pigeon
#print axioms SxsW55Mut.r1_single
#print axioms SxsW55Mut.r2_losses
#print axioms SxsW55Mut.weight_div3
#print axioms SxsW55Mut.slices_le22
#print axioms SxsW55Mut.triples_complete
#print axioms SxsW55Mut.triples_sound
