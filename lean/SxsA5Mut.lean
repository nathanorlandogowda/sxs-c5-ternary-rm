import Mathlib
-- Each statement below is FALSE; every one must fail.
example : ∀ p ≤ 29, p * (29 - p) < 210 := by decide
example : ∀ p ≤ 28, 2 * 364 - (28 : ℕ).choose 2 - 30 ≤ (28 - p).choose 2 + p.choose 2 →
    ((28 - p).choose 2 + p.choose 2 + 2 * (p * (28 - p))) % 3 ≠ 364 % 3 := by decide
example : ∀ w ∈ ({25, 26, 27, 28, 29, 31} : Finset ℕ), ∀ g ∈ ({0, 9, 12, 15} : Finset ℕ),
    ∀ j < 12, 2 * g + 3 * j ≠ w := by decide
example : ∀ w ∈ ({28, 29, 30} : Finset ℕ), 3 * (121 * (w - 27)) < 2 * w.choose 2 := by decide
