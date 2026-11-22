/-
  Residue facts for squares, used in the "cells ≡ 1 (mod 24)" argument.
  Core Lean only (`omega`, `decide`).  No Mathlib.
-/
namespace MssPatterns

/-- Every natural number is 0, 1 or 2 modulo 3. -/
theorem mod3_cases (n : Nat) : n % 3 = 0 ∨ n % 3 = 1 ∨ n % 3 = 2 := by
  have : n % 3 < 3 := Nat.mod_lt n (by decide)
  omega

/-- Every natural number is 0, 1, 2 or 3 modulo 4. -/
theorem mod4_cases (n : Nat) : n % 4 = 0 ∨ n % 4 = 1 ∨ n % 4 = 2 ∨ n % 4 = 3 := by
  have : n % 4 < 4 := Nat.mod_lt n (by decide)
  omega

/-- Squares modulo 3 are 0 or 1 (never 2). -/
theorem sq_mod3 (n : Nat) : (n * n) % 3 = 0 ∨ (n * n) % 3 = 1 := by
  have hmod : (n * n) % 3 = ((n % 3) * (n % 3)) % 3 := Nat.mul_mod n n 3
  rcases mod3_cases n with h | h | h
  · rw [hmod, h]; try decide
  · rw [hmod, h]; try decide
  · rw [hmod, h]; try decide

/-- Squares modulo 4 are 0 or 1 (never 2 or 3). -/
theorem sq_mod4 (n : Nat) : (n * n) % 4 = 0 ∨ (n * n) % 4 = 1 := by
  have hmod : (n * n) % 4 = ((n % 4) * (n % 4)) % 4 := Nat.mul_mod n n 4
  rcases mod4_cases n with h | h | h | h
  · rw [hmod, h]; try decide
  · rw [hmod, h]; try decide
  · rw [hmod, h]; try decide
  · rw [hmod, h]; try decide

/-- If `n` is odd then `n` is 1, 3, 5 or 7 modulo 8. -/
theorem odd_mod8 (n : Nat) (h : n % 2 = 1) :
    n % 8 = 1 ∨ n % 8 = 3 ∨ n % 8 = 5 ∨ n % 8 = 7 := by
  have : n % 8 < 8 := Nat.mod_lt n (by decide)
  omega

/-- An odd square is 1 modulo 8.  (The cell, if it is an odd square, is 1 mod 8.) -/
theorem odd_sq_mod8 (n : Nat) (h : n % 2 = 1) : (n * n) % 8 = 1 := by
  have hmod : (n * n) % 8 = ((n % 8) * (n % 8)) % 8 := Nat.mul_mod n n 8
  rcases odd_mod8 n h with h8 | h8 | h8 | h8
  · rw [hmod, h8]; try decide
  · rw [hmod, h8]; try decide
  · rw [hmod, h8]; try decide
  · rw [hmod, h8]; try decide

/-- Squares modulo 8 are 0, 1 or 4. -/
theorem sq_mod8 (n : Nat) :
    (n * n) % 8 = 0 ∨ (n * n) % 8 = 1 ∨ (n * n) % 8 = 4 := by
  have hmod : (n * n) % 8 = ((n % 8) * (n % 8)) % 8 := Nat.mul_mod n n 8
  have : n % 8 < 8 := Nat.mod_lt n (by decide)
  have h8 : n % 8 = 0 ∨ n % 8 = 1 ∨ n % 8 = 2 ∨ n % 8 = 3 ∨
            n % 8 = 4 ∨ n % 8 = 5 ∨ n % 8 = 6 ∨ n % 8 = 7 := by omega
  rcases h8 with h | h | h | h | h | h | h | h
  all_goals (rw [hmod, h]; try decide)

/-- Three squares that sum to 3 modulo 4 are each 1 modulo 4 (hence odd). -/
theorem three_sq_sum_mod4_all_odd (a b c : Nat)
    (ha : (a * a) % 4 = 0 ∨ (a * a) % 4 = 1)
    (hb : (b * b) % 4 = 0 ∨ (b * b) % 4 = 1)
    (hc : (c * c) % 4 = 0 ∨ (c * c) % 4 = 1)
    (hsum : (a * a + b * b + c * c) % 4 = 3) :
    (a * a) % 4 = 1 ∧ (b * b) % 4 = 1 ∧ (c * c) % 4 = 1 := by
  -- Only 1+1+1 is 3 modulo 4, among {0,1}.
  omega

/-- Three numbers that are each 0 or 1 modulo 3, and that sum to 0 modulo 3,
    are either all 0 or all 1 modulo 3. -/
theorem three_mod3_sum_zero (a b c : Nat)
    (ha : a % 3 = 0 ∨ a % 3 = 1)
    (hb : b % 3 = 0 ∨ b % 3 = 1)
    (hc : c % 3 = 0 ∨ c % 3 = 1)
    (hsum : (a + b + c) % 3 = 0) :
    (a % 3 = 0 ∧ b % 3 = 0 ∧ c % 3 = 0) ∨
    (a % 3 = 1 ∧ b % 3 = 1 ∧ c % 3 = 1) := by
  omega

/-- Chinese remainder: 1 modulo 8 and 1 modulo 3 implies 1 modulo 24. -/
theorem mod24_of_mod8_and_mod3 (x : Nat) (h8 : x % 8 = 1) (h3 : x % 3 = 1) :
    x % 24 = 1 := by
  have : x % 24 < 24 := Nat.mod_lt x (by decide)
  have h8' : (x % 24) % 8 = 1 := by
    have : (8 : Nat) ∣ 24 := by decide
    rw [Nat.mod_mod_of_dvd x this, h8]
  have h3' : (x % 24) % 3 = 1 := by
    have : (3 : Nat) ∣ 24 := by decide
    rw [Nat.mod_mod_of_dvd x this, h3]
  omega

/--
  If a root `n` is odd and not divisible by 3, then the cell `n²` is 1 modulo 24.
  This is the residue half of "cells ≡ 1 (mod 24)" for a primitive target-family grid
  (where every root is odd and not divisible by 3).
-/
theorem odd_not_div3_sq_mod24 (n : Nat) (hodd : n % 2 = 1) (h3 : n % 3 ≠ 0) :
    (n * n) % 24 = 1 := by
  have h8 : (n * n) % 8 = 1 := odd_sq_mod8 n hodd
  have h3' : (n * n) % 3 = 1 := by
    have hs : (n * n) % 3 = 0 ∨ (n * n) % 3 = 1 := sq_mod3 n
    have hn0 : n % 3 ≠ 0 := h3
    have : (n * n) % 3 = ((n % 3) * (n % 3)) % 3 := Nat.mul_mod n n 3
    -- If n² ≡ 0 (mod 3) then n ≡ 0 (mod 3).
    have : n % 3 = 1 ∨ n % 3 = 2 := by
      rcases mod3_cases n with h | h | h
      · exact False.elim (hn0 h)
      · exact Or.inl h
      · exact Or.inr h
    rcases this with h | h
    · rw [Nat.mul_mod, h]; try decide
    · rw [Nat.mul_mod, h]; try decide
  exact mod24_of_mod8_and_mod3 (n * n) h8 h3'

/--
  The diagonal-offset combination `2A + B + D − 4e` is 0 modulo 24
  once A, B, D and e are each 1 modulo 24 (as they are, for odd squares
  not divisible by 3).  This is the "d ≡ 0 (mod 24)" congruence in the
  target family, stated on the integer combination rather than on an
  absolute value.
-/
theorem diag_offset_mod24 (A B D e : Int)
    (hA : A % 24 = 1) (hB : B % 24 = 1) (hD : D % 24 = 1) (he : e % 24 = 1) :
    (2 * A + B + D - 4 * e) % 24 = 0 := by
  omega

end MssPatterns
