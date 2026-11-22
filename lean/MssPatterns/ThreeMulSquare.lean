/-
  3 n² is never a perfect square for n > 0.  Infinite descent, using
  that squares modulo 3 are 0 or 1.  Core Lean only; no Mathlib.
-/
namespace MssPatterns

/-- If a square is 0 modulo 3, then the root is 0 modulo 3. -/
theorem sq_mod3_zero_of_root {n : Nat} (h : (n * n) % 3 = 0) : n % 3 = 0 := by
  have hmod : (n * n) % 3 = ((n % 3) * (n % 3)) % 3 := Nat.mul_mod n n 3
  have h3 : n % 3 = 0 ∨ n % 3 = 1 ∨ n % 3 = 2 := by
    have : n % 3 < 3 := Nat.mod_lt n (by decide)
    omega
  rcases h3 with h0 | h1 | h2
  · exact h0
  · have : (n * n) % 3 = 1 := by rw [hmod, h1]; try decide
    omega
  · have : (n * n) % 3 = 1 := by rw [hmod, h2]; try decide
    omega

/-- Write `n = 3 * (n / 3)` when `n` is divisible by 3. -/
theorem eq_mul3_of_mod (n : Nat) (h : n % 3 = 0) : n = 3 * (n / 3) := by
  have := Nat.div_add_mod n 3
  omega

/-- Expand `(3k)² = 9 k²`. -/
theorem mul3_sq (k : Nat) : (3 * k) * (3 * k) = 3 * (3 * (k * k)) := by
  calc
    (3 * k) * (3 * k) = 3 * (k * (3 * k)) := Nat.mul_assoc 3 k (3 * k)
    _ = 3 * ((k * 3) * k) := by rw [Nat.mul_assoc k 3 k]
    _ = 3 * ((3 * k) * k) := by rw [Nat.mul_comm k 3]
    _ = 3 * (3 * (k * k)) := by rw [Nat.mul_assoc 3 k k]

/--
  For `n > 0`, `3 n²` is never a perfect square.
  Equivalently, this is the integer form of the irrationality of `√3`.
-/
theorem three_mul_sq_not_sq (n : Nat) :
    ∀ (m : Nat), 0 < n → 3 * (n * n) ≠ m * m := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    intro m hn heq
    -- 3 n² = m² ⇒ m² ≡ 0 (mod 3) ⇒ m ≡ 0 (mod 3).
    have hm0 : m % 3 = 0 := by
      have : (m * m) % 3 = 0 := by
        have : (3 * (n * n)) % 3 = 0 := by omega
        rw [← heq]
        exact this
      exact sq_mod3_zero_of_root this
    have hm : m = 3 * (m / 3) := eq_mul3_of_mod m hm0
    -- Then n² = 3 (m/3)², so n ≡ 0 (mod 3).
    have hn2 : n * n = 3 * ((m / 3) * (m / 3)) := by
      have : 3 * (n * n) = 3 * (3 * ((m / 3) * (m / 3))) := by
        calc
          3 * (n * n) = m * m := heq
          _ = (3 * (m / 3)) * (3 * (m / 3)) := by rw [← hm]
          _ = 3 * (3 * ((m / 3) * (m / 3))) := mul3_sq (m / 3)
      exact Nat.eq_of_mul_eq_mul_left (by decide : 0 < 3) this
    have hn0 : n % 3 = 0 := by
      have : (n * n) % 3 = 0 := by
        have : (3 * ((m / 3) * (m / 3))) % 3 = 0 := by omega
        rw [hn2]; exact this
      exact sq_mod3_zero_of_root this
    have hn3 : n = 3 * (n / 3) := eq_mul3_of_mod n hn0
    -- Cancel: 3 (n/3)² = (m/3)², and 0 < n/3 < n.
    have hpos : 0 < n / 3 := by
      have : n = 3 * (n / 3) := hn3
      omega
    have hlt : n / 3 < n := Nat.div_lt_self hn (by decide : 1 < 3)
    have hdesc : 3 * ((n / 3) * (n / 3)) = (m / 3) * (m / 3) := by
      have : 3 * (3 * ((n / 3) * (n / 3))) = 3 * ((m / 3) * (m / 3)) := by
        calc
          3 * (3 * ((n / 3) * (n / 3)))
              = (3 * (n / 3)) * (3 * (n / 3)) := (mul3_sq (n / 3)).symm
          _ = n * n := by rw [← hn3]
          _ = 3 * ((m / 3) * (m / 3)) := hn2
      exact Nat.eq_of_mul_eq_mul_left (by decide : 0 < 3) this
    have hne : 3 * ((n / 3) * (n / 3)) ≠ (m / 3) * (m / 3) :=
      ih (n / 3) hlt (m / 3) hpos
    exact hne hdesc

/-- Same statement with `n ^ 2` notation. -/
theorem three_mul_pow_two_not_sq {n m : Nat} (hn : 0 < n) : 3 * n ^ 2 ≠ m ^ 2 := by
  have : n ^ 2 = n * n := by
    simp [Nat.pow_succ, Nat.pow_zero]
  have : m ^ 2 = m * m := by
    simp [Nat.pow_succ, Nat.pow_zero]
  rw [this, ‹n ^ 2 = n * n›]
  exact three_mul_sq_not_sq n m hn

end MssPatterns
