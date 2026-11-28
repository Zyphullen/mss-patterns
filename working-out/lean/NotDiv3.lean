/-
  Side fact from the hourglass twist lemma (PNQ-16i):
  on a primitive integral point of the surface S, 3 never divides
  any coordinate x_j.  The input is the three Gaussian relations
  x_{2k}² + x_{2k+1}² = 2 w² together with
  x0² + x2² + x5² = 3 w², and the 3-part of primitivity
  (3 does not divide every coordinate and w).

  Core Lean 4 only (`omega`, `decide`); no Mathlib.
-/
namespace MssPatterns
namespace Hourglass

/-- `(n * n) % 3 = ((n % 3) * (n % 3)) % 3`. -/
theorem mul_emod_sq (n : Int) : (n * n) % 3 = ((n % 3) * (n % 3)) % 3 :=
  Int.mul_emod n n 3

/-- Every integer is 0, 1 or 2 modulo 3. -/
theorem mod3_cases (n : Int) : n % 3 = 0 ∨ n % 3 = 1 ∨ n % 3 = 2 := by
  have : n % 3 < 3 := Int.emod_lt_of_pos n (by decide : (0 : Int) < 3)
  have : 0 ≤ n % 3 := Int.emod_nonneg n (by decide : (3 : Int) ≠ 0)
  omega

/-- Squares modulo 3 are 0 or 1 (never 2). -/
theorem sq_mod3 (n : Int) : (n * n) % 3 = 0 ∨ (n * n) % 3 = 1 := by
  have hmod := mul_emod_sq n
  rcases mod3_cases n with h | h | h
  · rw [hmod, h]; decide
  · rw [hmod, h]; decide
  · rw [hmod, h]; decide

/-- If a square is 0 modulo 3, then the root is 0 modulo 3. -/
theorem sq_mod3_zero_of_root {n : Int} (h : (n * n) % 3 = 0) : n % 3 = 0 := by
  have hmod := mul_emod_sq n
  rcases mod3_cases n with h0 | h1 | h2
  · exact h0
  · have : (n * n) % 3 = 1 := by rw [hmod, h1]; decide
    omega
  · have : (n * n) % 3 = 1 := by rw [hmod, h2]; decide
    omega

/-- If the root is 0 modulo 3, then the square is 0 modulo 3. -/
theorem sq_mod3_of_root_zero {n : Int} (h : n % 3 = 0) : (n * n) % 3 = 0 := by
  rw [mul_emod_sq, h]; decide

/-- If the square is 1 modulo 3, then the root is not 0 modulo 3. -/
theorem root_not_div3_of_sq_one {n : Int} (h : (n * n) % 3 = 1) : n % 3 ≠ 0 := by
  intro hz
  have : (n * n) % 3 = 0 := sq_mod3_of_root_zero hz
  omega

/-- Write `n = 3 * (n / 3)` when `n` is divisible by 3. -/
theorem eq_mul3_of_mod (n : Int) (h : n % 3 = 0) : n = 3 * (n / 3) :=
  (Int.mul_ediv_cancel_of_emod_eq_zero h).symm

/-- Expand `(3k)² = 9 k²`. -/
theorem mul3_sq (k : Int) : (3 * k) * (3 * k) = 9 * (k * k) := by
  calc
    (3 * k) * (3 * k) = 3 * (k * (3 * k)) := Int.mul_assoc 3 k (3 * k)
    _ = 3 * ((k * 3) * k) := by rw [Int.mul_assoc k 3 k]
    _ = 3 * ((3 * k) * k) := by rw [Int.mul_comm k 3]
    _ = 3 * (3 * (k * k)) := by rw [Int.mul_assoc 3 k k]
    _ = (3 * 3) * (k * k) := (Int.mul_assoc 3 3 (k * k)).symm
    _ = 9 * (k * k) := by rw [show (3 * 3 : Int) = 9 from rfl]

/-- `9A + 9B + 9C = 9 (A + B + C)`. -/
theorem nine_add3 (A B C : Int) :
    9 * A + 9 * B + 9 * C = 9 * (A + B + C) := by
  omega

/-- `3 * (3 * S) = 9 * S`. -/
theorem three_mul_three (S : Int) : 3 * (3 * S) = 9 * S := by
  omega

/--
  Three squares that sum to 0 modulo 3 are either all 0 or all 1
  modulo 3.
-/
theorem three_sq_sum_mod3 (a b c : Int)
    (hsum : (a * a + b * b + c * c) % 3 = 0) :
    ((a * a) % 3 = 0 ∧ (b * b) % 3 = 0 ∧ (c * c) % 3 = 0) ∨
    ((a * a) % 3 = 1 ∧ (b * b) % 3 = 1 ∧ (c * c) % 3 = 1) := by
  have ha := sq_mod3 a
  have hb := sq_mod3 b
  have hc := sq_mod3 c
  have hab : (a * a + b * b) % 3 = ((a * a) % 3 + (b * b) % 3) % 3 :=
    Int.add_emod (a * a) (b * b) 3
  have habc :
      (a * a + b * b + c * c) % 3 =
        (((a * a + b * b) % 3) + (c * c) % 3) % 3 :=
    Int.add_emod (a * a + b * b) (c * c) 3
  omega

/-- `(2 * t) % 3` is 0 if `t % 3 = 0`, and 2 if `t % 3 = 1`. -/
theorem two_mul_emod (t : Int) (ht : t % 3 = 0 ∨ t % 3 = 1) :
    (2 * t) % 3 = 0 ∨ (2 * t) % 3 = 2 := by
  have hmod : (2 * t) % 3 = (2 * (t % 3)) % 3 := by
    have h := Int.mul_emod (2 : Int) t 3
    -- 2 % 3 = 2
    simpa using h
  rcases ht with h0 | h1
  · left; rw [hmod, h0]; decide
  · right; rw [hmod, h1]; decide

theorem two_mul_emod_zero {t : Int} (ht : t % 3 = 0) : (2 * t) % 3 = 0 := by
  have h := Int.mul_emod (2 : Int) t 3
  have : (2 * t) % 3 = (2 * (t % 3)) % 3 := by simpa using h
  rw [this, ht]; decide

/--
  From `x0² + x2² + x5² = 3 w²`, if 3 divides x0, x2 and x5,
  then 3 divides w.
-/
theorem three_divides_w {x0 x2 x5 w : Int}
    (hrel : x0 * x0 + x2 * x2 + x5 * x5 = 3 * (w * w))
    (h0 : x0 % 3 = 0) (h2 : x2 % 3 = 0) (h5 : x5 % 3 = 0) :
    w % 3 = 0 :=
  let k0 := x0 / 3
  let k2 := x2 / 3
  let k5 := x5 / 3
  have hx0 : x0 = 3 * k0 := eq_mul3_of_mod x0 h0
  have hx2 : x2 = 3 * k2 := eq_mul3_of_mod x2 h2
  have hx5 : x5 = 3 * k5 := eq_mul3_of_mod x5 h5
  by
  have hexp :
      x0 * x0 + x2 * x2 + x5 * x5 = 9 * (k0 * k0 + k2 * k2 + k5 * k5) := by
    calc
      x0 * x0 + x2 * x2 + x5 * x5
          = (3 * k0) * (3 * k0) + (3 * k2) * (3 * k2) + (3 * k5) * (3 * k5) := by
            rw [hx0, hx2, hx5]
      _ = 9 * (k0 * k0) + 9 * (k2 * k2) + 9 * (k5 * k5) := by
            rw [mul3_sq k0, mul3_sq k2, mul3_sq k5]
      _ = 9 * (k0 * k0 + k2 * k2 + k5 * k5) := nine_add3 (k0 * k0) (k2 * k2) (k5 * k5)
  have hw :
      3 * (k0 * k0 + k2 * k2 + k5 * k5) = w * w := by
    have :
        3 * (3 * (k0 * k0 + k2 * k2 + k5 * k5)) = 3 * (w * w) := by
      calc
        3 * (3 * (k0 * k0 + k2 * k2 + k5 * k5))
            = 9 * (k0 * k0 + k2 * k2 + k5 * k5) := three_mul_three _
        _ = x0 * x0 + x2 * x2 + x5 * x5 := hexp.symm
        _ = 3 * (w * w) := hrel
    exact Int.eq_of_mul_eq_mul_left (by decide : (3 : Int) ≠ 0) this
  have : (w * w) % 3 = 0 := by
    rw [← hw]
    omega
  exact sq_mod3_zero_of_root this

/--
  From a Gaussian pair `a² + b² = 2 w²`, if 3 divides a and w then
  3 divides b.
-/
theorem three_divides_partner {a b w : Int}
    (hrel : a * a + b * b = 2 * (w * w))
    (ha : a % 3 = 0) (hw : w % 3 = 0) :
    b % 3 = 0 := by
  have ha2 : (a * a) % 3 = 0 := sq_mod3_of_root_zero ha
  have hw2 : (w * w) % 3 = 0 := sq_mod3_of_root_zero hw
  have hleft : (a * a + b * b) % 3 = ((a * a) % 3 + (b * b) % 3) % 3 :=
    Int.add_emod (a * a) (b * b) 3
  have hright : (2 * (w * w)) % 3 = 0 := two_mul_emod_zero hw2
  have : (b * b) % 3 = 0 := by
    have hsum : (a * a + b * b) % 3 = (2 * (w * w)) % 3 := by rw [hrel]
    have hlt : (b * b) % 3 < 3 :=
      Int.emod_lt_of_pos (b * b) (by decide : (0 : Int) < 3)
    have hge : 0 ≤ (b * b) % 3 :=
      Int.emod_nonneg (b * b) (by decide : (3 : Int) ≠ 0)
    omega
  exact sq_mod3_zero_of_root this

/--
  From a Gaussian pair `a² + b² = 2 w²`, if 3 does not divide a,
  then 3 does not divide b.
-/
theorem partner_not_div3 {a b w : Int}
    (hrel : a * a + b * b = 2 * (w * w))
    (ha : a % 3 ≠ 0) :
    b % 3 ≠ 0 := by
  intro hb
  have ha2 : (a * a) % 3 = 1 := by
    have hs := sq_mod3 a
    have : (a * a) % 3 ≠ 0 := by
      intro hz
      exact ha (sq_mod3_zero_of_root hz)
    rcases hs with h0 | h1
    · exact False.elim (this h0)
    · exact h1
  have hb2 : (b * b) % 3 = 0 := sq_mod3_of_root_zero hb
  have hleft : (a * a + b * b) % 3 = 1 := by
    have : (a * a + b * b) % 3 = ((a * a) % 3 + (b * b) % 3) % 3 :=
      Int.add_emod (a * a) (b * b) 3
    rw [this, ha2, hb2]; decide
  have hright : (2 * (w * w)) % 3 = 0 ∨ (2 * (w * w)) % 3 = 2 :=
    two_mul_emod (w * w) (sq_mod3 w)
  have : (2 * (w * w)) % 3 = 1 := by
    rw [← hrel]; exact hleft
  omega

/-- Swap the two legs of a Gaussian relation. -/
theorem gaussian_swap {a b w : Int}
    (h : a * a + b * b = 2 * (w * w)) :
    b * b + a * a = 2 * (w * w) := by
  rw [Int.add_comm, h]

/--
  On a primitive integral point of S satisfying the three Gaussian
  relations and `x0² + x2² + x5² = 3 w²`, 3 divides none of
  x0, …, x5 (and not w either).
-/
theorem not_div3
    (x0 x1 x2 x3 x4 x5 w : Int)
    (h01 : x0 * x0 + x1 * x1 = 2 * (w * w))
    (h23 : x2 * x2 + x3 * x3 = 2 * (w * w))
    (h45 : x4 * x4 + x5 * x5 = 2 * (w * w))
    (h325 : x0 * x0 + x2 * x2 + x5 * x5 = 3 * (w * w))
    (hprim :
      ¬ (x0 % 3 = 0 ∧ x1 % 3 = 0 ∧ x2 % 3 = 0 ∧
         x3 % 3 = 0 ∧ x4 % 3 = 0 ∧ x5 % 3 = 0 ∧ w % 3 = 0)) :
    x0 % 3 ≠ 0 ∧ x1 % 3 ≠ 0 ∧ x2 % 3 ≠ 0 ∧
    x3 % 3 ≠ 0 ∧ x4 % 3 ≠ 0 ∧ x5 % 3 ≠ 0 ∧ w % 3 ≠ 0 := by
  have hsum : (x0 * x0 + x2 * x2 + x5 * x5) % 3 = 0 := by
    rw [h325]; omega
  have hcases := three_sq_sum_mod3 x0 x2 x5 hsum
  rcases hcases with hall0 | hall1
  · -- All of x0, x2, x5 are 0 mod 3, which forces everything to be,
    -- contradicting primitivity.
    have hx0 : x0 % 3 = 0 := sq_mod3_zero_of_root hall0.1
    have hx2 : x2 % 3 = 0 := sq_mod3_zero_of_root hall0.2.1
    have hx5 : x5 % 3 = 0 := sq_mod3_zero_of_root hall0.2.2
    have hw : w % 3 = 0 := three_divides_w h325 hx0 hx2 hx5
    have hx1 : x1 % 3 = 0 := three_divides_partner h01 hx0 hw
    have hx3 : x3 % 3 = 0 := three_divides_partner h23 hx2 hw
    have hx4 : x4 % 3 = 0 :=
      three_divides_partner (gaussian_swap h45) hx5 hw
    exact False.elim (hprim ⟨hx0, hx1, hx2, hx3, hx4, hx5, hw⟩)
  · -- All of x0, x2, x5 are 1 mod 3, hence not 0; their Gaussian
    -- partners and w follow.
    have hx0 : x0 % 3 ≠ 0 := root_not_div3_of_sq_one hall1.1
    have hx2 : x2 % 3 ≠ 0 := root_not_div3_of_sq_one hall1.2.1
    have hx5 : x5 % 3 ≠ 0 := root_not_div3_of_sq_one hall1.2.2
    have hx1 : x1 % 3 ≠ 0 := partner_not_div3 h01 hx0
    have hx3 : x3 % 3 ≠ 0 := partner_not_div3 h23 hx2
    have hx4 : x4 % 3 ≠ 0 := partner_not_div3 (gaussian_swap h45) hx5
    have hw : w % 3 ≠ 0 := by
      intro hw0
      have ha2 : (x0 * x0) % 3 = 1 := hall1.1
      have hb2 : (x1 * x1) % 3 = 1 := by
        have hs := sq_mod3 x1
        have : (x1 * x1) % 3 ≠ 0 := by
          intro hz
          exact hx1 (sq_mod3_zero_of_root hz)
        rcases hs with h0 | h1
        · exact False.elim (this h0)
        · exact h1
      have hleft : (x0 * x0 + x1 * x1) % 3 = 2 := by
        have : (x0 * x0 + x1 * x1) % 3 =
            ((x0 * x0) % 3 + (x1 * x1) % 3) % 3 :=
          Int.add_emod (x0 * x0) (x1 * x1) 3
        rw [this, ha2, hb2]; decide
      have hright : (2 * (w * w)) % 3 = 0 :=
        two_mul_emod_zero (sq_mod3_of_root_zero hw0)
      have : (2 * (w * w)) % 3 = 2 := by
        rw [← h01]; exact hleft
      omega
    exact ⟨hx0, hx1, hx2, hx3, hx4, hx5, hw⟩

end Hourglass
end MssPatterns
