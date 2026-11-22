/-
  The centre rule for a 3×3 magic square: if all eight lines equal S,
  then S = 3 × centre.  Elementary; no Mathlib.
-/
namespace MssPatterns

/-- A 3×3 grid of integers, row-major. -/
structure Grid where
  a : Int
  b : Int
  c : Int
  d : Int
  e : Int
  f : Int
  g : Int
  h : Int
  i : Int

namespace Grid

def row1 (G : Grid) : Int := G.a + G.b + G.c
def row2 (G : Grid) : Int := G.d + G.e + G.f
def row3 (G : Grid) : Int := G.g + G.h + G.i
def col1 (G : Grid) : Int := G.a + G.d + G.g
def col2 (G : Grid) : Int := G.b + G.e + G.h
def col3 (G : Grid) : Int := G.c + G.f + G.i
def diag1 (G : Grid) : Int := G.a + G.e + G.i
def diag2 (G : Grid) : Int := G.c + G.e + G.g

/-- Sum of all nine cells. -/
def total (G : Grid) : Int := G.a + G.b + G.c + G.d + G.e + G.f + G.g + G.h + G.i

/-- The eight-line identity: mid-row + mid-column + both diagonals = total + 3 × centre. -/
theorem eight_line_identity (G : Grid) :
    G.row2 + G.col2 + G.diag1 + G.diag2 = G.total + 3 * G.e := by
  simp [row2, col2, diag1, diag2, total]
  omega

/--
  Any 3×3 grid of integers whose eight lines all equal `S` has
  `S = 3 * centre`.
-/
theorem magic_sum_eq_three_center (G : Grid) (S : Int)
    (hR1 : G.row1 = S) (hR2 : G.row2 = S) (hR3 : G.row3 = S)
    (hC1 : G.col1 = S) (hC2 : G.col2 = S) (hC3 : G.col3 = S)
    (hD1 : G.diag1 = S) (hD2 : G.diag2 = S) :
    S = 3 * G.e := by
  have hid : G.row2 + G.col2 + G.diag1 + G.diag2 = G.total + 3 * G.e :=
    eight_line_identity G
  have hT : G.total = 3 * S := by
    have : G.total = G.row1 + G.row2 + G.row3 := by
      simp [total, row1, row2, row3]; omega
    omega
  omega

end Grid

end MssPatterns
