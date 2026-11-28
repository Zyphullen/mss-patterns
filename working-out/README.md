# Hourglass working-out, by Zyphullen

A 3×3 magic square of squares would need nine distinct squares whose
rows, columns and both main diagonals share one sum.  One way in is
the *hourglass*: three Pythagorean triangles whose Y-values
Y = 2pq / h² satisfy Y1 + Y2 = Y3, with none of them zero.  If no
such triple exists, there is no 9/9 magic square of squares.

This folder is a working-out log of that approach.  It is not a claim
that the hourglass is settled, and it is separate from the frozen
paper.  Credit: **Zyphullen**.

## Status at a glance

The cheap uniform tools are exhausted.  Several pieces are proved;
searches give supporting evidence; the all-triangles statement is
still open.  The next things to fix are listed below.

### Proved (computer-assisted, except the Lean check named below)

- **Picard rank of the K3 surface Y6 is 20.**  Y6 is cut out by three
  diagonal quadrics in P⁵; S is a double cover of Y6.  The Néron–Severi
  lattice has discriminant −48 and signature (1,19), from 196 explicit
  curves and a Gram-matrix rank of 20.  Smooth rational curves over ℂ
  in degrees 1–4: 32 lines, 32 conics, 0 cubics, 608 quartics (none of
  the quartics over Q).  Over Q, up to degree 8, the only smooth
  rational curves are the 24 trivial conics and 96 sextics (lying over
  6 plane sextics).
- **The 6 sextics hold only trivial points (PNQ-16e).**  A 2-descent
  with d dividing 30 gives 16 cases.  Fifteen have no local points.
  The d = 5 case reduces to y² = 45w⁴ + 10w² + 45, whose Jacobian has
  rank 0 and torsion of order 4.  That forces X = 1, which gives only
  the trivial points (0, −24/25) and (24/25, 0).  Hexagon symmetry
  carries this to all six plane sextics.
- **Twist lemma (PNQ-16i).**  On a primitive integral point of S,
  x_{2k} + i·x_{2k+1} = g_k · ε_k · (1+i) · α_k² with ε_k ∈ {1, i}.
  That gives a complete set of 8 twists.  All 8 survive, because each
  contains trivial points, so this descent removes nothing.
- **3 never divides any x_j.**  This is part (c) of the twist lemma,
  from x0² + x2² + x5² = 3w² together with the three Gaussian
  relations.  It is formalised in core Lean 4 in
  [`lean/NotDiv3.lean`](lean/NotDiv3.lean).

Related structural facts, also proved along the way: among the 18
genus-1 families over Q, only members made of trivial-conic pairs lift
to genus ≤ 1 on S (PNQ-16f).  For the 6 even families the Jacobian
splits as Ea² × Eb² × Ec with rank at least 9 (PNQ-16g).  For the 12
odd families the lift has genus 5 (this corrects an earlier “genus 4”
label), and the Jacobian splits as Ea² × Ec × E1 × E2 with rank at
least 10 (PNQ-16h).  So Chabauty, Dem'janenko–Manin and quadratic
Chabauty cannot close those families all at once.  Local and descent
tests on the fibres are blocked too, because the trivial sections are
present everywhere.

### Computer-checked evidence (not a proof)

- No hourglass among primitive triangles with hypotenuse up to
  100,000 (15,919 triangles, about 1.3×10⁸ pairs).  A planted control
  was found, so the search does detect a genuine hit when one is
  present.
- Height searches in the even-family chart: 18,306 solutions with
  numerators and denominators ≤ 150, all trivial.
- Height searches in the odd-family chart: 55,078 solutions at the
  same height bound, all trivial.

### Next things to fix (still open)

- Singular rational curves on Y6.
- Curves of degree above 8.
- Isolated rational points that lie on no low-genus curve.
- The Bombieri–Lang conditionality: S is of general type
  (χ = 8, p_g = 7, q = 0, K² = 16, e = 80), so Bombieri–Lang would
  place the rational points on finitely many curves, but that
  conjecture is itself a next thing to fix, or to go around.
- The remaining twists for the triangles 5-12-13 and 8-15-17.

A brand-new idea is needed for a uniform argument.  Proving single
members one by one would add evidence, not a proof for every
triangle.

## What's in this folder

| Path | What it is |
|------|------------|
| [`visuals/`](visuals/) | Dark-mode pictures of the hourglass, the curves, the map of Y6, the sextics, the 18 families, and the whole-surface split. |
| [`scripts/`](scripts/) | The Sage worksheets used in PNQ-16 through 16i.  Large `.sobj` caches are omitted; see the scripts README. |
| [`lean/`](lean/) | A plan for formalising the proved pieces, plus one small core-Lean check of “3 never divides any x_j”.  No Mathlib. |

The notes behind this log are the PNQ-16…16i sessions (27 Nov 2026).

## How this sits next to the rest of the repo

The pattern atlas, the elementary identities, and the existing Lean
library stay as they are.  This folder only records the hourglass
working-out.  Nothing here changes the frozen paper.
