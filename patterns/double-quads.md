# Double Quads

Name by Zyphullen.  The eight lines are split into two groups of four;
each group shares a sum, and the two group-sums are different
(S₁ ≠ S₂).  This is a “Match 4 + Match 4”.

There are C(8,4)/2 = 35 raw 4+4 splits, which fall into **9 types**
(orbits under the eight dihedral symmetries of the square), labelled
A00–A08.  Linear algebra on the nine cells decides which types can
actually occur:

- **Blocked** (6 types): A00, A01, A02, A03, A04, A07.  The
  row-total / column-total identity forces S₁ = S₂, so the pattern
  collapses to an ordinary magic square (all eight lines equal).
- **Possible** (3 types), each of dimension 4 over the rationals:
  - A05 — the second group is identically 3e (four lines forced to
    the centre rule).
  - A06 — no line is forced to 3e.
  - A08 — four sides against four diameters, with the weaker tie
    4 S₂ = T + 3e.

Only **A06** has so far produced a grid of nine distinct squares.
A05 and A08 have no primitive square example with max root ≤ 3,000
(any example would have LMS ≥ 9,006,018).

## Smallest A06 (first by LMS)

Group sums 63,801 and 105,414; LMS = 105,414; T = 274,629.
The 63,801-group is the first row, the middle column and both
diagonals; the 105,414-group is the other four lines.

```
    2,116     10,609     51,076     ( 46  103  226)
   97,969      7,396         49     (313   86    7)
    5,329     45,796     54,289     ( 73  214  233)
```

This is the smallest possible A06 by LMS: a smaller LMS would force
every root ≤ 324, inside the search that found this grid.

## Another early A06 (smaller max root, larger LMS)

This is the grid that appears first if one sorts by largest root
rather than by LMS.  Group sums include 148,779; T = 434,721.

```
    4,225     83,521     55,225     ( 65  289  235)
   96,721     51,529        529     (311  227   23)
   42,025      7,921     93,025     (205   89  305)
```

## The other three primitives with max root ≤ 2,000

```
  687²  147²  589² / 491²  329²  483² / 357²  843²   49²
      LMS = 840,499,   T = 2,263,609

  482²  382²  937² / 967²  823²  178² / 298²  658²  857²
      LMS = 1,644,102, T = 4,156,536

 1015² 1081²  595² / 769²  133²  833² / 965² 1169²  505²
      LMS = 2,552,811, T = 6,408,561
```

Five primitives in all, in that root range.  The fifth is the first
with LMS above two million.
