# Hollow Frame (5+3)

Name by Zyphullen.  Five lines share one sum S1 and the other three
share a second sum S2.

Algebra: 13 split types up to symmetry (56 splits).  9 types are
blocked: all 3 rows, all 3 columns, or 2 rows + 1 column + both
diagonals in the five forces S1 = S2.  The 4 possible types are all
2 rows + 2 columns + 1 diagonal, with total T = 2·S1 + S2.

## Smallest example (primitive, type F04)

The five are the four outer sides plus one diagonal; the three are the
middle row, middle column and other diagonal.  Here it is always true
that S1 + 3·centre = 2·S2, so the centre is pushed towards zero.
Searched completely to roots ≤ 647 below this sum.

```
   165649    97969   155236     (407  313  394)
   198916      196    10609     (446   14  103)
    54289   111556   253009     (233  334  503)
```

- 418,854: top row, bottom row, left column, right column, main diagonal
- 209,721: middle row, middle column, other diagonal
- check: 418,854 + 3 × 196 = 2 × 209,721

Other types: F01 and F03 first appear at 541,875; F02 is still empty
with free roots ≤ 1,500 (any example has LMS ≥ 2,253,006).
