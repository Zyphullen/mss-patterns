# Full House

Six of the eight lines share one sum S₆, and the other two lines share
a second sum S₂ ≠ S₆.  In the classical catalogues both diagonals sit
in the six, and the two leftovers are a row and a column that meet at
a corner.  On this pattern the leftovers are identically

    S₂  =  2 S₆ − 3e

where e is the centre cell.  Setting the gap to zero (S₂ = S₆) forces
S₆ = 3e and is the perfect-square case.

The catalogue used here has **54 primitive examples of any total**, and
**3 primitive examples whose six-line sum is itself a square**
(613,089, 651,249 and 1,172,889).  “Primitive” means the gcd of the
nine roots is 1, and the nine cells are distinct positive squares.
LMS, the sort key in the atlas, is max(S₆, S₂).  That is why the
smallest Full House is listed at 33,702 even though its six-line sum
(the number often written on a sheet) is 26,937.

All grids below are whole numbers, with roots in parentheses, and are
re-checked by `scripts/verify_all.py`.

## Formula grid F (by Zyphullen)

Parameters a, u, v₁, v₂.  The nine cells are

```
  a + u             a + 2u + v₁ + v₂     a + v₁
  a + v₁ + v₂       a + u + v₂           a + 2u
  a + 2u + v₂       a                    a + u + v₁ + v₂
```

For every value of the parameters, six lines (the middle and bottom
rows, the first two columns, and both diagonals) equal

    S₆  =  3a + 3u + v₁ + 2v₂

and the remaining two lines (the top row and the right column) equal

    S₂  =  3a + 3u + 2v₁ + v₂.

The gap is S₂ − S₆ = v₁ − v₂.  It vanishes if and only if v₁ = v₂,
which is the perfect case.  This identity is purely algebraic — the
cells need not be squares — and is checked symbolically in
`verify_all.py`.

Taking a = 100, u = 84,000, v₁ = 109,461, v₂ = 125,664 (the worked
example on the formula sheet) places the 613,089 square-sum Full House:

```
   84,100    403,225    109,561     (290  635  331)
  235,225    209,764    168,100     (485  458  410)
  293,764        100    319,225     (542   10  565)
```

S₆ = 613,089 = 783², S₂ = 596,886, T = 1,823,064.  This is a dihedral
image of the root grid 290 485 542 / 635 458 10 / 331 410 565 below.

## Smallest of any total

S₆ = 26,937, S₂ = LMS = 33,702, T = 87,576.

```
    1,444     20,164      5,329     ( 38  142   73)
   10,609      6,724      9,604     (103   82   98)
   14,884         49     18,769     (122    7  137)
```

The six lines are both diagonals, the first two rows and the first two
columns; the leftovers are the bottom row and the right column.

## The three square-sum types

### 613,089 = 783²  (also the first by LMS among square-sum examples)

S₆ = LMS = 613,089, S₂ = 596,886, T = 1,823,064.

```
   84,100    235,225    293,764     (290  485  542)
  403,225    209,764        100     (635  458   10)
  109,561    168,100    319,225     (331  410  565)
```

### 651,249 = 807²

S₆ = 651,249, S₂ = LMS = 864,726, T = 2,167,224.

```
   13,924    504,100    133,225     (118  710  365)
  265,225    145,924    240,100     (515  382  490)
  372,100      1,225    491,401     (610   35  701)
```

Here the leftover pair is larger than the six-line sum, so LMS is
864,726, not 651,249.

### 1,172,889 = 1,083²

S₆ = LMS = 1,172,889, T = 2,761,944.

```
  515,524    508,369    148,996     (718  713  386)
  276,676    643,204    253,009     (526  802  503)
  380,689     21,316     14,161     (617  146  119)
```

These three are the only primitive square-sum Full Houses found by
`SquareFullHouseFinder` out to a six-line sum of one billion.
