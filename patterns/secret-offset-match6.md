# Secret offset Match 6

Zyphullen's secret pattern: six lines share one sum S, and the two
leftover lines are equal-and-opposite about S, that is S ± d for a
single offset d.  In the mid-column form the six lines are the three
rows, the middle column and both diagonals.  Those six lines are
identically equal to 3e (e is the centre cell), and the two side
columns automatically sum to 2S, so they are S ± d once they are
unequal.

The centre itself need not be a square.  When it *is* a square this is
exactly the 4-diameter + both-rows Match 6 of the d = 0 search, and no
primitive example is known (none for E ≤ 177,689,525).

## Smallest 8-square primitive (and the first of the mid-column family)

S = LMS = 472,323 = 3e, T = 1,416,969, d = 41,520.
The side columns are 513,843 and 430,803 = 472,323 ± 41,520.
The centre 157,441 is **not** a square (397² = 157,609).
The eight roots 541, 49, 421, 289, 481, 371, 559, 149 are primitive
(gcd 1) and the nine cells are distinct.

```
  292,681      2,401    177,241     (541   49  421)
   83,521    157,441    231,361     (289   —   481)
  137,641    312,481     22,201     (371  559  149)
```

A complete search of this mid-column pair-pattern for S ≤ 472,323
found this example and no smaller primitive, 8-square or 9-square.

## A cousin: all nine squares, but a side column in the six

A related equal-and-opposite Match 6, with all nine cells squares,
appears earlier (LMS 131,811, T = 395,433).  Its six lines are the
three columns, one outer row and both diagonals — a side column
matches, not the middle one — and the two leftover rows are
131,811 ± 42,432.

```
    1,369     36,481     51,529     ( 37  191  227)
  108,241     58,081      7,921     (329  241   89)
   22,201     37,249     72,361     (149  193  269)
```

This is a different line set from the secret mid-column pattern, so it
is listed separately in the first-appearance table.
