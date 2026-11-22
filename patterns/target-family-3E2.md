# Target family: rows and columns equal 3E²

A primitive perfect 3×3 magic square of squares must have centre E²
with E odd and every prime factor of E congruent to 1 (mod 4)
(see the proofs).  All six rows and columns then equal S = 3E², and
the nine-cell total is T = 9E² = (3E)².  The two diagonals are
3E² ± d; a perfect example is exactly the case d = 0.

The family of *semi-magic* squares of squares with this line sum (d
not necessarily 0) can be searched exhaustively on the legal centres.
`target_family.c` found **nine primitive grids** with E ≤ 50,000,000,
and none of them has d = 0.  The later dedicated search `mss_d0.c`
extended the perfect / 4-diameter check to E ≤ 177,689,525 and still
found none.

All nine are listed below in the hunt's canonical dihedral form,
re-checked by `verify_all.py`.  T is the nine-cell total 9E²; the
common row and column sum is 3E² = T/3.

## The nine primitive grids

### E = 1,105 = 5 × 13 × 17

d = 1,625,952 (44.3876% of 3E²).  T = 10,989,225.  Line sum 3E² = 3,663,075.
The familiar 493 / 595 / 1751 square, reflected, is the same grid.

```
     1751      595      493
      155     1105     1555
      757     1445     1001
```

### E = 160,225 = 5² × 13 × 17 × 29

d = 32,642,904,984 (42.3845% of 3E²).  T = 231,048,455,625.  Line sum 77,016,151,875.
This is not a scaled copy of the 1,105 grid (gcd of the roots is 1).

```
   188525   194735    59605
   162253   160225   158171
   123079   115855   220103
```

### E = 218,725 = 5² × 13 × 673

d = 79,461,658,944 (55.3655% of 3E²).  T = 430,565,630,625.  Line sum 143,521,876,875.

```
    84775    54275   365225
   307541   218725    33163
   204337   304525    95041
```

### E = 246,857 = 13 × 17 × 1,117

d = 12,266,444,040 (6.7098% of 3E²).  T = 548,445,406,041.  Line sum 182,815,135,347.
The closest of the nine, by a long way.

```
   309253   169637   241663
   106937   246857   332327
   275213   305123   118207
```

### E = 624,325 = 5² × 13 × 17 × 113

d = 656,552,625,288 (56.1470% of 3E²).  T = 3,508,035,350,625.  Line sum 1,169,345,116,875.

```
   654887   829985   227141
   817955   624325   332435
   267241   301145  1003613
```

### E = 1,265,125 = 5³ × 29 × 349

d = 2,985,578,528,856 (62.1785% of 3E²).  T = 14,404,871,390,625.  Line sum 4,801,623,796,875.

```
  1234435  1783825   309455
  1777091  1265125   207437
   346037   138025  2159359
```

### E = 2,158,325 = 5² × 13 × 29 × 229

d = 2,609,662,531,176 (18.6737% of 3E²).  T = 41,925,301,250,625.  Line sum 13,975,100,416,875.
Second closest.

```
  1225225  2950207  1941701
  2077915  2158325  2235845
  2855905   782951  2281643
```

### E = 5,587,685 = 5 × 41 × 97 × 281

d = 40,966,853,085,624 (43.7369% of 3E²).  T = 281,000,012,933,025.  Line sum 93,666,670,977,675.

```
  5504543  6555449  4515835
  7891885  5587685   403235
  1041551  4412543  8550515
```

### E = 16,647,845 = 5 × 17² × 41 × 281

d = 272,450,090,090,664 (32.7680% of 3E²).  T = 2,494,356,688,296,225.  Line sum 831,452,229,432,075.

```
 23973383  4206395 15460769
 14625769 16647845 18449617
  6543395 23164795 15875405
```

There is no trend toward d = 0 as E grows.  All nine have enough
representations of 2E², in principle, to be perfect; none is.
The closest, E = 246,857, still misses by about 6.7% of the line sum.
