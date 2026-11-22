# Four pairs

The eight lines are split into four pairs; each pair shares a sum, and
the four pair-sums are all different.  There are 105 perfect matchings
of eight lines, which fall into **19 types** B00–B18 under the dihedral
group.

- **Blocked** (8 types): B02, B05, B10, B12, B13, B14, B15, B16.
  Algebra forces two of the pair-sums to be equal, so the pattern
  cannot appear in this strict form.
- **Possible** (11 types): B00, B01, B03, B04, B06, B07, B08, B09,
  B11 (dimension 5) and B17, B18 (dimension 6).

B01 has no primitive square example with max root ≤ 1,000 (any
example would have LMS ≥ 1,002,018).  The other ten types do occur.
A few of them force two lines to equal 3e and still appear often
(B07 and B09 are the clear examples): rarity is not a monotone
function of how many lines are tied to the centre.

Below is the smallest primitive example of each type that has one,
sorted by LMS.  Pair-sums and T were re-checked by `verify_all.py`.
Cells are written as whole squares, with roots in parentheses.

### B17 — LMS 411, T = 1,084

Each column matches the row in the same place, and D1 = D2.
Pair-sums 174, 299, 374, 411.

```
        1        289        121     ( 1  17  11)
      361          4          9     (19   2   3)
       49         81        169     ( 7   9  13)
```

### B04 — LMS 789, T = 1,644

Pair-sums 189, 489, 666, 789.

```
       64        169        256     ( 8  13  16)
      196          4        289     (14   2  17)
      529         16        121     (23   4  11)
```

### B03 — LMS 1,086, T = 2,157

Pair-sums 270, 678, 801, 1,086.

```
      100         25        676     (10   5  26)
      625         49          4     (25   7   2)
      361        196        121     (19  14  11)
```

### B18 — LMS 1,379, T = 3,004

Columns match rows with the two side rows swapped, and D1 = D2.
Pair-sums 446, 811, 1,179, 1,379.

```
        1          4        441     ( 1   2  21)
    1,089         81          9     (33   9   3)
      289        361        729     (17  19  27)
```

### B00 — LMS 2,442, T = 5,799

Pair-sums 915, 1,770, 2,259, 2,442.  The four pair-sums add to T + 3e.

```
       25         64      1,681     ( 5   8  41)
      841        529        400     (29  23  20)
       49      1,849        361     ( 7  43  19)
```

### B08 — LMS 3,297, T = 7,989

Pair-sums 1,395, 2,601, 2,694, 3,297.

```
       25      1,225      1,444     ( 5  35  38)
    2,116          1        484     (46   1  22)
    1,156        169      1,369     (34  13  37)
```

### B09 — LMS 4,515, T = 9,825

Pair-sums 1,875, 3,195, 3,435, 4,515.  Identically D1 = R2 = 3e.

```
       25        961      2,209     ( 5  31  47)
    2,809        625          1     (53  25   1)
    1,681        289      1,225     (41  17  35)
```

### B07 — LMS 5,715, T = 12,609

Pair-sums 2,499, 4,107, 4,395, 5,715.  Identically C1 = C2 = 3e.

```
      121      2,209        169     (11  47  13)
    3,025      1,369          1     (55  37   1)
      961        529      4,225     (31  23  65)
```

### B11 — LMS 7,059, T = 12,489

Pair-sums 1,875, 3,555, 5,307, 7,059.  Identically C2 = R2 = 3e.

```
      121        961      4,225     (11  31  65)
    1,225        625         25     (35  25   5)
    2,209        289      2,809     (47  17  53)
```

### B06 — LMS 217,923, T = 443,049

Pair-sums 94,563, 130,563, 174,243, 217,923.  Identically C1 = C2 = 3e.
First appears much later than B07, which has the same 3e-tie.

```
      121     36,481    137,641     ( 11  191  371)
  108,241     58,081      7,921     (329  241   89)
   22,201          1     72,361     (149    1  269)
```

### B01 — not yet found

Algebraically possible (dimension 5).  No primitive example with max
root ≤ 1,000.
