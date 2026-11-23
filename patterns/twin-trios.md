# Twin Trios (3+3+2)

Name by Zyphullen.  The eight lines split into three groups of sizes
3, 3 and 2, each group sharing its own sum, with three different sums.

Algebra (row total = column total): 46 split types up to symmetry
(280 splits).  27 types are blocked because two group sums are forced
equal; 19 types are possible (13 with 4 free parameters, 6 with 5).

## Smallest example (primitive, type T19)

Largest matching line sum 714.  Any smaller example would have all
roots ≤ 26, and that range was searched completely.

```
   361      1    289     (19   1  17)
    49    121    256     ( 7  11  16)
    16    529    169     ( 4  23  13)
```

- 651: top row, middle column, main diagonal
- 426: middle row, left column, other diagonal
- 714: bottom row, right column

It appears just after the first four-pairs grid (411).  Next types: T17
at 1,769 and T18 at 1,875.  Still empty with roots ≤ 1,500: T04, T05,
T08, T12, T13 (not a proof of absence).
