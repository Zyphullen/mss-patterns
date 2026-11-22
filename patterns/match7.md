# Match 7

A *Match 7* is a semi-magic square of squares (all three rows and all
three columns equal to a common sum S) with one diagonal also equal
to S.  The remaining diagonal is then identically 3e, where e is the
centre cell.  That is a theorem, not an observation: the four lines
through the centre always sum to T + 3e, the six rows and columns
already give T = 3S, and one more diagonal equal to S forces the last
line to 3e.

The classical Lucas / quaternion family produces Match 7 grids whose
seven-line sum is itself a square.  A much rarer family has a
seven-line sum that is not a square.

## First Lucas type (square seven-line sum)

S = LMS = 21,609 = 147², T = 64,827.
The failing diagonal is 38,307 = 3e.

```
    5,476          4     16,129     ( 74    2  127)
    6,724     12,769      2,116     ( 82  113   46)
    9,409      8,836      3,364     ( 97   94   58)
```

This is the smallest in the catalogues used here, and the classical
first Lucas Match 7.  The same nine squares also admit a second
arrangement, not a dihedral image of this one, in which the *other*
diagonal is the one that matches.

## First non-square seven-line sum

S = LMS = 500,961,771, T = 1,502,885,313.
The failing diagonal is 248,921,643 = 3e.

```
 30,481,441    106,853,569    363,626,761     ( 5,521  10,337  19,069)
416,119,201     82,973,881      1,868,689     (20,399   9,109   1,367)
 54,361,129    311,134,321    135,466,321     ( 7,373  17,639  11,639)
```

This is the smaller of the only two non-square-sum Match 7 primitives
in those catalogues (the other has seven-line sum 551,144,881).
