# The centre rule: S = 3e

**Status.** Elementary.  Computer assistance is not required.  Lean
formalisation is planned.

Label the cells of a 3×3 grid in the usual way

```
  a  b  c
  d  e  f
  g  h  i
```

and write R₁ = a+b+c, R₂ = d+e+f, R₃ = g+h+i, C₁ = a+d+g, C₂ = b+e+h,
C₃ = c+f+i, D₁ = a+e+i, D₂ = c+e+g, and T = a+b+c+d+e+f+g+h+i for the
sum of all nine cells.  A direct expansion gives the 8-line identity

    R₂ + C₂ + D₁ + D₂  =  T + 3e.

(The left-hand side counts the four lines through the centre.  Each
corner is used once, each mid-side once, and the centre four times, so
the sum is T + 3e.)

Now suppose the grid is magic: all eight lines equal a common sum S.
Then T = R₁ + R₂ + R₃ = 3S, and the left-hand side above is 4S, so

    4S  =  3S + 3e,     hence     S  =  3e.

This holds for any 3×3 magic square, whether or not the cells are
squares.  When they are squares and the centre is E², one has
S = 3E² and T = 9E² = (3E)².  In particular the nine-cell total of a
perfect 3×3 magic square of squares would itself be a square, but it
would be the square of 3E, not a new constraint on E.

The same identity is what forces the “off” line in several of the
near-miss patterns: in a Match 7 the failing diagonal is identically
3e, and in the secret mid-column Match 6 the six matching lines are
identically 3e.
