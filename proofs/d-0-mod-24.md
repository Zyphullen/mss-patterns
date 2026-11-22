# The diagonal offset satisfies d ≡ 0 (mod 24)

**Status.** Elementary, for every grid in the target family with E
odd (in particular, for every primitive member).  Lean formalisation
is planned.

Write the cells as

```
  A  B  C
  D  e  F
  G  H  I
```

with e = E², B + H = D + F = 2e, and A, C, G, I squares.  Then
I = A + B + D − 2e, and the diagonal offset is

    d  =  |A + I − 2e|  =  |2A + B + D − 4e|.

Equivalently, d = 0 if and only if F + H = 2A, i.e. the right mid-cell,
the top-left corner and the bottom mid-cell themselves form a
three-term arithmetic progression of squares.

**Modulo 8.**  Odd squares are 1 (mod 8), so 2A ≡ 2, B + D ≡ 2 and
4e ≡ 4 (mod 8), hence d ≡ 2 + 2 − 4 ≡ 0 (mod 8).

**Modulo 3.**  E is not divisible by 3 (3 ≡ 3 (mod 4)), so e ≡ 1
(mod 3).  The mid-side pairs sum to 2e ≡ 2 (mod 3), and squares
modulo 3 are 0 or 1, so each mid-side square is 1 (mod 3).  The top
corners sum to 3e − B ≡ 2 (mod 3), so each of them is 1 (mod 3) as
well.  Then

    d  ≡  2A + B + D − 4e  ≡  2 + 1 + 1 − 1  ≡  0  (mod 3),

since 4e ≡ 4 · 1 ≡ 1 (mod 3).

**Combine.**  d ≡ 0 (mod 8) and d ≡ 0 (mod 3), so d ≡ 0 (mod 24).

This does *not* rule out d = 0.  In fact d ≡ 0 or 8 (mod 16) both
occur among the nine known primitive grids, and d = 0 is locally
soluble modulo every modulus that was tested, including high powers
of 2 and 3.  The constraint is a congruence that a perfect example
would have to satisfy, and does satisfy, not an obstruction to one.
