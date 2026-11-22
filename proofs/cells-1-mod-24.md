# Every cell is ≡ 1 (mod 24)

**Status.** Elementary, for any *primitive* member of the target
family — including a primitive perfect 3×3 magic square of squares.
Lean formalisation is planned.  The same congruence is classical for
primitive magic squares of squares more generally; the argument below
is written in the setting of this atlas (six rows and columns already
equal to 3E², E odd and not divisible by 3).

Let the nine cells be squares, the centre E², and the common row and
column sum S = 3E².

**All nine cells are odd.**  E is odd, so E² ≡ 1 (mod 4) and
S = 3E² ≡ 3 (mod 4).  Squares modulo 4 are 0 or 1, and the only way
to add three of them to 3 (mod 4) is 1+1+1.  So every line consists
of three odd squares, and every cell is odd.  Odd squares are
≡ 1 (mod 8), so every cell is ≡ 1 (mod 8).

**No cell is divisible by 3.**  E is not divisible by 3, because
3 ≡ 3 (mod 4) is excluded as a prime factor of E.  Hence E² ≡ 1
(mod 3) and S = 3E² ≡ 0 (mod 3).  Squares modulo 3 are 0 or 1, and
three of them sum to 0 (mod 3) only if they are all 0 or all 1.  If
any cell were 0 (mod 3), the other two cells on each line through it
would also be 0 (mod 3).  Chasing those lines around the square would
make all nine cells 0 (mod 3), so 3 would divide every root,
contradicting primitivity.  Therefore no cell is 0 (mod 3), and every
cell is ≡ 1 (mod 3).

**Combine.**  A number that is ≡ 1 (mod 8) and ≡ 1 (mod 3) is
≡ 1 (mod 24).  So every cell of a primitive grid in this family is
≡ 1 (mod 24).
