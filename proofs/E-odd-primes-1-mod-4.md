# E is odd, and every prime factor is ≡ 1 (mod 4)

**Status.** Elementary, for any *primitive* member of the target
family — including a primitive perfect 3×3 magic square of squares.
Lean formalisation is planned.

Write the centre as e = E², and assume the six rows and columns equal
3E² (the target family; a perfect example is the subcase in which the
diagonals equal 3E² as well).  The four mid-side cells then come in
opposite pairs summing to 2E²:

    b + h  =  d + f  =  2E².

So each of those four cells is a square in a representation of 2E² as
a sum of two squares.  The four corners are likewise squares, and a
primitive grid means that the gcd of the nine roots is 1.

**No prime q ≡ 3 (mod 4) can divide E.**  Suppose q^k is the exact
power of such a prime dividing E.  The two top corners a, c satisfy
a + c = 3E² − b = E² + h, so a + c ≡ 0 (mod q^{2k}) after rearranging
as a + c = E² + h, and more directly A² + C² = E² + H² where A, C, H
are the roots.  Then q^{2k} divides A² + C².  If q does not divide A,
then (C/A)² ≡ −1 (mod q).  But −1 is not a quadratic residue modulo a
prime q ≡ 3 (mod 4).  So q divides both A and C.  Dividing out q and
repeating shows that q^k divides both top corners, and the same
argument applies to the bottom (or left/right) corners.  Thus q^k
divides all nine roots, and the grid is not primitive.

**E cannot be even.**  If E is even then 2E² ≡ 0 (mod 8).  The only
squares that sum to 0 (mod 8) are both even, so all four mid-side
roots are even.  Each opposite corner-pair sums to E² plus a mid-side
square, which is 0 (mod 4).  Two odd squares sum to 2 (mod 4), so the
corners are even as well.  All nine roots are even, and the grid is
not primitive.

Therefore, in any primitive example, E is odd and every prime factor
of E is congruent to 1 (mod 4).  This is exactly the set of centres
that the searches `target_family.c` and `mss_d0.c` enumerate.

**How many representations are needed.**  If E = ∏ pᵢ^{aᵢ} with each
pᵢ ≡ 1 (mod 4), then 2E² has D = ∏(2aᵢ+1) odd divisors, all ≡ 1 (mod 4).
The number of unordered positive representations 2E² = x² + y² is
(D+1)/2, including the useless pair (E, E).  So there are (D−1)/2
usable pairs.  A perfect example, or a 4-diameter Match 6, needs at
least four usable pairs, hence D ≥ 9.  The tightest such centres are
E = p q and E = p⁴, which are the subject of the D = 9 proofs.
