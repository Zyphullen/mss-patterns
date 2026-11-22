# The p⁴ case (D = 9)

**Status.** Proved, computer-assisted.  Lean formalisation is planned.
This note rules out a primitive perfect 3×3 magic square of squares,
and a 4-diameter Match 6, whose centre is E = p⁴ for a prime
p ≡ 1 (mod 4).  It does not rule out every possible centre.

## Setup

A primitive perfect example, or a 4-diameter Match 6, needs four
usable representations of 2E² as a sum of two squares.  The smallest
centres that have exactly four are E = p q and E = p⁴, with p, q
distinct primes ≡ 1 (mod 4).  In that tight case every usable pair
has to be used as a diameter (middle row, middle column, both
diagonals).  The remaining test is whether the top row sums to 3E²,
i.e. A² + B² + C² = 3E².

Write p = u² + v² with u > v > 0, gcd(u, v) = 1, opposite parity —
the unique proper representation.  In the Gaussian integers,
π = u + v i, and elements of norm 2E² are (up to units)

    unit · (1+i) · π^k · π̄^{8−k},    k = 0, 1, …, 8.

The four units {1, −1, i, −i} only change signs and swap legs, so they
give the same two squares.  Conjugating (k ↦ 8−k) gives the same
unordered pair.  That leaves five unordered pairs.  The middle case
k = 4 is (1+i) E, the degenerate pair (E, E), which would repeat the
centre cell and is unusable.  Jacobi's formula confirms the count:
r₂(2p⁸) = 36 = 4·8 + 1·4.  So there are exactly four usable pairs,
coming from k = 0, 1, 2, 3.

## The row polynomial never vanishes

The row test uses any three of those four pairs as the top-row legs,
in any order, with either orientation: 4 × 3! × 2³ = 192 assignments.
In every case the polynomial A² + B² + C² − 3E² is not identically
zero (32 unique factorisations).  Applying all four units to each of
the three pairs (1,536 cases) produces no new polynomial.

Each of the 32 polynomials factors into a constant, the legs
u, v, u−v, u+v, and a product of homogeneous pieces (21 distinct
atoms, of degrees 2, 4, 6 and 12).  The linear factors vanish only if
p is even or a square, hence not a prime ≡ 1 (mod 4).  For every
remaining atom, the dehomogenisation in w = u/v is a univariate with
**no rational root**: every candidate given by the rational root
theorem was tested and failed.  A homogeneous polynomial with no
rational dehomogenised root cannot vanish at any integers u, v with
v ≠ 0.

Therefore A² + B² + C² never equals 3E², for any prime p ≡ 1 (mod 4)
and E = p⁴.

The argument does not use primitivity of the finished nine-cell grid,
only that p is a prime ≡ 1 (mod 4).  The identity already fails
before one asks whether the nine roots are coprime.  The degree-4, 6
and 12 factors do have real roots, so the obstruction is arithmetic,
not real-analytic.

**Computer assistance.**  Construction of the 192 polynomials,
factorisation over the integers, and the rational-root tests were
carried out by machine and independently rebuilt in a second script
(including an all-units check and a direct evaluation on p = 5 and on
492 primes p = u² + v² with u < 80, all residuals nonzero).  The
logical steps — the list of representations, the action of units, and
the rational root theorem — are ordinary algebra.

**What remains open on this side.**  Nothing, for E = p⁴.  Larger
shapes (p⁵, p²q, p q r, …) are not covered.
