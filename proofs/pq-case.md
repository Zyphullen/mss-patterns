# The p q case (D = 9)

**Status.** Proved, computer-assisted.  Lean formalisation is planned.
This note rules out a primitive perfect 3×3 magic square of squares,
and a 4-diameter Match 6, whose centre is E = p q for distinct primes
p, q ≡ 1 (mod 4).  Together with the p⁴ case, the tight D = 9 layer
is closed.

## Setup

The same row test as in the p⁴ note: four usable representations of
2E² must be assigned to the four diameters, and the top row must
equal 3E².  Write p = u² + v², q = r² + s² with the usual primitive
opposite-parity legs, π = u + v i, ρ = r + s i.  The four usable
elements of norm 2E² are

    (1+i) π² ρ²,    (1+i) π² ρ̄²,    (1+i) q π²,    (1+i) p ρ²,

coming from the nine exponent combinations with a leftover degenerate
pair (E, E) and conjugates identified, just as before.  There are
again 192 assignments of three of the four pairs to the top row, and
none of the 192 polynomials A² + B² + C² − 3E² is identically zero
(32 unique factorisations).

## 144 assignments fail elementarily

Twenty-four of the 32 unique polynomials factor completely into forms
that never vanish for distinct primes p, q ≡ 1 (mod 4) with standard
legs u > v > 0, r > s > 0 (144 of the 192 assignments).  The factors
are of the following kinds:

- u, v, u−v, u+v (and the same in r, s): p or q would be 0, a square,
  or even.
- u² − 3v², 3u² − v², u² − 4uv + v², u² + 4uv + v² (and the same in
  r, s): the corresponding ratio would be √3, 1/√3 or 2 ± √3, all
  irrational.
- ru = sv or rv = su: primitive legs force (r, s) to be (v, u) or
  (u, v), hence p = q.
- ru + sv = 0 or rv + su = 0, and r(u+v) + s(u−v) = 0 or
  r(u−v) + s(u+v) = 0: a sum of positive terms, never zero.
- r(u+v) = s(u−v): gcd(u−v, u+v) = 1 and gcd(r, s) = 1 force
  (r, s) = (u−v, u+v), hence q = 2p, which is even.
- r(u−v) = s(u+v): likewise (r, s) = (u+v, u−v) and q = 2p.

Those 144 assignments are therefore impossible for every distinct
1-mod-4 primes p, q.  This step is elementary.

## The remaining 48 assignments, and Cremona 80a1

The other eight unique polynomials (48 assignments) each contain one
of four irreducible bidegree-(4,4) atoms.  Writing

    F(t)  =  (t⁴ − 6t² + 1) / (t³ − t),
    G(t)  =  −(t²+1)² / (2t(t²−1)),

and w = u/v > 1, z = r/s > 1, a direct polynomial identity gives:
the four atoms vanish if and only if F(z) = ± G(w) or F(w) = ± G(z).
(The prefactor 2wz(w²−1)(z²−1) is nonzero for legal ratios.)

For t > 1 set Δ_t = t − 1/t > 0.  Then F(t) = Δ_t − 4/Δ_t and
G(t) = −Δ_t/2 − 2/Δ_t.  Both sign cases, after clearing a positive
denominator, become a quadratic in ε = w − 1/w whose discriminant is
4(δ⁴ − 12δ² + 16), where δ = z − 1/z (or the swap).  For a legal
prime pair the ratios are rational, so δ and ε are rational, and
δ⁴ − 12δ² + 16 must be the square of a rational.

Let k = δ² ∈ Q, k > 0, k ≠ 4.  The condition k² − 12k + 16 = m²
with m ∈ Q is (k−6)² − m² = 20, a difference of squares.  All
rational solutions are parametrized by t ∈ Q \ {0} as
k = 6 + (t + 20/t)/2.  The substitution t = 2s (a bijection on Q)
gives k = s + 5/s + 6 = (s+1)(s+5)/s.  But k = δ² must itself be a
square in Q, so (s+1)(s+5)/s is a square, or equivalently

    Y²  =  s(s+1)(s+5)  =  s³ + 6s² + 5s,    s, Y ∈ Q.

The change of variables s = x − 2 transforms this into the Weierstrass
model

    y²  =  x³ − 7x + 6.

**This is the elliptic curve Cremona 80a1** (conductor 80,
j = 148176/25, discriminant 6400).  It has rank 0 and torsion
(Z/2) × (Z/2).  Its only rational points are the point at infinity
and the three 2-torsion points (x, y) = (1, 0), (2, 0), (−3, 0),
which map back to s = −1, s = 0 and s = −5.  Each of those gives
k = 0, hence δ = 0, hence z = ±1, which is not a legal leg ratio.
The point at infinity gives an infinite k, not a finite ratio.
Therefore there is no rational δ ≠ 0 for which δ⁴ − 12δ² + 16 is a
square, and none of the four leftover equations can hold for legal
prime legs.

**Computer assistance.**  Construction and factorisation of the 192
polynomials, and the identity matching the four leftover atoms to
F ± G, were carried out by machine.  The rank and torsion of 80a1
are classical (Cremona's tables at conductor 80 are complete) and
were independently confirmed by PARI/GP: `ellidentify` returns 80a1,
`elltors` returns Z/2 × Z/2, `ellrank` (2-descent) returns lower
bound 0 and upper bound 0, and the analytic rank is 0.  As a
consistency check, the four leftover atoms were also evaluated on
every directed prime pair with E = p q ≤ 100,000,000 (6,136,110
pairs) and produced no zeros.

**What this proves.**  Every one of the 192 pair assignments is ruled
out for distinct primes p, q ≡ 1 (mod 4).  Together with the p⁴
theorem, the tight D = 9 layer is closed.

**What remains.**  Centres with a larger representation count: E with
at least three distinct primes ≡ 1 (mod 4), or mixed shapes such as
p²q, p⁵, and so on.  For those, four of the usable 2E²-pairs can be
chosen in more than one way, and the same row polynomial is no longer
forced to run through every available pair.
