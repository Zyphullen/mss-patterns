# Magic Square of Squares: pattern atlas by Zyphullen

A 3×3 *magic square of squares* would have nine distinct perfect squares
arranged so that every row, every column and both main diagonals add to
the same number.  Nobody has found one, and nobody has proved that none
exist.  This atlas collects the near-miss *patterns* that *have* been
found — four-pairs (2+2+2+2), Twin Trios (3+3+2), Double Quads (4+4),
Hollow Frame (5+3), the secret equal-and-opposite Match 6 (6+1+1),
Full House (6+2), Match 7 (7+1), and the rows-and-columns = 3E² family —
together with the identities that any such square must obey, and the
centres that can already be ruled out.


## The 8-line identity

On any 3×3 grid (squares or not) the mid-row, mid-column and two
diagonals satisfy

    mid-row + mid-column + both diagonals  =  (sum of all nine cells) + 3 × (centre).

If all eight lines equal the same magic sum S, the left-hand side is
4S and the nine-cell total is 3S, so this collapses to the familiar
centre rule

    S  =  3 × (centre).

When the nine cells are squares and the centre is E², a perfect example
would have S = 3E² and total T = 9E² = (3E)².  See
[proofs/total-equals-3e.md](proofs/total-equals-3e.md).

## Pattern types

| Pattern | What it is | Notes |
|---------|------------|--------|
| [Four pairs](patterns/four-pairs.md) | The eight lines split into four pairs, four different pair-sums | 11 of 19 types are possible; 8 are blocked.  Smallest example of each found type is listed. |
| [Twin Trios (3+3+2)](patterns/twin-trios.md) | The eight lines split into groups of 3, 3 and 2, three different sums | Name by Zyphullen.  19 of 46 types possible.  Smallest at 714. |
| [Double Quads](patterns/double-quads.md) | The eight lines split into two groups of four, each group equal, the two group-sums different | Name by Zyphullen.  Of 9 split types, 6 are blocked by algebra and 3 are possible; only type A06 has square examples so far. |
| [Hollow Frame (5+3)](patterns/hollow-frame.md) | Five lines (2 rows, 2 columns, 1 diagonal) share one sum, the other three share another | Name by Zyphullen.  4 of 13 types possible.  Smallest at 418,854; centre is tiny because S1 + 3·centre = 2·S2. |
| [Secret offset Match 6](patterns/secret-offset-match6.md) | Six lines (three rows, mid-column, both diagonals) equal S = 3e; the two side columns are S ± d.  The centre need not be a square. | Smallest 8-square primitive at LMS 472,323.  No 9-square (square centre) example is known. |
| [Full House](patterns/full-house.md) | Six lines share one sum, the other two share a second sum (both diagonals in the six) | 54 primitive examples of any total in the catalogue used here; 3 of them have a square six-line sum.  Includes Zyphullen's formula grid F. |
| [Match 7](patterns/match7.md) | Semi-magic (six rows and columns equal) plus one diagonal; the failing diagonal is identically 3e | Lucas type first appears at 21,609 = 147²; a rarer non-square-sum type starts much later. |
| [Target family, rows+cols = 3E²](patterns/target-family-3E2.md) | All six rows and columns equal 3E²; the diagonals are 3E² ± d | Nine primitive examples with E ≤ 50,000,000.  A primitive perfect square would have to live in this family, with d = 0. |

Every grid in those pages is re-checked by `scripts/verify_all.py`.

## First appearance (by largest matching line sum)

LMS means the largest sum that is shared by a matching group of lines.
T is the sum of all nine cells.  All examples below are primitive
(gcd of the roots is 1; for the 8-square secret pattern, gcd of the
eight roots is 1).

| Type | First LMS | T | Roots (row-major) |
|------|-----------|---|-------------------|
| 4-pairs B17 | 411 | 1,084 | 1 17 11 / 19 2 3 / 7 9 13 |
| Twin Trios T19 | 714 | 1,791 | 19 1 17 / 7 11 16 / 4 23 13 |
| 4-pairs B04 | 789 | 1,644 | 8 13 16 / 14 2 17 / 23 4 11 |
| 4-pairs B03 | 1,086 | 2,157 | 10 5 26 / 25 7 2 / 19 14 11 |
| 4-pairs B18 | 1,379 | 3,004 | 1 2 21 / 33 9 3 / 17 19 27 |
| 4-pairs B00 | 2,442 | 5,799 | 5 8 41 / 29 23 20 / 7 43 19 |
| 4-pairs B08 | 3,297 | 7,989 | 5 35 38 / 46 1 22 / 34 13 37 |
| 4-pairs B09 | 4,515 | 9,825 | 5 31 47 / 53 25 1 / 41 17 35 |
| 4-pairs B07 | 5,715 | 12,609 | 11 47 13 / 55 37 1 / 31 23 65 |
| 4-pairs B11 | 7,059 | 12,489 | 11 31 65 / 35 25 5 / 47 17 53 |
| Match 7, Lucas, square 7-line sum | 21,609 = 147² | 64,827 | 74 2 127 / 82 113 46 / 97 94 58 |
| Full House, any total | 33,702 | 87,576 | 38 142 73 / 103 82 98 / 122 7 137 |
| Double Quads A06 | 105,414 | 274,629 | 46 103 226 / 313 86 7 / 73 214 233 |
| Match 6, 9 squares, side-column offsets | 131,811 | 395,433 | 37 191 227 / 329 241 89 / 149 193 269 |
| 4-pairs B06 | 217,923 | 443,049 | 11 191 371 / 329 241 89 / 149 1 269 |
| Hollow Frame F04 | 418,854 | 1,047,429 | 407 313 394 / 446 14 103 / 233 334 503 |
| Secret Match 6, 8 squares | 472,323 | 1,416,969 | 541 49 421 / 289 [centre 157,441, not a square] 481 / 371 559 149 |
| Full House, square six-line sum | 613,089 = 783² | 1,823,064 | 290 485 542 / 635 458 10 / 331 410 565 |
| Target family (E = 1105) | 3,663,075 | 10,989,225 = (3×1105)² | 493 595 1751 / 1555 1105 155 / 1001 1445 757 |
| Match 7, 7-line sum not a square | 500,961,771 | 1,502,885,313 | 5521 10337 19069 / 20399 9109 1367 / 7373 17639 11639 |

Not yet appeared: Double Quads A05 and A08 (no example with max root ≤ 3,000); 4-pairs B01 (none with max root ≤ 1,000); a perfect magic square of squares (none with centre E ≤ 177,689,525).

## Status of proofs

These write-ups are **computer-assisted**.  A first Lean 4 check of the
elementary identities (centre rule, `3 n²` is never a square, residue
facts for 24, and `d ≡ 0 (mod 24)` given those residues) lives in
[`lean/`](lean/README.md) and is built with `cd lean && lake build`.
The D = 9 arguments (p⁴ and p q / 80a1) are computer-assisted, Lean
pending.

- Elementary, and not in doubt: [S = 3 × centre](proofs/total-equals-3e.md) on any 3×3 magic square.
- For a *primitive* perfect example (or any primitive member of the target family): [E is odd and every prime factor of E is ≡ 1 (mod 4)](proofs/E-odd-primes-1-mod-4.md); [every cell is ≡ 1 (mod 24)](proofs/cells-1-mod-24.md); the diagonal offset satisfies [d ≡ 0 (mod 24)](proofs/d-0-mod-24.md).
- The tight D = 9 layer is **closed**: there is no primitive perfect magic square of squares, and no 4-diameter Match 6, whose centre is E = p⁴ or E = p q for distinct primes p, q ≡ 1 (mod 4).  See [the p⁴ case](proofs/p4-case.md) and [the p q case](proofs/pq-case.md) (the leftover p q assignments reduce to the rank-0 elliptic curve Cremona 80a1).  A primitive perfect example, if one exists, would need a richer centre (at least three distinct primes ≡ 1 (mod 4), or a mixed shape such as p²q or p⁵).

## Search bounds

- **PrimePairsFast**, by Zyphullen: searched every target sum up to S = 830,372,857,216,587,243 (≈ 8.3 × 10¹⁷; counter 2,393,912,661) with no perfect square found.  The program itself (`scripts/PrimePairsFast.cs`) is written to go up to the 64-bit ceiling S ≈ 6.9 × 10¹⁸ (centre up to 1,518,500,249).
- **Target family** (`scripts/target_family.c`): exhaustive for primitive members with E ≤ 50,000,000 — nine grids, none with d = 0.
- **Dedicated d = 0 search** (`scripts/mss_d0.c`): no primitive perfect example, and no 4-diameter Match 6, for E ≤ 177,689,525.  If one exists beyond that bound, its line sum is S = 3E² > 94,720,701,884,176,875 and its nine-cell total is T = 9E² > 284,162,105,652,530,625.

These are bounds, not a proof that no perfect example exists at all.

## How to verify

```bash
python3 scripts/verify_all.py
```

The searchers in `scripts/` are optional C / C# / Python programs used
to find or extend the lists.  This repository is a local working copy;
it is not a published release.

## Hourglass working-out

A working-out log of the hourglass approach — still open — lives in
[`working-out/`](working-out/README.md).

## Licence and credit

Documentation is [CC BY 4.0](LICENSE); source code is [MIT](LICENSE).
Copyright (c) 2026 Zyphullen.  Please credit **Zyphullen**.
