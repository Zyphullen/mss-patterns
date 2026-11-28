# Lean plan for the hourglass

The existing library in [`../../lean/`](../../lean/README.md) is **core
Lean 4** (toolchain 4.36.0), with no Mathlib and no `sorry`.  Formal
work here should stay in that style for as long as it can.

Lean can only check the parts that are actually proved.  Searches and
open questions stay out of the formal library.

## What could be formalised first

1. **3 never divides any x_j** (PNQ-16i, part (c)).  This is the one
   cheap elementary piece, and it is already in
   [`NotDiv3.lean`](NotDiv3.lean).  Check it with:

   ```bash
   lean working-out/lean/NotDiv3.lean
   ```

   from the repository root, using the same Lean 4.36.0 toolchain as
   `lean/lean-toolchain`.  The theorem is
   `MssPatterns.Hourglass.not_div3`.  There is no `sorry` and no
   Mathlib.  Later it can be imported into the main `MssPatterns`
   library if wanted.

2. **The rest of the twist lemma, still elementary.**  Part (a): the
   gcds g_k are pairwise coprime, odd, and built only from primes
   ≡ 1 (mod 4).  This is still core-arithmetic in flavour (mod 4 and
   mod 8 facts, Euclid), but it needs a little more number theory than
   (c).  Worth doing next, still without Mathlib if possible.

3. **Part (b) of the twist lemma**, the Gaussian factorisation
   x + i y = g · ε · (1+i) · α² in Z[i].  This wants Gaussian integers
   and unique factorisation, so Mathlib (or a small local development
   of Z[i]) becomes the honest next step, not a first step.

4. **The 6-sextic 2-descent (PNQ-16e).**  The shape is clear: 16
   square-class cases, 15 locally empty, and the d = 5 curve
   y² = 45w⁴ + 10w² + 45 of rank 0 with torsion of order 4.  Formalising
   this needs models of genus-1 curves, local points, and a rank-0
   computation.  That is a Mathlib-scale project, to be picked up after
   the elementary lemma is in place.

5. **Picard rank 20 of Y6.**  This is a computer-assisted lattice
   calculation (explicit curves, a 20×20 Gram matrix, an overlattice
   check).  Formalising it would mean checking that lattice arithmetic
   and the curve-class intersections, not rewriting the geometry from
   scratch.  Later than (4).

## What to leave until later (or not formalise yet)

- The family-wide rank lower bounds and the “Chabauty cannot close
  all 18 families at once” statements (PNQ-16g, 16h).  These are
  proved as obstruction maps, but they need elliptic surfaces and
  Silverman specialisation.
- Search bounds (hypotenuse 100,000; height searches).  These are
  evidence, not theorems.
- The still-open items: singular rational curves, degree > 8, isolated
  points, Bombieri–Lang, and the leftover 5-12-13 and 8-15-17 twists.

## How to run the small proof

Install Lean 4 with [elan](https://github.com/leanprover/elan) if you
do not already have it, then from the repository root:

```bash
# uses the Lean 4.36.0 toolchain already pinned in lean/lean-toolchain
lean working-out/lean/NotDiv3.lean
```

A successful run prints nothing and exits 0.  Do not add Mathlib to
this file.
