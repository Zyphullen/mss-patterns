# Lean 4 formalisation

Elementary facts from the pattern atlas, formalised in **core Lean 4**
(`omega` and `decide` only).  There is no Mathlib dependency, so a
build does not need a large download.

The D = 9 arguments (the p⁴ factorisation and the p q reduction to
Cremona 80a1) are **not** formalised here.  They remain
computer-assisted, with Lean pending; see `../proofs/README.md`.

## How to run

Install Lean 4 with [elan](https://github.com/leanprover/elan) if you
do not already have it, then from this directory:

```bash
# optional, if elan is not yet on your PATH
# curl https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh -sSf | sh -s -- -y

cd lean
lake build
```

The `lean-toolchain` file pins **Lean 4.36.0**.  `lake` will install
that toolchain if needed.  You can also check a single file with
`lean MssPatterns/CenterRule.lean` after the imports are available
(prefer `lake build` for the whole library).

Every declaration in this folder is complete: there is no `sorry`.

## What compiles

| File | Theorems |
|------|----------|
| `MssPatterns/CenterRule.lean` | `Grid.eight_line_identity` — mid-row + mid-column + both diagonals = total + 3 × centre.  `Grid.magic_sum_eq_three_center` — if all eight lines equal `S`, then `S = 3 × centre`.  Both are linear and closed by `omega`. |
| `MssPatterns/ThreeMulSquare.lean` | `three_mul_sq_not_sq` / `three_mul_pow_two_not_sq` — for `n > 0`, `3 n²` is never a perfect square (infinite descent, using squares modulo 3). |
| `MssPatterns/Residues.lean` | Squares modulo 3, 4 and 8; an odd square is 1 modulo 8; three squares summing to 3 modulo 4 are all odd; three residues in `{0,1}` summing to 0 modulo 3 are all 0 or all 1; Chinese remainder `1 (mod 8)` and `1 (mod 3)` imply `1 (mod 24)`; an odd root not divisible by 3 has square `1 (mod 24)`; the diagonal offset `2A+B+D−4e` is `0 (mod 24)` once `A,B,D,e` are each `1 (mod 24)`. |

## What is skipped

- Mathlib (not required; the toolchain is core Lean only).
- The full “every cell of a primitive target-family grid is 1 modulo 24” *narrative* (that E is odd, that 3 does not divide E, and the primitivity chase around the square).  The residue facts that argument uses, and the combination “odd and not divisible by 3 ⇒ square is 1 modulo 24”, are formalised.
- The p⁴ and p q / 80a1 proofs.  Those stay computer-assisted, Lean pending.
