# Proofs

These notes are **computer-assisted** where a calculation or a
standard table is used, and they are **pending a Lean formalisation**
except where a check is already recorded under `../lean/`.

A first Lean 4 development (core Lean only, no Mathlib, no `sorry`)
lives in [`../lean/`](../lean/README.md).  Run it with `cd lean && lake build`.
It covers the centre rule, the fact that `3 n²` is never a square,
the residue facts used for cells ≡ 1 (mod 24), and the
`d ≡ 0 (mod 24)` congruence once the cells are 1 (mod 24).

| Note | Status |
|------|--------|
| [S = 3 × centre](total-equals-3e.md) | Elementary.  **Checked in Lean:** `MssPatterns.Grid.magic_sum_eq_three_center` and `eight_line_identity`. |
| [E odd, primes ≡ 1 (mod 4)](E-odd-primes-1-mod-4.md) | Elementary, for a primitive perfect example / the target family.  Lean pending. |
| [Cells ≡ 1 (mod 24)](cells-1-mod-24.md) | Elementary, same setting.  **Residue facts checked in Lean** (squares modulo 3, 4 and 8; odd square ≡ 1 (mod 8); CRT to 24; odd root not divisible by 3 has square ≡ 1 (mod 24)).  The primitivity chase around the square is Lean pending. |
| [d ≡ 0 (mod 24)](d-0-mod-24.md) | Elementary, for every grid in the target family (E odd).  **Checked in Lean** under the hypothesis that A, B, D and e are each 1 (mod 24): `diag_offset_mod24`. |
| [The p⁴ case](p4-case.md) | **Computer-assisted, Lean pending.**  Not formalised in this repository. |
| [The p q case](pq-case.md) | **Computer-assisted, Lean pending.**  The leftover assignments reduce to Cremona 80a1; that argument is not formalised here. |

None of these notes claims that a perfect 3×3 magic square of squares
is impossible in general.  What they do close is the tightest layer of
centres (D = 9: E = p⁴ or E = p q).
