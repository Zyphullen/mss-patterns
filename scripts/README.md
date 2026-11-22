# Scripts

- `verify_all.py` — re-checks every grid listed in the atlas, and the
  algebraic identity for Zyphullen's formula grid F.  Run:
  `python3 scripts/verify_all.py`
- `match44.c`, `match44.py` — algebra and search for Double Quads (4+4)
  and four-pair partitions of the eight lines.
- `target_family.c` — exhaustive search for primitive semi-magic squares
  of squares with line sum 3E², E odd and only prime factors ≡ 1 (mod 4).
- `mss_d0.c` — dedicated search for d = 0 (a perfect square) and for the
  4-diameter Match 6, on the same centres.
- `PrimePairsFast.cs` — Zyphullen's pair-list searcher (C#).
- `SquareFullHouseFinder.cs` — searcher for Full House grids whose
  six-line sum is itself a square.

Compile the C searchers with something like
`gcc -O3 -march=native -fopenmp -o target_family target_family.c -lm`.
