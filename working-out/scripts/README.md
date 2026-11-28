# Hourglass Sage scripts

These are the Sage worksheets used in the PNQ-16 through PNQ-16i
sessions (27 Nov 2026), copied from the working `hpat/` directory.

They are research scripts, not a polished package.  Many expect to be
run from a Sage session in this folder, and some look for cached
`.sobj` files that were deliberately left out of this draft (the
largest were several megabytes).  Those caches can be rebuilt by the
scripts that created them (`buildD.sage`, `enum.sage`, `gram.sage`,
and so on).

Generated `.sage.py` files, `.out` logs and `.pkl` dumps were also
omitted.

Free tools only: Sage, with PARI / mwrank as Sage provides them.

A few of the more-cited scripts:

- `desc.sage`, `desc5.sage`, `loc.sage`, `allD.sage` — 2-descent that
  shuts the 6 sextics (PNQ-16e).
- `fam1.sage` … `fam8.sage` — the 18 genus-1 families (PNQ-16f).
- `sp1.sage`, `sp2.sage`, `sp3.sage` — whole-surface descent and the
  twist lemma (PNQ-16i).
