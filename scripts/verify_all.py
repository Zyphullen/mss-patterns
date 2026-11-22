#!/usr/bin/env python3
"""Re-verify every grid listed in the pattern atlas.

Exit 0 if every check passes.  Run from anywhere:
    python3 scripts/verify_all.py
"""
from __future__ import annotations
from math import isqrt, gcd
from functools import reduce
from collections import defaultdict

LINE = {
    "R1": (0, 1, 2), "R2": (3, 4, 5), "R3": (6, 7, 8),
    "C1": (0, 3, 6), "C2": (1, 4, 7), "C3": (2, 5, 8),
    "D1": (0, 4, 8), "D2": (2, 4, 6),
}
LINE_NAMES = list(LINE)

class Fail(Exception):
    pass

def cells_of(roots):
    return tuple(r * r for r in roots)

def sums(cells):
    return {n: cells[i] + cells[j] + cells[k] for n, (i, j, k) in LINE.items()}

def gcds(ints):
    return reduce(gcd, ints)

def is_square(n):
    if n < 0:
        return False
    r = isqrt(n)
    return r * r == n

def groups(s):
    g = defaultdict(list)
    for n, v in s.items():
        g[v].append(n)
    return {v: sorted(ns) for v, ns in g.items()}

def check_nine(roots, allow_centre_nonsquare=False):
    if len(roots) != 9:
        raise Fail(f"expected 9 entries, got {len(roots)}")
    if min(roots) <= 0 and not allow_centre_nonsquare:
        raise Fail(f"non-positive root {roots}")
    cells = []
    square_roots = []
    for i, r in enumerate(roots):
        if allow_centre_nonsquare and i == 4:
            # centre given as the cell value itself
            cells.append(r)
            continue
        if r <= 0:
            raise Fail(f"non-positive root {r}")
        cells.append(r * r)
        square_roots.append(r)
    cells = tuple(cells)
    if len(set(cells)) != 9:
        raise Fail(f"cells not all distinct: {cells}")
    if allow_centre_nonsquare:
        if is_square(cells[4]):
            raise Fail(f"secret centre {cells[4]} was unexpectedly a square")
        if gcds(square_roots) != 1:
            raise Fail("8-square pattern not primitive")
    else:
        if gcds(roots) != 1:
            raise Fail(f"not primitive, gcd={gcds(roots)}")
        for c in cells:
            if not is_square(c):
                raise Fail(f"{c} is not a square")
    return cells, sums(cells)

def lms_from(s, min_group=2):
    g = groups(s)
    matching = [v for v, ns in g.items() if len(ns) >= min_group]
    if not matching:
        raise Fail("no matching line-sum")
    return max(matching)

def T_of(cells):
    return sum(cells)

# ---------------------------------------------------------------------------
# Listed grids.  roots are row-major.  For the 8-square secret pattern the
# centre slot is the raw cell value (not a root).
# ---------------------------------------------------------------------------

GRIDS = []

def add(name, kind, roots, expect):
    GRIDS.append((name, kind, roots, expect))

# Full House
add("FH any-total, first LMS 33702", "full_house",
    (38, 142, 73, 103, 82, 98, 122, 7, 137),
    dict(lms=33702, T=87576, s6=26937, s2=33702))
add("FH square-sum 613089", "full_house",
    (290, 485, 542, 635, 458, 10, 331, 410, 565),
    dict(lms=613089, T=1823064, s6=613089, s2=596886))
add("FH square-sum 651249", "full_house",
    (118, 710, 365, 515, 382, 490, 610, 35, 701),
    dict(lms=864726, T=2167224, s6=651249, s2=864726))
add("FH square-sum 1172889", "full_house",
    (718, 713, 386, 526, 802, 503, 617, 146, 119),
    dict(lms=1172889, T=None, s6=1172889))
# formula-F reconstruction of the 613089 example (a=100, u=84000, v1=109461, v2=125664)
add("FH formula-F placement of the 613089 example", "full_house",
    (290, 635, 331, 485, 458, 410, 542, 10, 565),
    dict(lms=613089, s6=613089))

# Secret 8-square
add("Secret match-6, 8 squares, LMS 472323", "secret8",
    (541, 49, 421, 289, 157441, 481, 371, 559, 149),
    dict(lms=472323, T=1416969, offset=41520, centre_cell=157441))

# Related 9-square side-column opposite-offset (listed in the atlas as a cousin)
add("M6 side-column, all 9 squares, LMS 131811", "m6side",
    (37, 191, 227, 329, 241, 89, 149, 193, 269),
    dict(lms=131811, T=395433))

# Double Quads A06 (five primitives with max root <= 2000)
add("A06 first by LMS (46-103-226)", "a06",
    (46, 103, 226, 313, 86, 7, 73, 214, 233),
    dict(lms=105414, T=274629, s_lo=63801, s_hi=105414))
add("A06 65-289-235", "a06",
    (65, 289, 235, 311, 227, 23, 205, 89, 305),
    dict(lms=148779, T=None))
add("A06 687-147-589", "a06",
    (687, 147, 589, 491, 329, 483, 357, 843, 49),
    dict(lms=None, T=None))
add("A06 482-382-937", "a06",
    (482, 382, 937, 967, 823, 178, 298, 658, 857),
    dict(lms=None, T=None))
add("A06 1015-1081-595", "a06",
    (1015, 1081, 595, 769, 133, 833, 965, 1169, 505),
    dict(lms=None, T=None))

# Four-pairs, smallest of each type that has an example
add("B17 first LMS 411", "four_pairs",
    (1, 17, 11, 19, 2, 3, 7, 9, 13),
    dict(lms=411, T=1084, pair_sums=(174, 299, 374, 411)))
add("B04 first LMS 789", "four_pairs",
    (8, 13, 16, 14, 2, 17, 23, 4, 11),
    dict(lms=789, T=1644, pair_sums=(189, 489, 666, 789)))
add("B03 first LMS 1086", "four_pairs",
    (10, 5, 26, 25, 7, 2, 19, 14, 11),
    dict(lms=1086, T=2157, pair_sums=(270, 678, 801, 1086)))
add("B18 first LMS 1379", "four_pairs",
    (1, 2, 21, 33, 9, 3, 17, 19, 27),
    dict(lms=1379, T=3004, pair_sums=(446, 811, 1179, 1379)))
add("B00 first LMS 2442", "four_pairs",
    (5, 8, 41, 29, 23, 20, 7, 43, 19),
    dict(lms=2442, T=5799, pair_sums=(915, 1770, 2259, 2442)))
add("B08 first LMS 3297", "four_pairs",
    (5, 35, 38, 46, 1, 22, 34, 13, 37),
    dict(lms=3297, T=7989, pair_sums=(1395, 2601, 2694, 3297)))
add("B09 first LMS 4515", "four_pairs",
    (5, 31, 47, 53, 25, 1, 41, 17, 35),
    dict(lms=4515, T=9825, pair_sums=(1875, 3195, 3435, 4515)))
add("B07 first LMS 5715", "four_pairs",
    (11, 47, 13, 55, 37, 1, 31, 23, 65),
    dict(lms=5715, T=12609, pair_sums=(2499, 4107, 4395, 5715)))
add("B11 first LMS 7059", "four_pairs",
    (11, 31, 65, 35, 25, 5, 47, 17, 53),
    dict(lms=7059, T=12489, pair_sums=(1875, 3555, 5307, 7059)))
add("B06 first LMS 217923", "four_pairs",
    (11, 191, 371, 329, 241, 89, 149, 1, 269),
    dict(lms=217923, T=443049, pair_sums=(94563, 130563, 174243, 217923)))

# Target family, nine primitives (canonical roots from the hunt)
add("Target E=1105", "target",
    (1751, 595, 493, 155, 1105, 1555, 757, 1445, 1001),
    dict(E=1105, d=1625952, T=10989225))
add("Target E=160225", "target",
    (188525, 194735, 59605, 162253, 160225, 158171, 123079, 115855, 220103),
    dict(E=160225, d=32642904984, T=231048455625))
add("Target E=218725", "target",
    (84775, 54275, 365225, 307541, 218725, 33163, 204337, 304525, 95041),
    dict(E=218725, d=79461658944, T=430565630625))
add("Target E=246857", "target",
    (309253, 169637, 241663, 106937, 246857, 332327, 275213, 305123, 118207),
    dict(E=246857, d=12266444040, T=548445406041))
add("Target E=624325", "target",
    (654887, 829985, 227141, 817955, 624325, 332435, 267241, 301145, 1003613),
    dict(E=624325, d=656552625288, T=3508035350625))
add("Target E=1265125", "target",
    (1234435, 1783825, 309455, 1777091, 1265125, 207437, 346037, 138025, 2159359),
    dict(E=1265125, d=2985578528856, T=14404871390625))
add("Target E=2158325", "target",
    (1225225, 2950207, 1941701, 2077915, 2158325, 2235845, 2855905, 782951, 2281643),
    dict(E=2158325, d=2609662531176, T=41925301250625))
add("Target E=5587685", "target",
    (5504543, 6555449, 4515835, 7891885, 5587685, 403235, 1041551, 4412543, 8550515),
    dict(E=5587685, d=40966853085624, T=281000012933025))
add("Target E=16647845", "target",
    (23973383, 4206395, 15460769, 14625769, 16647845, 18449617, 6543395, 23164795, 15875405),
    dict(E=16647845, d=272450090090664, T=2494356688296225))

# Also the familiar 493-595-1751 orientation of the first target grid
add("Target E=1105 (493-595-1751 orientation)", "target",
    (493, 595, 1751, 1555, 1105, 155, 1001, 1445, 757),
    dict(E=1105, d=1625952, T=10989225))

# Match 7
add("Match 7 Lucas, 21609", "match7",
    (74, 2, 127, 82, 113, 46, 97, 94, 58),
    dict(lms=21609, T=64827, off=38307))
add("Match 7 NS, 500961771", "match7",
    (5521, 10337, 19069, 20399, 9109, 1367, 7373, 17639, 11639),
    dict(lms=500961771, T=1502885313, off=248921643))


def check_full_house(s, expect):
    g = groups(s)
    sizes = sorted(len(v) for v in g.values())
    if sizes != [2, 6]:
        raise Fail(f"Full House needs sizes (6,2), got { {k:len(v) for k,v in g.items()} }")
    s6 = [v for v, ns in g.items() if len(ns) == 6][0]
    s2 = [v for v, ns in g.items() if len(ns) == 2][0]
    six = g[s6]
    if "D1" not in six or "D2" not in six:
        raise Fail(f"classic Full House expects both diagonals in the six, got {six}")
    e = s["R2"] and None
    # leftover should be one row and one column
    two = g[s2]
    rows = [n for n in two if n.startswith("R")]
    cols = [n for n in two if n.startswith("C")]
    if len(rows) != 1 or len(cols) != 1:
        raise Fail(f"leftovers should be one row and one column, got {two}")
    if expect.get("s6") is not None and s6 != expect["s6"]:
        raise Fail(f"S6={s6}, expected {expect['s6']}")
    if expect.get("s2") is not None and s2 != expect["s2"]:
        raise Fail(f"S2={s2}, expected {expect['s2']}")
    # identity S_off = 2 S - 3e
    e = None
    # centre cell is cells[4] = s mid... we don't have cells here; skip, done in caller
    return dict(s6=s6, s2=s2, six=six, two=two)


def check_secret8(s, cells, expect):
    S = s["R1"]
    for n in ("R1", "R2", "R3", "C2", "D1", "D2"):
        if s[n] != S:
            raise Fail(f"{n}={s[n]} != S={S}")
    if s["C1"] == S or s["C3"] == S:
        raise Fail("a leftover column also equals S; this would be stronger than the secret 8-square pattern")
    if s["C1"] + s["C3"] != 2 * S:
        raise Fail("leftover columns are not equal-and-opposite about S")
    off = abs(s["C1"] - S)
    if expect.get("offset") is not None and off != expect["offset"]:
        raise Fail(f"offset {off} != {expect['offset']}")
    if 3 * cells[4] != S:
        raise Fail(f"S should equal 3e; 3e={3*cells[4]}, S={S}")
    return dict(S=S, offset=off)


def check_m6side(s, expect):
    g = groups(s)
    sizes = sorted(len(v) for v in g.values())
    if sizes != [1, 1, 6] and sizes != [2, 6]:
        # leftover pair may have distinct sums (opposite offsets) so sizes 6,1,1
        if sorted(len(v) for v in g.values()) != [1, 1, 6]:
            raise Fail(f"expected 6 + two leftover lines, got { {k:len(v) for k,v in g.items()} }")
    s6 = [v for v, ns in g.items() if len(ns) == 6][0]
    leftover = [v for v, ns in g.items() if len(ns) == 1]
    if len(leftover) == 2 and leftover[0] + leftover[1] != 2 * s6:
        raise Fail("leftovers are not equal-and-opposite")
    if expect.get("lms") and max(s6, max(leftover) if leftover else s6) != expect["lms"] and s6 != expect["lms"]:
        # LMS is the largest matching sum, which is s6 here (leftovers are unmatched)
        if s6 != expect["lms"] and max([s6] + leftover) != expect["lms"]:
            raise Fail(f"LMS confusion s6={s6} leftover={leftover} expect {expect['lms']}")
    return dict(s6=s6, leftover=leftover)


def check_a06(s, expect):
    g = groups(s)
    sizes = sorted(len(v) for v in g.values())
    if sizes != [4, 4]:
        raise Fail(f"A06 needs two groups of 4, got { {k:len(v) for k,v in g.items()} }")
    vals = sorted(g)
    if expect.get("s_lo") is not None and vals[0] != expect["s_lo"]:
        raise Fail(f"low group {vals[0]} != {expect['s_lo']}")
    if expect.get("s_hi") is not None and vals[1] != expect["s_hi"]:
        raise Fail(f"high group {vals[1]} != {expect['s_hi']}")
    return dict(s1=vals[0], s2=vals[1], g1=g[vals[0]], g2=g[vals[1]])


def check_four_pairs(s, expect):
    g = groups(s)
    sizes = sorted(len(v) for v in g.values())
    if sizes != [2, 2, 2, 2]:
        raise Fail(f"4-pairs needs four distinct pair-sums, got { {k:len(v) for k,v in g.items()} }")
    vals = tuple(sorted(g))
    if expect.get("pair_sums") is not None and vals != tuple(sorted(expect["pair_sums"])):
        raise Fail(f"pair-sums {vals} != {expect['pair_sums']}")
    return dict(pair_sums=vals)


def check_target(s, cells, expect):
    E = expect["E"]
    Tline = 3 * E * E
    for n in ("R1", "R2", "R3", "C1", "C2", "C3"):
        if s[n] != Tline:
            raise Fail(f"{n}={s[n]} != 3E^2={Tline}")
    e = cells[4]
    if e != E * E:
        raise Fail(f"centre {e} != E^2={E*E}")
    d1 = s["D1"] - Tline
    d2 = s["D2"] - Tline
    if d1 + d2 != 0:
        raise Fail(f"diagonals not opposite: D1-T={d1}, D2-T={d2}")
    d = abs(d1)
    if expect.get("d") is not None and d != expect["d"]:
        raise Fail(f"d={d} != {expect['d']}")
    if T_of(cells) != 9 * e:
        raise Fail("T != 9e")
    return dict(Tline=Tline, d=d)


def check_match7(s, cells, expect):
    g = groups(s)
    sizes = sorted(len(v) for v in g.values())
    if sizes != [1, 7]:
        raise Fail(f"Match 7 needs sizes (7,1), got { {k:len(v) for k,v in g.items()} }")
    s7 = [v for v, ns in g.items() if len(ns) == 7][0]
    off = [v for v, ns in g.items() if len(ns) == 1][0]
    offname = g[off][0]
    if offname not in ("D1", "D2"):
        raise Fail(f"the failing line should be a diagonal, got {offname}")
    if off != 3 * cells[4]:
        raise Fail(f"failing diagonal {off} != 3e={3*cells[4]}")
    if expect.get("off") is not None and off != expect["off"]:
        raise Fail(f"off {off} != {expect['off']}")
    return dict(s7=s7, off=off, offname=offname)


def check_formula_F():
    """Algebraic identity: Zyphullen's formula grid is a Full House for all a,u,v1,v2."""
    import sympy as sp
    a, u, v1, v2 = sp.symbols("a u v1 v2")
    A = [
        a + u,           a + 2 * u + v1 + v2, a + v1,
        a + v1 + v2,     a + u + v2,          a + 2 * u,
        a + 2 * u + v2,  a,                   a + u + v1 + v2,
    ]
    s = sums(A)
    S6 = 3 * a + 3 * u + v1 + 2 * v2
    S2 = 3 * a + 3 * u + 2 * v1 + v2
    six, two = [], []
    for n, val in s.items():
        if sp.expand(val - S6) == 0:
            six.append(n)
        elif sp.expand(val - S2) == 0:
            two.append(n)
        else:
            raise Fail(f"formula F line {n} is neither S6 nor S2: {sp.expand(val)}")
    if sorted(six) != ["C1", "C2", "D1", "D2", "R2", "R3"]:
        raise Fail(f"formula F six-line set {sorted(six)}")
    if sorted(two) != ["C3", "R1"]:
        raise Fail(f"formula F leftover set {sorted(two)}")
    # gap vanishes iff v1 = v2
    if sp.expand(S6 - S2) != sp.expand(v2 - v1):
        raise Fail("formula F gap is not v2-v1")
    return True


def main():
    failed = 0
    passed = 0
    print(f"Verifying {len(GRIDS)} listed grids plus formula F ...")
    try:
        check_formula_F()
        print("  PASS  formula F algebraic Full House identity (gap = v2 - v1)")
        passed += 1
    except Fail as e:
        print(f"  FAIL  formula F: {e}")
        failed += 1
    except Exception as e:
        # sympy may be missing; fall back to a numeric substitution check
        try:
            a, u, v1, v2 = 100, 84000, 109461, 125664
            A = [
                a + u, a + 2 * u + v1 + v2, a + v1,
                a + v1 + v2, a + u + v2, a + 2 * u,
                a + 2 * u + v2, a, a + u + v1 + v2,
            ]
            s = sums(A)
            S6, S2 = 3 * a + 3 * u + v1 + 2 * v2, 3 * a + 3 * u + 2 * v1 + v2
            six = [n for n, v in s.items() if v == S6]
            two = [n for n, v in s.items() if v == S2]
            assert sorted(six) == ["C1", "C2", "D1", "D2", "R2", "R3"]
            assert sorted(two) == ["C3", "R1"]
            print("  PASS  formula F numeric identity (sympy unavailable, used the 613089 parameters)")
            passed += 1
        except Exception as e2:
            print(f"  FAIL  formula F: {e} / fallback {e2}")
            failed += 1

    extras = []
    for name, kind, roots, expect in GRIDS:
        try:
            secret = kind == "secret8"
            cells, s = check_nine(roots, allow_centre_nonsquare=secret)
            T = T_of(cells)
            if expect.get("T") is not None and T != expect["T"]:
                raise Fail(f"T={T} != {expect['T']}")
            if kind == "full_house":
                info = check_full_house(s, expect)
                # S_off = 2 S - 3e
                if info["s2"] != 2 * info["s6"] - 3 * cells[4]:
                    raise Fail("S_off != 2 S6 - 3e")
                L = max(info["s6"], info["s2"])
            elif kind == "secret8":
                info = check_secret8(s, cells, expect)
                L = info["S"]
            elif kind == "m6side":
                info = check_m6side(s, expect)
                L = expect.get("lms") or info["s6"]
                if expect.get("lms") and info["s6"] != expect["lms"]:
                    # for this pattern LMS is the 6-line sum
                    if info["s6"] != expect["lms"]:
                        raise Fail(f"6-line sum {info['s6']} != LMS {expect['lms']}")
            elif kind == "a06":
                info = check_a06(s, expect)
                L = info["s2"]
            elif kind == "four_pairs":
                info = check_four_pairs(s, expect)
                L = max(info["pair_sums"])
            elif kind == "target":
                info = check_target(s, cells, expect)
                L = info["Tline"]
            elif kind == "match7":
                info = check_match7(s, cells, expect)
                L = info["s7"]
            else:
                raise Fail(f"unknown kind {kind}")
            if expect.get("lms") is not None and L != expect["lms"]:
                raise Fail(f"LMS={L} != {expect['lms']}")
            print(f"  PASS  {name}   T={T}  LMS={L}")
            passed += 1
            extras.append((name, kind, T, L))
        except Fail as e:
            print(f"  FAIL  {name}: {e}")
            failed += 1
        except Exception as e:
            print(f"  FAIL  {name}: unexpected {type(e).__name__}: {e}")
            failed += 1

    print()
    print(f"Result: {passed} passed, {failed} failed, {passed + failed} checks.")
    return 0 if failed == 0 else 1

if __name__ == "__main__":
    raise SystemExit(main())
