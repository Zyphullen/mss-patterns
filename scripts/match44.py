#!/usr/bin/env python3
"""Search 4+4 and 4-pair line-sum patterns on 3x3 distinct square cells."""
import math, time, sys, itertools
from math import isqrt, gcd
from functools import reduce

LINE_NAMES = ['R1','R2','R3','C1','C2','C3','D1','D2']
LINES = {
    'R1': (0,1,2), 'R2': (3,4,5), 'R3': (6,7,8),
    'C1': (0,3,6), 'C2': (1,4,7), 'C3': (2,5,8),
    'D1': (0,4,8), 'D2': (2,4,6),
}
# dihedral perms of cells
def to_perm(fn):
    p=[0]*9
    for r in range(3):
        for c in range(3):
            r2,c2=fn(r,c)
            p[3*r+c]=3*r2+c2
    return p
PERMS = [
    to_perm(lambda r,c:(r,c)),
    to_perm(lambda r,c:(2-c,r)),
    to_perm(lambda r,c:(2-r,2-c)),
    to_perm(lambda r,c:(c,2-r)),
    to_perm(lambda r,c:(r,2-c)),
    to_perm(lambda r,c:(2-r,c)),
    to_perm(lambda r,c:(c,r)),
    to_perm(lambda r,c:(2-c,2-r)),
]

def issq(n):
    if n<=0: return 0
    r=isqrt(n)
    return r if r*r==n else 0

def canon(roots):
    g=reduce(gcd, roots)
    r=[x//g for x in roots]
    best=None
    for p in PERMS:
        t=tuple(r[p[i]] for i in range(9))
        if best is None or t<best:
            best=t
    return best

def line_sums(cells):
    return {n: cells[i]+cells[j]+cells[k] for n,(i,j,k) in LINES.items()}

def verify_A(roots, g1, g2):
    cells=[x*x for x in roots]
    if len(set(roots))<9 or min(roots)<=0: return False, None
    ls=line_sums(cells)
    s1=ls[g1[0]]; s2=ls[g2[0]]
    if s1==s2: return False, None
    if not all(ls[n]==s1 for n in g1): return False, None
    if not all(ls[n]==s2 for n in g2): return False, None
    # the other lines must sit in these two sums only — already all 8 are in g1∪g2
    return True, (s1,s2,cells[4],sum(cells))

def verify_B(roots, pairs):
    cells=[x*x for x in roots]
    if len(set(roots))<9 or min(roots)<=0: return False, None
    ls=line_sums(cells)
    sums=[]
    for a,b in pairs:
        if ls[a]!=ls[b]: return False, None
        sums.append(ls[a])
    if len(set(sums))!=4: return False, None
    return True, (tuple(sums), cells[4], sum(cells))

# ---------- searches: all roots in 1..R ----------
# Each search yields primitive canonical root tuples.

def add_hit(store, roots, extra):
    if min(roots)<=0 or len(set(roots))<9: return
    c=canon(roots)
    if max(c)>store['_R']: return  # after gcd still may be ok; keep if max<=R or always keep primitive
    # keep all primitives (gcd 1 after canon)
    if reduce(gcd,c)!=1: return
    if c not in store:
        store[c]=extra

# A05: C1+C2+R1+R2 vs C3+D1+D2+R3
# g=2e-c, i=2e-a, f=a-c+e, h=a+c-e, d=b+2c-2e
def search_A05(R, store):
    g1=('C1','C2','R1','R2'); g2=('C3','D1','D2','R3')
    for e in range(1,R+1):
        e2=e*e
        for c in range(1,R+1):
            if c==e: continue
            g=issq(2*e2-c*c)
            if not g or g==e or g==c or g>R: continue
            for a in range(1,R+1):
                if a in (e,c,g): continue
                i=issq(2*e2-a*a)
                if not i or i in (e,c,g,a) or i>R: continue
                f=issq(a*a - c*c + e2)
                h=issq(a*a + c*c - e2)
                if not f or not h or f>R or h>R: continue
                used={a,e,c,g,i,f,h}
                if len(used)<7: continue
                for b in range(1,R+1):
                    if b in used: continue
                    d=issq(b*b + 2*c*c - 2*e2)
                    if not d or d>R or d in used or d==b: continue
                    roots=(a,b,c,d,e,f,g,h,i)
                    ok, extra=verify_A(roots,g1,g2)
                    if not ok:
                        raise SystemExit(f'BUG A05 {roots}')
                    add_hit(store, roots, ('A05',)+extra)

# A06: C1+C2+R1+R3 vs C3+D1+D2+R2
# d=b+c-g, e=-a-b+c+2g, f=-b+2g, h=2a+b-2g, i=-a+c+g
def search_A06(R, store):
    g1=('C1','C2','R1','R3'); g2=('C3','D1','D2','R2')
    for b in range(1,R+1):
        b2=b*b
        for g in range(1,R+1):
            if g==b: continue
            f=issq(-b2 + 2*g*g)
            if not f or f==b or f==g or f>R: continue
            for c in range(1,R+1):
                if c in (b,g,f): continue
                d=issq(b2 + c*c - g*g)
                if not d or d in (b,g,f,c) or d>R: continue
                for a in range(1,R+1):
                    if a in (b,g,f,c,d): continue
                    e=issq(-a*a - b2 + c*c + 2*g*g)
                    h=issq(2*a*a + b2 - 2*g*g)
                    i=issq(-a*a + c*c + g*g)
                    if not e or not h or not i: continue
                    if max(e,h,i)>R: continue
                    roots=(a,b,c,d,e,f,g,h,i)
                    if len(set(roots))<9: continue
                    ok, extra=verify_A(roots,g1,g2)
                    if not ok:
                        raise SystemExit(f'BUG A06 {roots}')
                    add_hit(store, roots, ('A06',)+extra)

# A08: C1+C3+R1+R3 vs C2+D1+D2+R2  (4 sides vs 4 diameters)
# b=2a+2c-3h, d=2c-h, f=2a-h, g=2a+c-2h, i=a+2c-2h
def search_A08(R, store):
    g1=('C1','C3','R1','R3'); g2=('C2','D1','D2','R2')
    for c in range(1,R+1):
        c2=c*c
        for h in range(1,R+1):
            if h==c: continue
            d=issq(2*c2 - h*h)
            if not d or d in (c,h) or d>R: continue
            for a in range(1,R+1):
                if a in (c,h,d): continue
                a2=a*a
                b=issq(2*a2 + 2*c2 - 3*h*h)
                f=issq(2*a2 - h*h)
                g=issq(2*a2 + c2 - 2*h*h)
                i=issq(a2 + 2*c2 - 2*h*h)
                if not all((b,f,g,i)): continue
                if max(b,f,g,i)>R: continue
                roots=(a,b,c,d,0,f,g,h,i)
                # e is free! need to loop e
                used={a,b,c,d,f,g,h,i}
                if len(used)<8: continue
                for e in range(1,R+1):
                    if e in used: continue
                    rt=(a,b,c,d,e,f,g,h,i)
                    ok, extra=verify_A(rt,g1,g2)
                    if not ok:
                        raise SystemExit(f'BUG A08 {rt}')
                    add_hit(store, rt, ('A08',)+extra)

# Generic dim-5/6 searcher given free order and derived formulas
# formula: (dest_index, list of (src_index, coeff))  src may be a cell 0-8
# We only use free cells as src in our formulas.

def generic_search(R, store, name, free, formulas, verifier):
    """free: list of cell indices in loop order.
    formulas: list of (dest, [(src,coeff),...]) that can be computed when all src known.
    After each free assignment, compute any newly enabled formula.
    """
    n=len(free)
    # precompute for each formula the set of required cells
    freq = [0]*len(formulas)
    reqs = []
    for dest, terms in formulas:
        reqs.append(set(s for s,_ in terms))
    squares=[k*k for k in range(R+1)]

    def rec(k, roots, used):
        # compute any derived now possible that isn't set
        # We'll set derived immediately when their reqs are subset of assigned.
        # Assigned = free[:k] plus previously derived. Easier: after each assignment
        # try all unset formulas.
        # This function is called after roots[free[k-1]] was just set if k>0,
        # or at start k=0.
        # At k==n all free are set; derived should all be set.
        # Implement iteratively at each level after setting the free cell.
        if k==n:
            if any(r is None for r in roots): return
            if len(set(roots))<9: return
            if max(roots)>R or min(roots)<=0: return
            ok, extra=verifier(roots)
            if not ok:
                # might be S1==S2 or pair sums not 4 distinct — skip those silently
                return
            add_hit(store, roots, (name,)+extra)
            return
        idx=free[k]
        for r in range(1,R+1):
            if r in used: continue
            roots[idx]=r
            used.add(r)
            # try propagate
            snap=[]
            okp=True
            changed=True
            while changed and okp:
                changed=False
                for dest, terms in formulas:
                    if roots[dest] is not None: continue
                    if any(roots[s] is None for s,_ in terms): continue
                    val=0
                    for s,coeff in terms:
                        val += coeff*squares[roots[s]]
                    d=issq(val)
                    if not d or d>R or d in used or d<=0:
                        okp=False
                        break
                    roots[dest]=d
                    used.add(d)
                    snap.append(dest)
                    changed=True
            if okp:
                rec(k+1, roots, used)
            for dest in snap:
                used.discard(roots[dest])
                roots[dest]=None
            used.discard(r)
            roots[idx]=None

    rec(0, [None]*9, set())

# Type specs
A_TYPES = {
    'A05': dict(g1=('C1','C2','R1','R2'), g2=('C3','D1','D2','R3'),
                free=(4,2,0,1),  # e,c,a,b
                formulas=[
                    (6, [(4,2),(2,-1)]),          # g=2e-c
                    (8, [(4,2),(0,-1)]),          # i=2e-a
                    (5, [(0,1),(2,-1),(4,1)]),    # f=a-c+e
                    (7, [(0,1),(2,1),(4,-1)]),    # h=a+c-e
                    (3, [(1,1),(2,2),(4,-2)]),    # d=b+2c-2e
                ]),
    'A06': dict(g1=('C1','C2','R1','R3'), g2=('C3','D1','D2','R2'),
                free=(1,6,2,0),  # b,g,c,a
                formulas=[
                    (5, [(1,-1),(6,2)]),              # f=-b+2g
                    (3, [(1,1),(2,1),(6,-1)]),        # d=b+c-g
                    (4, [(0,-1),(1,-1),(2,1),(6,2)]), # e=-a-b+c+2g
                    (7, [(0,2),(1,1),(6,-2)]),        # h=2a+b-2g
                    (8, [(0,-1),(2,1),(6,1)]),        # i=-a+c+g
                ]),
    'A08': dict(g1=('C1','C3','R1','R3'), g2=('C2','D1','D2','R2'),
                free=(2,7,0,4),  # c,h,a,e
                formulas=[
                    (3, [(2,2),(7,-1)]),              # d=2c-h
                    (5, [(0,2),(7,-1)]),              # f=2a-h
                    (6, [(0,2),(2,1),(7,-2)]),        # g=2a+c-2h
                    (8, [(0,1),(2,2),(7,-2)]),        # i=a+2c-2h
                    (1, [(0,2),(2,2),(7,-3)]),        # b=2a+2c-3h
                ]),
}

B_TYPES = {
    'B00': dict(pairs=(('C1','C2'),('C3','D1'),('D2','R1'),('R2','R3')),
                free=(0,3,4,5,6),  # a,d,e,f,g
                formulas=[
                    (1, [(0,-1),(4,1),(6,1)]),           # b=-a+e+g
                    (2, [(0,1),(4,1),(5,-1)]),           # c=a+e-f
                    (7, [(0,2),(3,1),(4,-2)]),           # h=2a+d-2e
                    (8, [(0,-2),(4,3),(5,1),(6,-1)]),    # i=-2a+3e+f-g
                ]),
    'B01': dict(pairs=(('C1','C2'),('C3','D1'),('D2','R2'),('R1','R3')),
                free=(0,2,3,4,7),
                formulas=[
                    (1, [(0,2),(2,-2),(3,2),(7,-1)]),    # b=2a-2c+2d-h
                    (5, [(0,1),(2,-1),(4,1)]),           # f=a-c+e
                    (6, [(0,1),(2,-2),(3,1),(4,1)]),     # g=a-2c+d+e
                    (8, [(0,2),(2,1),(3,1),(4,-1),(7,-2)]), # i=2a+c+d-e-2h
                ]),
    'B03': dict(pairs=(('C1','C2'),('C3','R1'),('D1','R2'),('D2','R3')),
                free=(0,1,2,5,7),
                formulas=[
                    (3, [(0,2),(1,1),(5,-2)]),           # d=2a+b-2f
                    (4, [(0,1),(1,1),(2,-1),(5,-1),(7,1)]), # e=a+b-c-f+h
                    (6, [(0,-2),(1,1),(2,-1),(5,1),(7,2)]), # g=-2a+b-c+f+2h
                    (8, [(0,1),(1,1),(5,-1)]),           # i=a+b-f
                ]),
    'B04': dict(pairs=(('C1','C2'),('C3','R1'),('D1','R3'),('D2','R2')),
                free=(0,1,2,6,7),
                formulas=[
                    (3, [(0,-2),(1,1),(7,2)]),           # d=-2a+b+2h
                    (4, [(0,-1),(6,1),(7,1)]),           # e=-a+g+h
                    (5, [(0,2),(1,-1),(2,1),(6,1),(7,-2)]), # f=2a-b+c+g-2h
                    (8, [(0,-1),(1,2),(2,-1),(6,-1),(7,2)]), # i=-a+2b-c-g+2h
                ]),
    'B06': dict(pairs=(('C1','C2'),('C3','R2'),('D1','R1'),('D2','R3')),
                free=(0,1,4,5,8),
                formulas=[
                    (2, [(1,-1),(4,1),(8,1)]),           # c=-b+e+i
                    (3, [(1,-1),(8,2)]),                 # d=-b+2i
                    (6, [(0,-1),(1,1),(4,3),(8,-2)]),    # g=-a+b+3e-2i
                    (7, [(1,-1),(4,2)]),                 # h=-b+2e
                ]),
    'B07': dict(pairs=(('C1','C2'),('C3','R2'),('D1','R3'),('D2','R1')),
                free=(0,2,4,5,7),
                formulas=[
                    (1, [(4,2),(7,-1)]),                 # b=2e-h
                    (3, [(0,-2),(4,2),(7,1)]),           # d=-2a+2e+h
                    (6, [(0,1),(4,1),(7,-1)]),           # g=a+e-h
                    (8, [(0,-2),(2,-1),(4,3),(7,1)]),    # i=-2a-c+3e+h
                ]),
    'B08': dict(pairs=(('C1','C3'),('C2','D1'),('D2','R2'),('R1','R3')),
                free=(0,2,3,4,7),
                formulas=[
                    (1, [(0,2),(2,-2),(3,2),(7,-1)]),    # b=2a-2c+2d-h
                    (5, [(0,2),(2,2),(3,-1),(7,-2)]),    # f=2a+2c-d-2h
                    (6, [(0,2),(2,1),(7,-2)]),           # g=2a+c-2h
                    (8, [(0,1),(2,-2),(3,2)]),           # i=a-2c+2d
                ]),
    'B09': dict(pairs=(('C1','C3'),('C2','R1'),('D1','R2'),('D2','R3')),
                free=(4,5,0,2,1),  # e,f,a,c,b — d depends only on e,f
                formulas=[
                    (3, [(4,2),(5,-1)]),                 # d=2e-f
                    (8, [(0,-1),(4,2)]),                 # i=-a+2e
                    (7, [(0,1),(2,1),(4,-1)]),           # h=a+c-e
                    (6, [(0,-2),(2,1),(5,2)]),           # g=-2a+c+2f
                ]),
    'B11': dict(pairs=(('C1','C3'),('C2','R2'),('D1','R1'),('D2','R3')),
                free=(0,1,2,3,4),
                formulas=[
                    (5, [(3,-1),(4,2)]),                 # f=-d+2e
                    (7, [(1,-1),(4,2)]),                 # h=-b+2e
                    (8, [(1,1),(2,1),(4,-1)]),           # i=b+c-e
                    (6, [(0,-1),(1,1),(2,2),(3,-2),(4,1)]), # g=-a+b+2c-2d+e
                ]),
    'B17': dict(pairs=(('C1','R1'),('C2','R2'),('C3','R3'),('D1','D2')),
                free=(1,2,6,5,0,4),  # b,c,g then d; f then h; a then i; e free
                formulas=[
                    (3, [(1,1),(2,1),(6,-1)]),           # d=b+c-g
                    (7, [(2,1),(5,1),(6,-1)]),           # h=c+f-g
                    (8, [(0,-1),(2,1),(6,1)]),           # i=-a+c+g
                ]),
    'B18': dict(pairs=(('C1','R1'),('C2','R3'),('C3','R2'),('D1','D2')),
                free=(1,2,6,8,5,7),  # b,c,g then d; i then a,e; f,h mixed
                formulas=[
                    (3, [(1,1),(2,1),(6,-1)]),           # d=b+c-g
                    (0, [(2,1),(6,1),(8,-1)]),           # a=c+g-i
                    (4, [(1,-1),(6,1),(8,1)]),           # e=-b+g+i
                ]),
}

def make_ver_A(g1,g2):
    def v(roots):
        return verify_A(roots,g1,g2)
    return v
def make_ver_B(pairs):
    def v(roots):
        return verify_B(roots,pairs)
    return v

def main():
    R=int(sys.argv[1]) if len(sys.argv)>1 else 80
    tlimit=float(sys.argv[2]) if len(sys.argv)>2 else 120.0
    only=sys.argv[3] if len(sys.argv)>3 else None
    t0=time.time()
    print(f'search max root R={R}  time limit {tlimit}s')
    results={}

    def run_one(name, kind):
        if only and name!=only and only not in name:
            return
        if time.time()-t0>tlimit:
            print(f'skip {name} (time)'); return
        st={'_R':R}
        t1=time.time()
        if kind=='A':
            spec=A_TYPES[name]
            generic_search(R, st, name, spec['free'], spec['formulas'], make_ver_A(spec['g1'],spec['g2']))
        else:
            spec=B_TYPES[name]
            generic_search(R, st, name, spec['free'], spec['formulas'], make_ver_B(spec['pairs']))
        st.pop('_R')
        dt=time.time()-t1
        print(f'  {name}  R={R}  primitives={len(st)}  {dt:.3f}s')
        if st:
            # smallest by max root, then lex
            def key(c):
                return (max(c), c)
            best=min(st, key=key)
            extra=st[best]
            print(f'    smallest: {best}  extra={extra}  count={len(st)}')
        results[name]=st
        sys.stdout.flush()

    for name in ('A05','A06','A08'):
        run_one(name,'A')
    for name in ('B00','B01','B03','B04','B06','B07','B08','B09','B11','B17','B18'):
        run_one(name,'B')
    print(f'total {time.time()-t0:.3f}s')
    # write a compact dump
    out='/tmp/match44_hits.txt'
    with open(out,'w') as f:
        for name,st in results.items():
            f.write(f'#{name} {len(st)}\n')
            for c in sorted(st, key=lambda t:(max(t),t)):
                f.write(name+' '+','.join(map(str,c))+' '+repr(st[c])+'\n')
    print('wrote', out)

if __name__=='__main__':
    main()
