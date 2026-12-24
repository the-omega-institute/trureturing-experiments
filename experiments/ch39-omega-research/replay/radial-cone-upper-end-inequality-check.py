#!/usr/bin/env python3
"""Re-runnable exact checks for the partial results on the upper-end inequality C1
(see radial-cone-upper-end-inequality-partial.md in this directory).
Standard library only.  One line per check; last line 'RESULT: as stated' or 'RESULT: FAILED' (exit 1).
Optional: --c  also compiles and runs the C programs radial-cone-upper-end-enumerate-simple.c
(all simple graphs, n<=7) and radial-cone-upper-end-enumerate-class.c (remaining class, 8 and 9
vertices) found next to this file (needs gcc; 9 vertices takes minutes)."""
import itertools, random, sys, os, subprocess, tempfile
from fractions import Fraction as Fr

FAIL = []
def report(name, ok, detail=''):
    print('%-4s %s%s' % ('ok' if ok else 'FAIL', name, (' : ' + detail) if detail else ''))
    if not ok: FAIL.append(name)

PAIRS = [(0, 1), (0, 2), (1, 2)]
KEYS = ['a', 'b01', 'b02', 'b12', 't', 'c01', 'c02', 'c12', 'g01', 'g02', 'g12', 'k']

def find(par, v):
    while par[v] != v:
        par[v] = par[par[v]]; v = par[v]
    return v

def patterns(n, edges):
    """edges: (u,v,mult) with (2,1,0) kernel of multiplicity mult; terminals 0,1,2.
    Returns unnormalised pattern weights (sum over colourings of 2^m 4^k) and Z."""
    out = {k: 0 for k in KEYS}; Z = 0
    for col in itertools.product(range(3), repeat=n):
        par = list(range(n)); m = 0
        for (u, v, mu) in edges:
            if col[u] == col[v]:
                m += mu; a_, b_ = find(par, u), find(par, v)
                if a_ != b_: par[a_] = b_
        k = len({find(par, v) for v in range(n)}); w = 2 ** m * 4 ** k; Z += w
        ct = col[:3]; cp = [find(par, v) for v in range(3)]
        if ct[0] == ct[1] == ct[2]:
            ns = len(set(cp))
            if ns == 1: out['a'] += w
            elif ns == 3: out['t'] += w
            else:
                for (x, y) in PAIRS:
                    if cp[x] == cp[y]: out['b%d%d' % (x, y)] += w
        elif len(set(ct)) == 3:
            out['k'] += w
        else:
            for (x, y) in PAIRS:
                if ct[x] == ct[y]:
                    out[('c' if cp[x] == cp[y] else 'g') + '%d%d' % (x, y)] += w
    return out, Z

def sym(p):
    return dict(a=p['a'], b=p['b01'] + p['b02'] + p['b12'], t=p['t'], c=p['c01'] + p['c02'] + p['c12'],
                g=p['g01'] + p['g02'] + p['g12'], k=p['k'])
def C1(s): return 24*s['a'] + 30*s['b'] - 12*s['t'] + 2*s['c'] + 5*s['g'] - 9*s['k']
def F1(s): return 8*s['a'] + s['g'] - 2*s['t'] - 2*s['k']
def F2(s): return 2*s['c'] + 2*s['g'] - 4*s['b'] - 6*s['t'] - 3*s['k']
def g_(p, x, y): return p['g%d%d' % (min(x, y), max(x, y))]
def c_(p, x, y): return p['c%d%d' % (min(x, y), max(x, y))]
def b_(p, x, y): return p['b%d%d' % (min(x, y), max(x, y))]

def rand_graph(rng, nmin=3, nmax=6, mmax=9, multmax=2):
    n = rng.randint(nmin, nmax); E = []
    for _ in range(rng.randint(0, mmax)):
        u, v = rng.sample(range(n), 2); E.append((u, v, rng.randint(1, multmax)))
    return n, E

# ---------------------------------------------------------------- sign-expansion cone (k terminals)
# Statement used (sign-expansion lemma of the three-terminal note, section 3, and its two-terminal form with the third terminal
# pinned in the third coset): for every graph and every block (T, rho, S) of sign_constraints(k), the vector (row_q . x)_q of
# signed ray-tuple weights is a nonnegative combination of the phi columns, where x is the vector of pattern masses.
import functools
def set_partitions(items):
    items=list(items)
    if not items: 
        yield []
        return
    first=items[0]
    for rest in set_partitions(items[1:]):
        for i in range(len(rest)):
            yield rest[:i]+[[first]+rest[i]]+rest[i+1:]
        yield [[first]]+rest
def canon(part): return tuple(sorted(tuple(sorted(b)) for b in part))
def part_of(labels):   # labels: tuple -> canonical partition of indices
    d={}
    for i,l in enumerate(labels): d.setdefault(l,[]).append(i)
    return canon(d.values())
def refines(s,p):  # s <= p : each block of s is inside a block of p
    m={}
    for j,b in enumerate(p):
        for x in b: m[x]=j
    return all(len({m[x] for x in b})==1 for b in s)
@functools.lru_cache(None)
def space(k):
    parts=[canon(p) for p in set_partitions(range(k))]
    P=[]
    for pi in sorted(parts,key=lambda p:(len(p),p)):
        if len(pi)>3: continue
        for sg in sorted(parts,key=lambda p:(len(p),p)):
            if refines(sg,pi): P.append((pi,sg))
    return P,{x:i for i,x in enumerate(P)}
def ncol(pi): return [1,3,6,6][len(pi)]
def weight_vec(k,cols,labs):
    """vector v on pattern space: weight of the ray tuple = v.p (exact Fractions)"""
    P,idx=space(k); pi=part_of(cols); ray=part_of(tuple(zip(cols,labs)))
    v={}
    for (p,s),i in idx.items():
        if p==pi and refines(s,ray): v[i]=Fr(1,ncol(pi)*4**len(s))
    return v
# ---------- sign expansion functions
def subspaces_containing_one(m):
    one=(1<<m)-1; seen=set()
    # span closure enumeration
    start=frozenset([0,one]); stack=[start]; seen.add(start)
    while stack:
        K=stack.pop()
        for v in range(1<<m):
            if v not in K:
                K2=frozenset(K|{x^v for x in K})
                if K2 not in seen: seen.add(K2); stack.append(K2)
    return sorted(seen,key=lambda K:(len(K),sorted(K)))
def alt_forms(m,K,S):
    """all alternating bilinear forms Phi on K with Phi(u,1)=parity(u&S); returned as dict (u,v)->0/1"""
    one=(1<<m)-1
    # basis of K with first element one
    basis=[one]; span={0,one}
    for v in sorted(K):
        if v not in span:
            basis.append(v); span|={x^v for x in span}
    d=len(basis); pairs=[(i,j) for i in range(d) for j in range(i+1,d)]
    free=[(i,j) for (i,j) in pairs if i>0]
    par=lambda x:bin(x).count('1')&1
    coord={}
    for bits in range(1<<d):
        x=0
        for i in range(d):
            if bits>>i&1: x^=basis[i]
        coord[x]=bits
    out=[]
    for ch in range(1<<len(free)):
        M=[[0]*d for _ in range(d)]
        for j in range(1,d): M[0][j]=M[j][0]=par(basis[j]&S)
        for q,(i,j) in enumerate(free): M[i][j]=M[j][i]=(ch>>q)&1
        def Phi(u,v,M=M):
            a,b=coord[u],coord[v]; r=0
            for i in range(d):
                if a>>i&1:
                    for j in range(d):
                        if b>>j&1: r^=M[i][j]
            return r
        out.append(Phi)
    return out
@functools.lru_cache(None)
def phis(m,S):
    """list of phi^S functions on label partitions (≤4 blocks) of m active terminals: dict partition->value"""
    parts=[p for p in (canon(q) for q in set_partitions(range(m))) if len(p)<=4]
    reps={}
    for p in parts:
        lab=[0]*m
        for j,b in enumerate(p):
            for x in b: lab[x]=j
        reps[p]=lab
    res=[]; seen=set()
    Q=[0,1,1,1]
    for K in subspaces_containing_one(m):
        for Phi in alt_forms(m,K,S):
            f={}
            for p,lab in reps.items():
                xi=sum(((lab[i]&1))<<i for i in range(m)); ze=sum(((lab[i]>>1)&1)<<i for i in range(m))
                if xi in K and ze in K:
                    e=sum(Q[lab[i]] for i in range(m) if S>>i&1)+Phi(xi,ze); f[p]=-1 if e&1 else 1
                else: f[p]=0
            key=tuple(f[p] for p in parts)
            if key not in seen: seen.add(key); res.append(f)
    return parts,res,reps
def sign_constraints(k,min_active=2,minimal_reps=True):
    """list of blocks: (desc, rows, phimatrix): rows = list of dict(pattern index->Fr) one per label partition; must equal nonneg comb of phi columns.
       Active terminals T, others in the third coset with label partition rho."""
    blocks=[]
    for r in range(min_active,k+1):
        for T in itertools.combinations(range(k),r):
            rest=[i for i in range(k) if i not in T]
            for rho in (canon(q) for q in set_partitions(range(len(rest)))):
                if len(rho)>4: continue
                rl={}
                for j,b in enumerate(rho):
                    for x in b: rl[rest[x]]=j
                for S in range(1<<r):
                    if bin(S).count('1')&1: continue
                    parts,fs,reps=phis(r,S)
                    rows=[]
                    for p in parts:
                        lab=reps[p]; v={}
                        for s in range(1<<(r-1)):   # s_last=0 by swap symmetry
                            sgn=-1 if bin(s&S).count('1')&1 else 1
                            cols=[2]*k; labs=[0]*k
                            for i,t in enumerate(T): cols[t]=(s>>i)&1; labs[t]=lab[i]
                            for t in rest: labs[t]=rl[t]
                            for i,c in weight_vec(k,tuple(cols),tuple(labs)).items(): v[i]=v.get(i,0)+sgn*c
                        rows.append(v)
                    blocks.append(((T,rho,S),rows,[[f[p] for p in parts] for f in fs]))
    return blocks

# ---------------------------------------------------------------- 0. named inequalities from the sign-expansion lemma
def _rank(rows):
    M = [list(r) for r in rows]; rk = 0
    for c in range(len(M[0]) if M else 0):
        piv = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]; M[i] = [a - f*b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk
def _nullvec(rows, d):
    M = [list(map(Fr, r)) for r in rows]; piv = []; rk = 0
    for c in range(d):
        p = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[rk], M[p] = M[p], M[rk]; M[rk] = [x / M[rk][c] for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f*b for a, b in zip(M[i], M[rk])]
        piv.append(c); rk += 1
    free = [c for c in range(d) if c not in piv][0]
    y = [Fr(0)]*d; y[free] = Fr(1)
    for i, c in enumerate(piv): y[c] = -M[i][free]
    return y
def _dual_rays(gens, d):
    out = []
    for sub in itertools.combinations(range(len(gens)), d - 1):
        rows = [gens[i] for i in sub]
        if _rank(rows) != d - 1: continue
        y = _nullvec(rows, d); vals = [sum(a*b for a, b in zip(y, g)) for g in gens]
        if all(v <= 0 for v in vals): y = [-a for a in y]
        elif not all(v >= 0 for v in vals): continue
        m = max(abs(a) for a in y); y = [a / m for a in y]
        if y not in out: out.append(y)
    return out
def check_sign_derivation():
    P, idx = space(3); blocks = sign_constraints(3)
    def nm(pi, sg):
        if len(pi) == 1:
            return 'a' if len(sg) == 1 else ('t' if len(sg) == 3 else 'b%d%d' % [b for b in sg if len(b) == 2][0])
        if len(pi) == 3: return 'k'
        pr = [b for b in pi if len(b) == 2][0]
        return ('c' if any(len(b) == 2 for b in sg) else 'g') + '%d%d' % pr
    names = [nm(*x) for x in P]
    derived = []
    for (desc, rows, ph) in blocks:
        d = len(rows); gens = [[Fr(f[q]) for q in range(d)] for f in ph]
        ok_dim = _rank(gens) == d
        for y in _dual_rays(gens, d):
            v = [Fr(0)]*len(P)
            for q in range(d):
                for i, c in rows[q].items(): v[i] += y[q]*c
            if any(v): derived.append((desc, y, v))
    report('sign lemma: %d blocks, %d phi functions, %d derived extreme inequalities' % (len(blocks), sum(len(b[2]) for b in blocks), len(derived)), len(blocks) == 10)
    def as_vec(p):   # p: dict over KEYS -> coefficient
        return [Fr(p.get(n_, 0)) for n_ in names]
    bad = []; count = 0
    for (x, y, z) in [(0, 1, 2), (0, 2, 1), (1, 2, 0), (1, 0, 2), (2, 0, 1), (2, 1, 0)]:
        xy, xz, yz = '%d%d' % tuple(sorted((x, y))), '%d%d' % tuple(sorted((x, z))), '%d%d' % tuple(sorted((y, z)))
        fam = {'I1': {'k': 1, 'g'+xy: -1}, 'I2': {'c'+xy: 2, 'g'+xy: 1, 'k': -1}, 'J1': {'c'+xy: 1, 'b'+xy: -2},
               'J2': {'a': 4, 'b'+xy: 2, 'c'+xy: -1},
               'J3': {'t': 2, 'g'+xy: 1, 'b'+xy: 4, 'c'+xy: 2, 'g'+xz: -1, 'g'+yz: -1},
               'J4': {'g'+xz: 1, 'g'+yz: 1, 'c'+xz: 2, 'b'+xz: -4, 't': -2, 'g'+xy: -1},
               'J5': {'t': 2, 'g'+xy: 1, 'c'+xy: 2, 'a': 8, 'b01': 4, 'b02': 4, 'b12': 4, 'c'+xz: -2, 'c'+yz: -2, 'g'+xz: -1, 'g'+yz: -1}}
        for key_, dct in fam.items():
            tgt = as_vec(dct); count += 1; hit = False
            for (desc, yv, v) in derived:
                j = next(i for i in range(len(v)) if tgt[i] != 0)
                if v[j] == 0: continue
                lam = tgt[j] / v[j]
                if lam > 0 and all(lam*v[i] == tgt[i] for i in range(len(v))): hit = True; break
            if not hit: bad.append(key_ + ' ' + xy + '|' + str(z))
    report('each of I1, I2, J1-J5 (all %d terminal relabellings) is a positive multiple of one sign-lemma inequality (exact)' % count, not bad, ', '.join(bad))

# ---------------------------------------------------------------- 1. linear identities
def check_identities():
    # coefficient vectors on (a,b,t,c,g,k)
    c1 = (24, 30, -12, 2, 5, -9); f1 = (8, 0, -2, 0, 1, -2); f2 = (0, -4, -6, 2, 2, -3); bb = (0, 1, 0, 0, 0, 0)
    report('C1 = 3 F1 + F2 + 34 b (coefficients)', all(c1[i] == 3*f1[i] + f2[i] + 34*bb[i] for i in range(6)))
    # p-coordinates: p1=a+b/4+t/16, p2=3b/4+9t/16, p3=c+g/4 (G classes), q=p4=3t/8, p5=3g/4, p6=k
    def pvec(a, b, t, c, g, k):
        return (a + b/4 + t/16, 3*b/4 + 9*t/16, c + g/4, 3*t/8, 3*g/4, k)
    ok = True
    basis = [(Fr(int(i == j)) for j in range(6)) for i in range(6)]
    for i in range(6):
        e = [Fr(int(i == j)) for j in range(6)]
        p1, p2, p3, q, p5, p6 = pvec(*e)
        lhs = 24*p1 + 32*p2 + 2*p3 + 6*p5 - 84*q - 9*p6
        ok &= (lhs == sum(x*y for x, y in zip(c1, e)))
        F1p = 24*p1 - 8*p2 - 8*q + 4*p5 - 6*p6            # = 3 F1
        F2p = 6*p3 + 6*p5 - 16*p2 - 24*q - 9*p6           # = 3 F2
        bp = 4*p2 - 6*q                                    # = 3 b
        ok &= (F1p == 3*sum(x*y for x, y in zip(f1, e))) and (F2p == 3*sum(x*y for x, y in zip(f2, e))) and (bp == 3*e[1])
    report('C1 in p-coordinates equals 24a+30b-12t+2c+5g-9k; 3F1, 3F2, 3b in p-coordinates', ok)
    # under the three tables: p3=69/200-3p1-p2, p5=27/40-2p2-3q, p6=1-sum => 3*C1 = 14.76-360 q, i.e. C1 <=> q<=41/1000
    ok = True
    for (p1, p2, q) in [(Fr(1, 50), Fr(1, 30), Fr(1, 25)), (Fr(3, 100), Fr(1, 70), Fr(2, 50)), (Fr(1, 9), Fr(1, 11), Fr(1, 13))]:
        p3 = Fr(69, 200) - 3*p1 - p2; p5 = Fr(27, 40) - 2*p2 - 3*q; p6 = 1 - p1 - p2 - p3 - q - p5
        ok &= (24*p1 + 32*p2 + 2*p3 + 6*p5 - 84*q - 9*p6 == 120*(Fr(41, 1000) - q))
    report('under the three tables C1 reads 120(41/1000 - q)', ok)

# ---------------------------------------------------------------- 2. tight laws
def check_tight():
    for name, n, E in [('U (no edges)', 3, []), ('S (star K_{1,3})', 4, [(0, 3, 1), (1, 3, 1), (2, 3, 1)]),
                       ('T (triangle)', 3, [(0, 1, 1), (0, 2, 1), (1, 2, 1)])]:
        p, Z = patterns(n, E); s = sym(p)
        report('tight law %s: C1=F1=F2=b=0' % name, C1(s) == 0 and F1(s) == 0 and F2(s) == 0 and s['b'] == 0,
               'normalised (a,b,t,c,g,k)=(%s)' % ','.join(str(Fr(s[x], Z)) for x in 'abtcgk'))

# ---------------------------------------------------------------- 3. known inequalities, Theorems A and D
def ineq_list(p):
    a, t, k = p['a'], p['t'], p['k']; B = p['b01'] + p['b02'] + p['b12']; out = []
    for (x, y, z) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        out += [k - g_(p, x, y), 2*c_(p, x, y) + g_(p, x, y) - k, c_(p, x, y) - 2*b_(p, x, y), 4*a + 2*b_(p, x, y) - c_(p, x, y),
                2*t + g_(p, x, y) + 4*b_(p, x, y) + 2*c_(p, x, y) - g_(p, x, z) - g_(p, y, z),
                g_(p, x, z) + g_(p, y, z) + 2*c_(p, x, z) - 4*b_(p, x, z) - 2*t - g_(p, x, y),
                g_(p, x, z) + g_(p, y, z) + 2*c_(p, y, z) - 4*b_(p, y, z) - 2*t - g_(p, x, y),
                2*t + g_(p, x, y) + 2*c_(p, x, y) + 8*a + 4*B - 2*c_(p, x, z) - 2*c_(p, y, z) - g_(p, x, z) - g_(p, y, z)]
    return out

def thmA(p):
    a, t, k = p['a'], p['t'], p['k']
    lin = 48*a + 60*b_(p,0,1) + 12*(b_(p,0,2) + b_(p,1,2)) + 15*t + 4*c_(p,0,1) + 2*(c_(p,0,2) + c_(p,1,2)) + g_(p,0,1) + 5*(g_(p,0,2) + g_(p,1,2)) - 9*k
    cert = ((2*c_(p,0,1) + g_(p,0,1) - k) + 4*(2*c_(p,0,2) + g_(p,0,2) - k) + 4*(2*c_(p,1,2) + g_(p,1,2) - k)
            + 6*(4*a + 2*b_(p,0,2) - c_(p,0,2)) + 6*(4*a + 2*b_(p,1,2) - c_(p,1,2)) + 60*b_(p,0,1) + 15*t + 2*c_(p,0,1) + g_(p,0,2) + g_(p,1,2))
    return lin, cert

def thmD(p):
    """old terminals (u,B,C) = (0,1,2); new leaf A attached to u"""
    a, t, k = p['a'], p['t'], p['k']; B = p['b01'] + p['b02'] + p['b12']
    lin = (32*a + 38*b_(p,1,2) + 50*(b_(p,0,1) + b_(p,0,2)) + 8*t + 66*c_(p,1,2) - 6*(c_(p,0,1) + c_(p,0,2)) - 9*g_(p,1,2)
           - 3*(g_(p,0,1) + g_(p,0,2)) + 11*k)
    cert = (13*(k - g_(p,1,2)) + (2*c_(p,0,1) + g_(p,0,1) - k) + (2*c_(p,0,2) + g_(p,0,2) - k)
            + 4*(2*t + g_(p,1,2) + 2*c_(p,1,2) + 8*a + 4*B - g_(p,0,1) - g_(p,0,2) - 2*c_(p,0,1) - 2*c_(p,0,2))
            + 22*b_(p,1,2) + 34*(b_(p,0,1) + b_(p,0,2)) + 58*c_(p,1,2))
    return lin, cert

def check_AD(N=150):
    rng = random.Random(11410); okI = okA = okD = okF = True
    for _ in range(N):
        n, E = rand_graph(rng)
        p, Z = patterns(n, E)
        okI &= min(ineq_list(p)) >= 0
        pA, ZA = patterns(n, E + [(0, 1, 1)]); lin, cert = thmA(p)
        okA &= (C1(sym(pA)) == lin == cert)
        # F1 after adding AB: certificate (I2)_02 + 2 (J2)_02 + (I2)_12 + 2 (J2)_12
        f1cert = (2*c_(p,0,2) + g_(p,0,2) - p['k']) + 2*(4*p['a'] + 2*b_(p,0,2) - c_(p,0,2)) + (2*c_(p,1,2) + g_(p,1,2) - p['k']) + 2*(4*p['a'] + 2*b_(p,1,2) - c_(p,1,2))
        okF &= (F1(sym(pA)) == f1cert)
        E2 = [((n if u == 0 else u), (n if v == 0 else v), m) for (u, v, m) in E] + [(0, n, 1)]
        pD, ZD = patterns(n + 1, E2); lin, cert = thmD(p)
        okD &= (ZD == 10*Z and 5*C1(sym(pD))*Z == lin*ZD and lin == cert)
        # F2 for a leaf terminal: certificate (J5)_{uB} + (J5)_{uC} + 10 (I1)_{BC}, up to the same factor
        def J5(x, y, z):
            return 2*p['t'] + g_(p,x,y) + 2*c_(p,x,y) + 8*p['a'] + 4*(p['b01']+p['b02']+p['b12']) - 2*c_(p,x,z) - 2*c_(p,y,z) - g_(p,x,z) - g_(p,y,z)
        f2cert = J5(0, 1, 2) + J5(0, 2, 1) + 10*(p['k'] - g_(p, 1, 2))
        okF &= (F2(sym(pD)) == f2cert)          # unnormalised; Z(G) = 10 Z(G - A)
    report('known inequalities I1,I2,J1-J5 hold on %d random multigraphs (exact)' % N, okI)
    report('Theorem A: identity for C1(G0+AB) and its certificate (exact, %d graphs)' % N, okA)
    report('Theorem D: identity for C1 with a leaf terminal and its certificate (exact, %d graphs)' % N, okD)
    report('F1 with adjacent terminals and F2 with a leaf terminal: certificates (exact, %d graphs)' % N, okF)

# ---------------------------------------------------------------- 4. isolated terminal, cut vertex star cases
def check_isolated_and_star():
    rng = random.Random(7); ok = True
    for _ in range(60):
        n, E = rand_graph(rng, 3, 6, 8)
        E = [(u, v, m) for (u, v, m) in E if u != 2 and v != 2]          # terminal 2 isolated
        p, Z = patterns(n, E); s = sym(p)
        Lam = Fr(p['a'] + p['b01'] + p['c01'], Z)
        Pcol = Fr(p['a'] + p['b01'] + p['b02'] + p['b12'] + p['t'] + p['c01'] + p['g01'], Z)
        M = (3*Pcol - 1)/2
        ok &= (Fr(C1(s), Z) == 12*Lam - Fr(2, 3)*M) and abs(M) <= Lam and F1(s) == 0 and Fr(F2(s), Z) == Fr(2, 3)*(Lam - M)
    report('isolated terminal: 120D = 12Lam - (2/3)M, F1 = 0, F2 = (2/3)(Lam - M), |M| <= Lam (exact, 60 graphs)', ok)
    # cut vertex v=3 with each terminal: merged into v, isolated, or a (2,1,0) leaf at v (27 cases)
    ok = True; vals = []
    for arms in itertools.product(('merge', 'iso', 'edge'), repeat=3):
        merged = [x for x in range(3) if arms[x] == 'merge']
        if len(merged) >= 2:
            vals.append((arms, 'two terminals identified: t=g=k=0')); continue
        # build graph: vertex 3 = v unless a terminal is merged into v
        n = 4; E = []
        vname = merged[0] if merged else 3
        for x in range(3):
            if arms[x] == 'edge': E.append((x, vname, 1))
        p, Z = patterns(n, E) if not merged else patterns(3, [(x, vname, 1) for x in range(3) if arms[x] == 'edge'])
        s = sym(p); ok &= C1(s) >= 0 and F1(s) >= 0 and F2(s) >= 0
        vals.append((arms, 'C1=%s F1=%s F2=%s' % (Fr(C1(s), Z), Fr(F1(s), Z), Fr(F2(s), Z))))
    report('cut vertex: all 27 extreme arm choices give C1, F1, F2 >= 0', ok, '; '.join('%s:%s' % (''.join(x[0] for x in a), v) for a, v in vals if 'C1=' in v)[:400])

# ---------------------------------------------------------------- 5. kernel facts used in the reductions
def kernel(n, E, x, y):
    """two-terminal kernel between vertices x,y: weights for (same ray, other coset, same coset other ray), via ray enumeration"""
    rays = [(c, l) for c in range(3) for l in range(4)]
    def K(r, s):
        if r == s: return 2
        return 1 if r[0] != s[0] else 0
    others = [v for v in range(n) if v not in (x, y)]
    def W(rx, ry):
        tot = 0
        for assign in itertools.product(rays, repeat=len(others)):
            r = {x: rx, y: ry}; r.update(dict(zip(others, assign)))
            w = 1
            for (u, v, m) in E: w *= K(r[u], r[v]) ** m
            tot += w
        return tot
    return W((0, 0), (0, 0)), W((0, 0), (1, 0)), W((0, 0), (0, 1))
def check_kernels():
    X, Y, Zz = kernel(3, [(0, 2, 1), (2, 1, 1)], 0, 1)
    report('degree-2 internal vertex: kernel (12,8,8) = 8(1,1,1) + 4(1,0,0)', (X, Y, Zz) == (12, 8, 8))
    ok = True
    for m in range(1, 6):
        ok &= (2**m, 1, 0) == tuple((2**m - 2)*a + b for a, b in zip((1, 0, 0), (2, 1, 0)))
    report('multi-edge (2^m,1,0) = (2^m-2)(1,0,0) + (2,1,0)', ok)
    rng = random.Random(5); ok = True
    for _ in range(12):
        n = rng.randint(2, 4); E = []
        for _ in range(rng.randint(0, 5)):
            u, v = rng.sample(range(n), 2); E.append((u, v, 1))
        X, Y, Zz = kernel(n, E, 0, 1)
        ok &= X >= Y >= Zz >= 0 and X + Zz >= 2*Y
    report('two-terminal kernels of 12 random small graphs lie in the radial cone (sanity check of the cited lemma)', ok)

# ---------------------------------------------------------------- 6. F1 as a third cumulant, and the pendant symmetry
def zsets(n, E, S):
    """dict: internal subset (bitmask over vertices 3..n-1) -> weight 4^k 2^e of the single class S u Y if the terminals in S are
    pairwise disconnected, else 0"""
    ints = list(range(3, n)); out = {}
    for mask in range(1 << len(ints)):
        Y = [ints[i] for i in range(len(ints)) if mask >> i & 1]; vs = set(S) | set(Y)
        par = {v: v for v in vs}; e = 0
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for (u, v, m) in E:
            if u in vs and v in vs:
                e += m; a_, b_2 = f(u), f(v)
                if a_ != b_2: par[a_] = b_2
        r = [f(s) for s in S]
        out[mask] = 0 if len(set(r)) < len(r) else 4 ** len({f(v) for v in vs}) * 2 ** e
    return out
def triple(f1, f2, f3, full):
    tot = 0
    for Y1 in range(full + 1):
        if Y1 & ~full: continue
        rest = full ^ Y1; Y2 = rest
        while True:
            tot += f1[Y1] * f2[Y2] * f3[rest ^ Y2]
            if Y2 == 0: break
            Y2 = (Y2 - 1) & rest
    return tot
def check_cumulant(N=40):
    rng = random.Random(3); ok = True; okP = True
    for _ in range(N):
        n, E = rand_graph(rng, 3, 6, 8, 1); full = (1 << (n - 3)) - 1
        Zs = {S: zsets(n, E, S) for r in range(4) for S in itertools.combinations(range(3), r)}
        Z0 = Zs[()]
        cum = (triple(Zs[(0, 1, 2)], Z0, Z0, full) - triple(Zs[(0, 1)], Zs[(2,)], Z0, full) - triple(Zs[(0, 2)], Zs[(1,)], Z0, full)
               - triple(Zs[(1, 2)], Zs[(0,)], Z0, full) + 2*triple(Zs[(0,)], Zs[(1,)], Zs[(2,)], full))
        p, Z = patterns(n, E); s = sym(p)
        ok &= (2*s['t'] + 2*s['k'] - s['g'] == 6*cum)
        # pendants at all three terminals: new terminals 0,1,2 are leaves; old terminals become n, n+1, n+2
        ren = {0: n, 1: n + 1, 2: n + 2}
        E3 = [(ren.get(u, u), ren.get(v, v), m) for (u, v, m) in E] + [(0, n, 1), (1, n + 1, 1), (2, n + 2, 1)]
        if n + 3 <= 8:
            p3, Z3 = patterns(n + 3, E3)
            okP &= (125*Fr(F1(sym(p3)), Z3) == Fr(2*s['t'] + 2*s['k'] - s['g'], Z))
    report('F1(---) = 2t+2k-g equals 6 [x^int] (Z^2 Z_ABC - Z sum Z_xy Z_z + 2 Z_A Z_B Z_C) (exact, %d graphs)' % N, ok)
    report('pendant symmetry: 125 F1(G + three pendants) = (2t+2k-g)(G), normalised (exact)', okP)

# ---------------------------------------------------------------- 7. exhaustive small simple graphs
def check_exhaustive(nmax=6):
    for n in range(3, nmax + 1):
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]; NE = len(pairs)
        # precompute per edge subset F: (components, terminal partition code)
        info = []
        for F in range(1 << NE):
            par = list(range(n))
            for i in range(NE):
                if F >> i & 1:
                    a_, b2 = find(par, pairs[i][0]), find(par, pairs[i][1])
                    if a_ != b2: par[a_] = b2
            r = [find(par, v) for v in range(3)]
            code = 0 if r[0] == r[1] == r[2] else (1 if r[0] == r[1] else 2 if r[0] == r[2] else 3 if r[1] == r[2] else 4)
            info.append((len({find(par, v) for v in range(n)}), code))
        cols = []
        for col in itertools.product(range(3), repeat=n):
            M = sum(1 << i for i, (u, v) in enumerate(pairs) if col[u] == col[v])
            ct = col[:3]
            ctype = 0 if ct[0] == ct[1] == ct[2] else (4 if len(set(ct)) == 3 else (1 if ct[0] == ct[1] else 2 if ct[0] == ct[2] else 3))
            cols.append((M, ctype))
        neg = [0, 0, 0]
        for S in range(1 << NE):
            a = b = t = c = g = k = 0
            for (M, ctype) in cols:
                F = S & M; kk, code = info[F]; w = (1 << (bin(F).count('1') + 2*kk))
                if ctype == 0:
                    if code == 0: a += w
                    elif code == 4: t += w
                    else: b += w
                elif ctype == 4: k += w
                else:
                    if code == 0 or code == ctype: c += w
                    else: g += w
            s = dict(a=a, b=b, t=t, c=c, g=g, k=k)
            neg[0] += C1(s) < 0; neg[1] += F1(s) < 0; neg[2] += F2(s) < 0
        report('all %d simple graphs on %d vertices: C1, F1, F2 >= 0 (exact)' % (1 << NE, n), neg == [0, 0, 0], 'negatives %s' % neg)

def run_c(here):
    gcc = 'gcc'
    with tempfile.TemporaryDirectory() as d:
        for src, exe in (('radial-cone-upper-end-enumerate-simple.c', 'exh_simple'), ('radial-cone-upper-end-enumerate-class.c', 'exh_class')):
            r = subprocess.run([gcc, '-O2', '-o', os.path.join(d, exe), os.path.join(here, src)], capture_output=True, text=True)
            if r.returncode != 0:
                report('compile %s' % src, False, r.stderr[:200]); return
        r = subprocess.run([os.path.join(d, 'exh_simple'), '7'], capture_output=True, text=True)
        out = r.stdout.strip(); report('C: all simple graphs on 7 vertices, C1, F1, F2 >= 0 (exact)', r.returncode == 0 and 'negC1=0 negF1=0 negF2=0 identity_fail=0' in out, out)
        for m in (5, 6):
            outs = []
            procs = [subprocess.Popen([os.path.join(d, 'exh_class'), str(m), str(i), '4'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) for i in range(4)]
            okc = True; tot = 0
            for pr in procs:
                o, _ = pr.communicate(); line = [l for l in o.splitlines() if l.startswith('DONE')]
                okc &= pr.returncode == 0 and len(line) == 1 and ' negC1 0 negF1 0 negF2 0 ' in line[0]
                if line: tot += int(line[0].split('checked ')[1].split()[0])
            report('C: remaining class with %d internal vertices (%d vertices), %d graphs, C1, F1, F2 >= 0 (exact)' % (m, m + 3, tot), okc)

if __name__ == '__main__':
    check_sign_derivation(); check_identities(); check_tight(); check_AD(); check_isolated_and_star(); check_kernels(); check_cumulant(); check_exhaustive(6)
    if '--c' in sys.argv: run_c(os.path.dirname(os.path.abspath(__file__)))
    print('RESULT: FAILED' if FAIL else 'RESULT: as stated')
    sys.exit(1 if FAIL else 0)
