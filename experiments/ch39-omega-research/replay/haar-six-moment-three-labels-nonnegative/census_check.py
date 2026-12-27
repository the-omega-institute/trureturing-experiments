"""Exact checks of the census of all rational unit labels with odd denominator part n <= 13 (census.rs, census_kernels.rs).
Reads census_laws.txt and census_circuits.txt from its own directory, writes nothing.
 1. the 1560 right K-classes (6240 rays) are enumerated again;  2. the 160 triples with a signed law are exactly the predicted ones (one left axis, three right axes, angles distinct mod 180);
 3. every one of them has a law over Q;  4. every dependent set of address columns found modulo the prime p = 1073741789 is dependent over Q, so 'Haar column outside the span modulo p' is an
 exact exclusion for those triples too;  5. random triples and all triples from the 36 classes on the coordinate-axis circles are tested again with rational rank computations."""
import ast, itertools, os, random, sys, time
from fractions import Fraction as Fr
from math import isqrt
from quat import *
from flint import fmpz_mat
HERE = os.path.dirname(os.path.abspath(__file__)); OK = True
def report(name, cond, extra=''):
    global OK
    OK = OK and bool(cond); print(('ok   ' if cond else 'FAIL ') + name, extra, flush=True)
K = E; HAAR = [int(192*moment(m)) for m in MON]; TCL = sorted({key(t) for t in T})
def cls(q): return min(prim(mul(q, k)) for k in K)
def classes(N):
    out = {}
    for n in range(3, N+1, 2):
        S = set()
        for tot, par in ((n*n, None), (4*n*n, 1)):
            L = isqrt(tot)
            for a in range(0, L+1):
                if par and a % 2 == 0: continue
                for b in range(-isqrt(tot-a*a), isqrt(tot-a*a)+1):
                    if par and b % 2 == 0: continue
                    r = tot-a*a-b*b; M = isqrt(r)
                    for c in range(-M, M+1):
                        if par and c % 2 == 0: continue
                        d = isqrt(r-c*c)
                        if d*d != r-c*c or (par and d % 2 == 0): continue
                        for q in {(a, b, c, d), (a, b, c, -d)}:
                            if prim(q) == q: S.add(cls(q))
        for q in S: out[q] = n
    return out
def columns(ls):
    s = {key(mul(y, conj(u))) for y in ls for u in OLD} | {key(mul(a, conj(b))) for a, b in itertools.combinations(ls, 2)}; return TCL+sorted(s-set(TCL))
def has_law(ls):
    """signed address law over Q?  (rank of the address columns equals the rank with the Haar column)"""
    rays = columns(ls); A = [ev(r) for r in rays]; r1 = fmpz_mat(len(A), 50, [x for r in A for x in r]).rank(); A.append(HAAR); r2 = fmpz_mat(len(A), 50, [x for r in A for x in r]).rank(); return r1 == r2, len(rays), r1
def axis_type(q):
    """(n, m, tan(phi/2) modulo right multiplication by K) if q lies on one of the 18 circles and not in O, else None"""
    for n in range(3):
        for m in range(3):
            for k in K:
                r = mul(mul(q, conj(k)), conj(PW[(n-m) % 3]))
                if any(r[1+a] for a in range(3) if a != n) or r[0] == 0 or r[1+n] == 0 or abs(r[0]) == abs(r[1+n]): continue
                t = Fr(r[1+n], r[0]); return n, m, max(t, -1/t)
    return None
def predicted(ty): return None not in ty and len({t[0] for t in ty}) == 1 and len({t[1] for t in ty}) == 3 and len({t[2] for t in ty}) == 3
if __name__ == '__main__':
    t0 = time.time(); C = classes(13); cnt = {n: sum(v == n for v in C.values()) for n in range(3, 14, 2)}; report('classes', len(C) == 1560 and cnt == {3: 36, 5: 90, 7: 168, 9: 324, 11: 396, 13: 546}, cnt)
    order = sorted(C, key=lambda q: (C[q], q)); orb = {}; reps = []
    for q in order:
        if q in orb: continue
        for o in O: orb.setdefault(cls(mul(mul(o, q), conj(o))), len(reps))
        reps.append(q)
    report('orbits of the octahedral group', len(reps) == 73)
    laws = [[tuple(x) for x in ast.literal_eval(l[l.index('[['):l.index(']]')+2])] for l in open(os.path.join(HERE, 'census_laws.txt'))]; found = {(l[0], frozenset(l[1:])) for l in laws}
    ax = {q: axis_type(q) for q in order}; A = [q for q in order if ax[q]]; pred = set()
    for oi, r in enumerate(reps):
        if not ax[r]: continue
        for h, t in itertools.combinations([q for q in A if orb[q] >= oi and q != r], 2):
            if predicted([ax[r], ax[h], ax[t]]): pred |= {(r, frozenset((prim(mul(h, a)), prim(mul(t, b))))) for a in K for b in K}
    report('the triples with a signed law are the predicted ones', len(laws) == len(found) == 160 and found == pred, f'({len(found)} found, {len(pred)} predicted, {len(A)} classes on the 18 circles)')
    report('each of them has a law over Q', all(has_law(l)[0] for l in laws)); n = bad = 0
    for line in open(os.path.join(HERE, 'census_circuits.txt')):
        rays = [tuple(r) for r in ast.literal_eval(line.split(' ', 1)[1])]; n += 1; bad += fmpz_mat(len(rays), 50, [x for r in rays for x in ev(r)]).rank() >= len(rays)
    report('dependent sets modulo p are dependent over Q', n == 3227 and bad == 0, f'({n} sets)')
    rnd = random.Random(20261227); allr = [prim(mul(q, k)) for q in order for k in K]; wrong = law = 0; N1 = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
    for _ in range(N1):
        ls = rnd.sample(allr, 3); ty = [axis_type(q) for q in ls]; got = has_law(ls)[0]; wrong += got != predicted(ty); law += got
    report('random triples of rays, rational ranks', wrong == 0, f'({N1} triples, {law} with a law)'); wrong = law = num = 0
    for tr in itertools.combinations(A, 3):
        ls = [tr[0], prim(mul(tr[1], rnd.choice(K))), prim(mul(tr[2], rnd.choice(K)))]; got = has_law(ls)[0]; num += 1; wrong += got != predicted([ax[q] for q in tr]); law += got
    report('all triples of the classes on the 18 circles, one choice of representatives', wrong == 0, f'({num} triples, {law} with a law)')
    g = (4, 3, 0, 0); four = [g, mul(g, H), conj(g), mul(conj(g), H)]; report('control: the four labels g, gh, g^-1, g^-1 h have a law, three of them do not', has_law(four)[0] and not has_law(four[:3])[0])
    report('control: (4+3i)/5, (12+5j)/13, (15+8k)/17 have a signed law', has_law([(4, 3, 0, 0), (12, 0, 5, 0), (15, 0, 0, 8)])[0]); print(f'{time.time()-t0:.1f}s'); print('RESULT:', 'as stated' if OK else 'FAILED')
