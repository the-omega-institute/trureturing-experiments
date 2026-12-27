"""Three added rational labels: exact census of small denominators.
Labels: the eight old labels 1 +- i +- j +- k and three further rays g, h, t with integer coordinates whose squared
norm is a perfect square n^2 (so that g/n is a rational unit quaternion), n <= D, the twelve Hurwitz lines left out
(a label on such a line adds no address line).
A law (real weights on ordered pairs of labels, signs and asymmetry allowed) realising the Haar sixth moment exists
iff the vector of the 84 Haar moments lies in the span of the moment vectors of the address lines x conj(y).
The test is an exact rank comparison over Q (python-flint), the same as in census.py for two labels.
Symmetry: the 96 maps x -> o x conj(o) v (o in the 24 lines of the octahedral group, v in {1, i, j, k}) keep the old
labels as a set of lines and act on address sets by conjugation, so they keep the answer.  The rays are split into
orbits; a triple is tested with its first label equal to the representative of the lowest orbit it meets.
usage: python3 triples.py D [first_orbit last_orbit]      (orbit indices from 0, last exclusive)"""
import sys, time
from itertools import product, combinations
from math import gcd, isqrt
from flint import fmpq, fmpq_mat

def mul(p, q):
    a, b, c, d = p; e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def conj(p): return (p[0], -p[1], -p[2], -p[3])
def ray(p):
    g = 0
    for x in p: g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x: return p if x > 0 else tuple(-y for y in p)
OLD = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
MONO = [m for m in product(range(7), repeat=4) if sum(m) == 6]
def dfact(n):
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def haar(m):
    if any(x % 2 for x in m): return 0
    r = 1
    for x in m: r *= dfact(x - 1)
    return r                                    # 192 times the Haar moment
B = [haar(m) for m in MONO]
_col = {}
def col(q):
    c = _col.get(q)
    if c is None:
        c = [q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3] for m in MONO]   # norm^3 times the moment vector
        _col[q] = c
    return c
def law(rays):
    """exact test: is the Haar vector in the span of the moment vectors of these address lines?"""
    rays = sorted(rays); n = len(rays); cols = [col(q) for q in rays]
    A = fmpq_mat(84, n, [cols[j][i] for i in range(84) for j in range(n)])
    Ab = fmpq_mat(84, n + 1, [(cols[j][i] if j < n else B[i]) for i in range(84) for j in range(n + 1)])
    ra = A.rank()
    return ra == Ab.rank(), n, ra
def addresses(labels):
    return {ray(mul(x, conj(y))) for x in labels for y in labels}
OLDADDR = frozenset(addresses(OLD))
_side = {}
def side(x):
    """address lines between the label x and the old labels (both orders)"""
    s = _side.get(x)
    if s is None:
        s = frozenset(ray(mul(x, conj(u))) for u in OLD) | frozenset(ray(mul(u, conj(x))) for u in OLD)
        _side[x] = s
    return s
def cross(x, y):
    q = mul(x, conj(y)); return (ray(q), ray(conj(q)))
def law3(g, h, t):
    A = set(OLDADDR); A |= side(g); A |= side(h); A |= side(t)
    A.update(cross(g, h)); A.update(cross(g, t)); A.update(cross(h, t)); A.add((1, 0, 0, 0))
    return law(A)

def rational_rays(D):
    out = set()
    for p in product(range(-D, D + 1), repeat=4):
        s = sum(x*x for x in p)
        if s == 0: continue
        n = isqrt(s)
        if n*n == s and n <= D:
            r = ray(p)
            if sum(x*x for x in r) == s: out.add(r)          # primitive vectors only
    hur = {ray(p) for p in product((-1, 0, 1), repeat=4) if sum(x*x for x in p) in (1, 4)}
    return sorted(out - hur, key=lambda r: (sum(x*x for x in r), r)), hur
# the 96 maps
OCT = sorted({ray(p) for p in product((-1, 0, 1), repeat=4) if sum(x*x for x in p) in (1, 2, 4)})
V = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
MAPS = [(o, v) for o in OCT for v in V]
def act(m, x):
    o, v = m; return ray(mul(mul(mul(o, x), conj(o)), v))

if __name__ == '__main__':
    D = int(sys.argv[1])
    ok = True
    assert len(MONO) == 84 and len(OCT) == 24 and len(MAPS) == 96 and len(OLDADDR) == 12
    # controls --------------------------------------------------------------------------------
    f, n, r = law(OLDADDR); print('eight old labels alone: law', f, '| lines', n, '| rank', r); ok &= (not f)
    e = (0, 1, 1, 0); g0 = mul(e, OLD[0]); h0 = mul(mul(e, g0), conj(e))
    f2 = law(addresses(OLD + [g0, h0]))[0]
    f3, n3, r3 = law3(ray(g0), ray(h0), (3, 4, 0, 0))
    print('octahedral pair: law', f2, '| the same pair with a third label (4+3i... as ray (3,4,0,0)): law', f3, '| lines', n3); ok &= f2 and f3
    # the four rational labels of the known construction: g, g h, g^-1, g^-1 h with g = (4+3i)/5, h = (1+i+j+k)/2
    g = (4, 3, 0, 0); h = (1, 1, 1, 1)
    four = [ray(g), ray(mul(g, h)), ray(conj(g)), ray(mul(conj(g), h))]
    f4, n4, r4 = law(addresses(OLD + four))
    print('known four rational labels', four, ': law', f4, '| lines', n4, '| rank', r4); ok &= f4
    for sub in combinations(four, 3):
        f, n, r = law3(*sub)
        chk = law(addresses(OLD + list(sub)))
        print('   three of the four', sub, ': law', f, '| lines', n, '| rank', r, '| direct address computation agrees:', chk == (f, n, r)); ok &= (chk == (f, n, r))
    # census ----------------------------------------------------------------------------------
    R, hur = rational_rays(D)
    Rset = set(R)
    print('rational rays with denominator <=', D, ':', len(R), '| by denominator:',
          {n: sum(1 for r in R if sum(x*x for x in r) == n*n) for n in range(1, D + 1) if any(sum(x*x for x in r) == n*n for r in R)})
    orbit_of = {}; reps = []
    for r in R:
        if r in orbit_of: continue
        orb = {act(m, r) for m in MAPS}
        assert orb <= Rset, 'orbit leaves the set'
        for x in orb: orbit_of[x] = len(reps)
        reps.append(r)
    sizes = [sum(1 for x in R if orbit_of[x] == i) for i in range(len(reps))]
    print('orbits under the 96 maps:', len(reps), '| sizes:', sizes)
    lo = int(sys.argv[2]) if len(sys.argv) > 3 else 0
    hi = int(sys.argv[3]) if len(sys.argv) > 3 else len(reps)
    tested = 0; found = []; t0 = time.time(); minlines = 99; maxrankgap = None
    for i in range(lo, hi):
        g = reps[i]
        rest = [x for x in R if orbit_of[x] >= i and x != g]
        for a in range(len(rest)):
            h = rest[a]
            for b in range(a + 1, len(rest)):
                t = rest[b]
                f, n, r = law3(g, h, t)
                tested += 1
                if n < minlines: minlines = n
                if f: found.append((g, h, t, n, r)); print('LAW FOUND:', g, h, t, '| lines', n, '| rank', r, flush=True)
        print('orbit', i, 'rep', g, 'done | triples so far', tested, '| laws so far', len(found), '| %.0f s' % (time.time() - t0), flush=True)
    print('triples tested:', tested, '| with a law:', len(found), '| fewest address lines met:', minlines)
    print('RESULT:', 'controls as expected' if ok else 'CONTROL FAILED', '| census: no law' if not found else '| census: %d laws' % len(found))
    sys.exit(0 if ok else 1)
