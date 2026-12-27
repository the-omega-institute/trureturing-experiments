"""Replay for waist-gap-budget-21.md (Section 30.6.3 of the book, the budget-21 missing arc).

Words start at a signed coordinate pole, use exactly two body-diagonal letters 13 +- 2i +- 2j +- 2k
(squared norm 181) and the six letters 1 +- 2u (squared norm 5); free proper signed coordinate
permutations are moved to the start.  The program enumerates the whole denominator-181 shell, splits
its labelled edges into the cycles of the non-backtracking walk, counts the possible first-descent
endpoints from the target w = (0, 32039, -6840)/181^2, lists the admissible middle lengths, and
replays the witness words for costs 20 and 22 and for the equal-denominator control point.  It also
checks the rational inequalities of the zero-clock separation bound.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/waist-gap-budget-21.py
"""
import sys as _sys

_SEEN = {}
_FAILED = []


def expect(condition, label):
    """Count one check.  Print a line the first time a label is met; record failures."""
    good = bool(condition)
    first = label not in _SEEN
    _SEEN[label] = _SEEN.get(label, 0) + 1
    if not good:
        _FAILED.append(label)
        print("FAIL " + label)
    elif first:
        print("ok   " + label)
    return good


def finish():
    total = sum(_SEEN.values())
    print("checks by label: %d labels, %d evaluations" % (len(_SEEN), total))
    if _FAILED:
        print("FAIL %d of %d checks" % (len(_FAILED), total))
        _sys.exit(1)
    print("PASS %d checks" % total)


from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

p = 181
basis = [(1,0,0), (0,1,0), (0,0,1)]
axes = [tuple(s*x for x in v) for v in basis for s in (1,-1)]
A = [(1, tuple(2*x for x in v)) for v in axes]
B = [(13, v) for v in product((-2,2), repeat=3)]
poles = {(*v,1) for v in axes}

def cross(u, v):
    return tuple(u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in range(3))

def numerator(q, v):
    a, b = q
    n = a*a + sum(x*x for x in b)
    c = cross(b, v)
    d = cross(b, c)
    return tuple(n*x+2*(a*y+z) for x,y,z in zip(v,c,d)), n

def turn(q, v):
    x, n = numerator(q, v[:3])
    d = n*v[3]
    g = gcd(*x, d)
    return (*(a//g for a in x), d//g)

def replay(seed, word):
    for q in word:
        seed = turn(q, seed)
    return seed

def reduced(word):
    return all(b != (a^1) for a,b in zip(word,word[1:]))

def layer(points, gates):
    return {turn(q,v) for q in gates for v in points}

def root(v):
    e = 0
    while v[3]%5 == 0:
        v, = (u for q in A if (u:=turn(q,v))[3]*5 == v[3])
        e += 1
    expect(v[3] == p, 'v[3] == p')
    return v, e

isotropic = [v for v in product(range(5),repeat=3)
             if any(v) and sum(x*x for x in v)%5 == 0]
expect(len(isotropic) == 24, 'len(isotropic) == 24')
expect(all(sum(all(x%5 == 0 for x in numerator(q,v)[0]) for q in A) == 1
           for v in isotropic), 'all(sum(all(x%5 == 0 for x in numerator(q,v)[0]) for q in A) == 1 for v in isotropic)')

a,b = 756*745+65*144, 65*745-756*144
expect((a,b) == (180*3181,-19*3181), '(a,b) == (180*3181,-19*3181)')
j = (0,1,0,1)
w = turn((a,(b,0,0)), j)
expect(w == (0,32039,-6840,p*p), 'w == (0,32039,-6840,p*p)')

shell = set()
for x in range(-p,p+1):
    r = isqrt(p*p-x*x)
    for y in range(-r,r+1):
        n = p*p-x*x-y*y
        z = isqrt(n)
        if z*z == n and gcd(x,y,z,p) == 1:
            shell.update((x,y,t,p) for t in {z,-z})

edges = {v: {i:u for i,q in enumerate(A) if (u:=turn(q,v)) in shell}
         for v in shell}
expect(all(len(row)==2 for row in edges.values()), 'all(len(row)==2 for row in edges.values())')
step = {}
for v,row in edges.items():
    for i,u in row.items():
        expect(edges[u][i^1] == v, 'edges[u][i^1] == v')
        nxt, = edges[u].keys()-{i^1}
        step[v,i] = (u,nxt)
expect(set(step) == set(step.values()), 'set(step) == set(step.values())')
todo = set(step)
cycles = []
while todo:
    start = min(todo)
    state = start
    index = {}
    while state in todo:
        todo.remove(state)
        v,_ = state
        expect(v not in index, 'v not in index')
        index[v] = len(index)
        state = step[state]
    expect(state == start, 'state == start')
    cycles.append(index)
histogram = sorted(Counter(map(len,cycles)).items())
expect((len(shell),histogram) == (1080,[(45,48)]), '(len(shell),histogram) == (1080,[(45,48)])')

left, right, reverse_counts = [], [], []
prefix = poles
for h in range(3):
    starts = layer(prefix,B)
    expect(all(v[3] == p*5**h for v in starts), 'all(v[3] == p*5**h for v in starts)')
    left.append({root(v) for v in starts})
    prefix = {v for v in layer(prefix,A) if v[3] == 5**(h+1)}
tail = {w}
for s in range(6):
    targets = {u for u in layer(tail,B) if u[3]%p == 0 and u[3]%(p*p) != 0}
    reverse_counts.append(len(targets))
    right.append({root(v) for v in targets})
    tail = layer(tail,A)
expect(reverse_counts[:4] == [0,0,0,8], 'reverse_counts[:4] == [0,0,0,8]')

def offsets(h,s):
    for c in cycles:
        for v,d in left[h]:
            if v in c:
                for u,e in right[s]:
                    if u in c:
                        yield d+e+(c[u]-c[v])%len(c), len(c)

progressions = sorted(set(offsets(0,3)))
expect(progressions == [(g,45) for g in (15,19,21,24,28,30)], 'progressions == [(g,45) for g in (15,19,21,24,28,30)]')
parity_minima = tuple(min(b+n*m for b,m in progressions for n in (0,1)
                         if (b+n*m)%2 == r) for r in (0,1))
expect(parity_minima == (24,15), 'parity_minima == (24,15)')
hits = [((h,s),sum(g<=17 and (17-g)%m==0 for g,m in offsets(h,s)))
        for h in range(3) for s in range(3,6-h)]
expect(hits == [((0,3),0),((0,4),0),((0,5),0),((1,3),0),((1,4),6),((2,3),6)], 'hits == [((0,3),0),((0,4),0),((0,5),0),((1,3),0),((1,4),6),((2,3),6)]')
expect(all(d==h and h+e<17 for (h,s),k in hits
           for _,d in left[h] for _,e in right[s]), 'all(d==h and h+e<17 for (h,s),k in hits for _,d in left[h] for _,e in right[s])')

def gates(indices):
    return [A[i] for i in indices]

m15 = [1,4,0,0,5,2,0,2,0,0,4,0,3,1,2]
m17 = [5,0,0,3,0,0,5,0,2,1,3,1,1,2,5,3,5]
control = [0,4,1,1,5,3,1,3,1,1,4,1,2,0,3,0,0]
expect(all(reduced(m) for m in (m15,m17,control)), 'all(reduced(m) for m in (m15,m17,control))')
first, last = (13,(-2,-2,2)), (13,(-2,-2,-2))
seed = (0,-1,0,1)
expect(replay(seed,[first]+gates([0,1]+m15)+[last]+gates([3,5,3])) == w, 'replay(seed,[first]+gates([0,1]+m15)+[last]+gates([3,5,3])) == w')
expect(replay(seed,gates([5,2])+[(13,(-2,2,2))]+gates(m17)+[last]+gates([0,0,4])) == w, 'replay(seed,gates([5,2])+[(13,(-2,2,2))]+gates(m17)+[last]+gates([0,0,4])) == w')
v = replay(j,[B[-1]]+gates(control)+[B[-1]])
expect(v == (-29404,-7023,-12624,p*p), 'v == (-29404,-7023,-12624,p*p)')
gram = F(w[2],w[3])**2
expect(gram == F(46785600,1073283121), 'gram == F(46785600,1073283121)')

T = 10**18
expect(p*(1-F(1,T))>F(361,2) and p/(1-F(1,T))<F(363,2), 'p*(1-F(1,T))>F(361,2) and p/(1-F(1,T))<F(363,2)')
expect(F(11,4)**5 < 180 and F(8,3)**50 > 3*182*T, 'F(11,4)**5 < 180 and F(8,3)**50 > 3*182*T')
loss = F(10**6*(182*50**2+10),13*T)
gain = F(25,528)-loss
expect(gain > F(1,22), 'gain > F(1,22)')
err2 = max((r-s)**2 + F((25*t-9*r-16*s)**2,144)
           for r,s,t in product((-1,1),repeat=3))
expect(err2 == F(25,6)**2, 'err2 == F(25,6)**2')
D = p*p*5**21
expect(gain*F(2*abs(w[2]),w[3]) > 4*F(25,6*2000), 'gain*F(2*abs(w[2]),w[3]) > 4*F(25,6*2000)')
expect(gain/D > 4*F(25,6*400*D), 'gain/D > 4*F(25,6*400*D)')
print("shell and directed periods",len(shell),histogram)
print("cost g+3 progressions",progressions)
print("unrestricted even and odd minima",parity_minima)
print("g=17 directed matches",hits)
print("g=17 minimum norm-five costs with and without free reduction",22,20)
print("equal-denominator control",v)
print("Gram determinant, D, squared error amplification",gram,D,err2)
print("rational clock gain lower bound",gain)

# Values printed in the book.
expect(reverse_counts[:3] == [0, 0, 0], 'reverse from w: no norm-181 descent before three norm-5 letters')
expect(not reduced([0, 1] + m15) and len([0, 1] + m15) == 17 and reduced(m17) and len(m17) == 17, 'both witnesses have 17 middle letters; only the cost-22 middle is reduced')
expect(0 + len([0, 1] + m15) + 3 == 20 and 2 + len(m17) + 3 == 22, 'witness costs 20 (cancellation allowed) and 22 (reduced middle)')
expect(min(h + s for (h, s), k in hits if k) + 17 == 22, 'a reduced middle of length 17 forces head plus tail at least 5, cost at least 22')
expect(len(control) == 17 and gcd(*v[:3], v[3]) == 1 and v[3] == w[3] and v[2] != 0, 'control point uses only the 17-letter middle, same least denominator 181^2, nonzero k coordinate')
expect(D == 181**2 * 5**21, 'D = 181^2 5^21')

finish()
