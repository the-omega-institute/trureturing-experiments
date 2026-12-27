"""Second reader, p1: exact law decision with certificates; positive and negative controls (task: 66 pairs of norm 2, 48 with a law)."""
from itertools import combinations
from math import factorial
from fractions import Fraction
from lawlib import *

R = Report('p1  law decision with verified certificates')

R.head('definitions')
R.ok('84 sextic monomials', len(SEXTIC) == 84 and len(set(SEXTIC)) == 84)
R.ok('eight labels, four coordinate rays, twelve rays of norm 2', (len(set(map(ray, U))), len(set(map(ray, V))), len(N2)) == (8, 4, 12))
R.ok('quaternion table: ij=k, jk=i, ki=j, norm multiplicative on a sample',
     mul(BASIS[1], BASIS[2]) == BASIS[3] and mul(BASIS[2], BASIS[3]) == BASIS[1] and mul(BASIS[3], BASIS[1]) == BASIS[2]
     and nrm(mul((3, -1, 4, 2), (5, 7, -2, 6))) == nrm((3, -1, 4, 2)) * nrm((5, 7, -2, 6)))
# Haar moments: check rotation invariance, which together with total mass 1 characterises the Haar functional on sextics.
# Infinitesimal rotation in the plane (a,b): D = x_a d/dx_b - x_b d/dx_a must have mean zero on every sextic.
inv = True
for a in range(4):
    for b in range(4):
        if a == b:
            continue
        for m in SEXTIC:
            s = Fraction(0)
            if m[b]:
                e = list(m); e[b] -= 1; e[a] += 1
                s += m[b] * haar(tuple(e))
            if m[a]:
                e = list(m); e[a] -= 1; e[b] += 1
                s -= m[a] * haar(tuple(e))
            inv &= (s == 0)
R.ok('Haar means: annihilated by all infinitesimal rotations of R^4', inv)
tot = Fraction(0)
for a in range(4):
    for b in range(4 - a):
        for c in range(4 - a - b):
            d = 3 - a - b - c
            tot += Fraction(6, factorial(a) * factorial(b) * factorial(c) * factorial(d)) * haar((2 * a, 2 * b, 2 * c, 2 * d))
R.ok('Haar mean of |q|^6 is 1', tot == 1)

R.head('positive control: 66 unordered pairs of norm-2 rays')
laws = {}
for g, h in combinations(N2, 2):
    kind, cert = decide(U + (g, h))
    laws[g, h] = kind
yes = [k for k, v in laws.items() if v == 'law']
R.ok('48 pairs have a law, 18 do not (each decision carries a verified certificate)', (len(yes), len(laws) - len(yes)) == (48, 18), (len(yes), len(laws) - len(yes)))
coset = lambda g: frozenset(ray(mul(g, v)) for v in V)
R.ok('the 48 are exactly the pairs in different left cosets gK', all((laws[g, h] == 'law') == (coset(g) != coset(h)) for g, h in laws))
R.ok('left and right cosets of K agree on norm-2 rays', all(coset(g) == frozenset(ray(mul(v, g)) for v in V) for g in N2))

R.head('negative controls')
R.ok('the eight labels alone have no law', decide(U)[0] == 'none')
R.ok('all twelve Hurwitz labels have no law', decide(T)[0] == 'none')
R.ok('all 24 rays of O have a law, and it is the constant weight 1/24',
     (lambda r: r[0] == 'law' and set(r[1].values()) == {Fraction(1, 24)} and len(r[1]) == 24)(decide_rays(sorted(map(ray, O24)))))
wrong = list(HAAR192)
wrong[SEXTIC.index((2, 2, 2, 0))] += 1
R.ok('control: with one Haar moment changed none of the 48 pairs has a law', all(decide(U + k, wrong)[0] == 'none' for k in yes))
badU = ((1, 1, 1, 2),) + U[1:]
keep = {k for k in yes if decide(badU + k)[0] == 'law'}
O_rays = set(map(ray, O24))
fill = {k for k in yes if O_rays <= set(address_set(U[1:] + k))}
R.ok('one old label changed to 1+i+j+2k: 24 of the 48 pairs keep a law, exactly those whose other nine labels already fill O',
     keep == fill and len(keep) == 24, len(keep))
R.ok('control: the 24 rays of O with one ray replaced by (1,1,1,2) have no law, whichever ray is replaced',
     all(decide_rays(sorted((O_rays - {a}) | {(1, 1, 1, 2)}))[0] == 'none' for a in O_rays))
R.ok('control: the 24 rays of O with one ray removed have no law, whichever ray is removed',
     all(decide_rays(sorted(O_rays - {a}))[0] == 'none' for a in O_rays))
R.ok('known four rational labels (4,3,0,0),(1,7,1,7),(4,-3,0,0),(7,1,7,1) have a law (book page)',
     decide(U + ((4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)))[0] == 'law')
R.done()
