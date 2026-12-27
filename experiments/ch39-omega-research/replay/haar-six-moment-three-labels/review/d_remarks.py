"""Second reading: small exact checks used in the review.
 1. example 1 and 2: removing any one of the eleven labels (not only a new one) leaves no law.
 2. the hypothesis s_x != 0 cannot be dropped from 'no law': with g = 1+i two labels 1+i, (1+i)h already give a law.
 3. the four labels of the book, the octahedral pair and the counts quoted in section 8 of the note.
 4. printed only: a one-parameter family in the wider set S T with irrational third label, where the necessary equations (1)-(4) are solvable but no law exists.
Nothing is read or written.  Last line: RESULT: as stated / RESULT: FAILED"""
import sys
from fractions import Fraction as Fr
from math import lcm
from base import *
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
P = (1 << 61) - 1
def int_row(r):
    d = 1
    for t in r: d = lcm(d, Fr(t).denominator)
    return [int(t * d) for t in r]
def law(labels):
    """exact ranks modulo a 61-bit prime; a positive answer is confirmed over Q"""
    A = address_rays(labels); M = [int_row(moment_vector(r)) for r in A]
    r0 = rank_mod(M, P); r1 = rank_mod(M + [int_row(HAAR)], P)
    if r0 == r1:
        cons, rk, w, free = solve_exact([moment_vector(r) for r in A], HAAR); assert cons and rk == r0
    return r0 == r1, len(A), r0
def is_new(l): return l not in OLD
sets = {'set 1': [(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)], 'set 2': [(4, 3, 0, 0), (7, 1, 7, 1), (17, -7, -7, -17)]}
for name, new in sets.items():
    L = list(OLD) + new; res = [law(L[:t] + L[t+1:]) for t in range(11)]
    check('%s: removing any one of the eleven labels leaves no law' % name, not any(r[0] for r in res), [r[1:] for r in res])
g = (1, 1, 0, 0); gh = ray(qmul(g, H)); ghh = ray(qmul(g, HP[2]))
for new, txt in (([g, gh], '1+i, (1+i)h'), ([g, ghh], '1+i, (1+i)h^2'), ([gh, ghh], '(1+i)h, (1+i)h^2'), ([g], '1+i alone')):
    print('         labels', txt, new, 'law, rays, rank:', law(list(OLD) + new))
check('with s_x = 0 for two labels a law exists although only two labels are added', law(list(OLD) + [g, gh])[0])
check('hence with a third arbitrary label a law exists although two angles agree', law(list(OLD) + [g, gh, (4, 3, 0, 0)])[0])
four = [(4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)]
res = [law(list(OLD) + four)] + [law(list(OLD) + four[:t] + four[t+1:]) for t in range(4)]
check('the four labels of the book: law, 62 rays, rank 57; no three of them have a law', res[0] == (True, 62, 57) and not any(r[0] for r in res[1:]), res)
check('octahedral pair 1+i, 1+j of the book: law on 24 rays', law(list(OLD) + [(1, 1, 0, 0), (1, 0, 1, 0)])[:2] == (True, 24))
from math import comb
check('counts of section 8', comb(32, 3) * 6 == 29760 and comb(7, 3) * 27 == 945 and sum(comb(n, 2) for n in (487, 439, 415, 319, 223, 127, 95)) == 388327)
for (a, b) in ((2, 1), (3, 1), (3, 2)):
    y1 = (a, b, 0, 0); y2 = ray(qmul(y1, I)); y3 = ray(qmul(qmul(qbar(y1), (1, 1, 0, 0)), J))
    print('         labels g, g i, conj(g)(1+i) j for g = %d+%di:' % (a, b), (y1, y2, y3), 'law, rays, rank:', law(list(OLD) + [y1, y2, y3]), '| g, conj(g)(1+i) j only:', law(list(OLD) + [y1, y3]))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
