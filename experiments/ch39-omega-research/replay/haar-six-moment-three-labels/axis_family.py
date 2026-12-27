"""Three added rational labels that rotate about coordinate axes which are not all the same: exact test.
Labels g_x h^(e_x), x = 1, 2, 3, with g_x = (a_x + b_x u_x)/c_x a rational rotation about the coordinate axis u_x,
h = (1+i+j+k)/2, e_x in {0, 1, 2}.  Axis patterns (i, j, k), (i, i, j) and (i, j, j); five Pythagorean angles
(4,3), (12,5), (15,8), (7,24), (21,20); the sign of b_1 fixed, both signs of b_2 and b_3; all 27 exponent triples.
A law here means real address weights (signs and asymmetry allowed) satisfying the 84 equations.
Statement checked:  pattern (i, j, k): a law exists exactly when e = (0, 0, 0) and the three angles are pairwise
                    different (240 label sets out of 13500);
                    patterns (i, i, j) and (i, j, j): no law (26100 label sets).
Only the definitions of triples.py are used (law: exact rank comparison over Q).
usage: python3 axis_family.py          (about four minutes)
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, itertools, time
from triples import mul, ray, OLD, law, addresses, OLDADDR

H = {0: (1, 0, 0, 0), 1: (1, 1, 1, 1), 2: (1, -1, -1, -1)}       # h^0, h, h^2 as rays
def rot(a, b, axis):
    q = [a, 0, 0, 0]; q[axis] = b; return tuple(q)
ANG = [(4, 3), (12, 5), (15, 8), (7, 24), (21, 20)]
ok = True
f, n, r = law(OLDADDR); print('eight old labels alone: law', f); ok &= (not f)
assert mul(H[1], H[1]) == (-2, 2, 2, 2) and ray(mul(H[1], H[1])) == H[2]
t0 = time.time(); count = {}; wrong = 0; lines = set()
for axes in [(1, 2, 3), (1, 1, 2), (1, 2, 2)]:
    n = 0; laws = 0
    for (A, B, C) in itertools.product(ANG, repeat=3):
        for es in itertools.product(range(3), repeat=3):
            for sg in itertools.product((1, -1), repeat=3):
                if sg[0] == -1: continue
                gs = [rot(a, s * b, ax) for (a, b), s, ax in zip((A, B, C), sg, axes)]
                labels = [ray(mul(g, H[e])) for g, e in zip(gs, es)]
                if len(set(labels)) < 3: continue
                has, nl, rk = law(addresses(OLD + labels)); n += 1; laws += has
                expect = (axes == (1, 2, 3) and es == (0, 0, 0) and len({A, B, C}) == 3)
                if has != expect:
                    wrong += 1
                    if wrong <= 10: print('NOT AS STATED:', axes, gs, es, '| law', has, '| lines', nl, '| rank', rk, flush=True)
                if has: lines.add((nl, rk))
    count[axes] = (n, laws)
    print('axes', axes, '| label sets', n, '| with a law', laws, '| %.0f s' % (time.time() - t0), flush=True)
print('address lines and rank where a law exists:', sorted(lines))
ok &= (wrong == 0) and count[(1, 2, 3)] == (13500, 240) and count[(1, 1, 2)][1] == 0 and count[(1, 2, 2)][1] == 0
ok &= (count[(1, 1, 2)][0] + count[(1, 2, 2)][0] == 26100)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
