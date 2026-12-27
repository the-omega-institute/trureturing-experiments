"""Three rational labels g_x h^{e_x} (g_x a rotation about the i-axis): which triples carry a law.
For every triple of angles from a list and every choice of e in {0,1,2}^3 the program compares
  (a) the exact rank test over all address lines (signed, asymmetric weights allowed), from triples.py;
  (b) the exact solvability of the coset-uniform symmetric system, from coset_system.py;
  (c) the prediction: a law exists iff the three angles are pairwise different modulo pi and e_1, e_2, e_3 are pairwise different;
and, where a law exists, compares the exact weights of the nine coset classes with the closed formula (floating
point, 1e-12) and checks that at least one exact weight is negative.
Control --break=pred flips the prediction for one pattern and must fail.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, math, cmath, itertools
from fractions import Fraction as Fr
from triples import mul, conj, ray, OLD, law, addresses
from coset_system import solve, P
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + info if info else ''), flush=True)
A5 = (4, 3, 0, 0); A13 = (12, 5, 0, 0); A17 = (15, 8, 0, 0)
ANG = {'5+': A5, '5-': conj(A5), '13+': A13, '13-': conj(A13), '17+': A17, '25+': mul(A5, A5), '5+i': mul(A5, (0, 1, 0, 0))}
def theta(g): return 2 * math.atan2(g[1], g[0])                       # rotation angle about the i-axis
def same_mod_pi(g1, g2):
    # g1 = +- g2 or g1 = +- g2 * i  (exact): cross product of (a,b) vectors or dot product vanishes
    return g1[0]*g2[1] - g1[1]*g2[0] == 0 or g1[0]*g2[0] + g1[1]*g2[1] == 0
def formula(gs, es):
    th = [theta(g) for g in gs]; q = [math.sin(t)**2 for t in th]; s = [math.sin(2*t) for t in th]
    n = [q[1]*s[2] - q[2]*s[1], q[2]*s[0] - q[0]*s[2], q[0]*s[1] - q[1]*s[0]]
    w = cmath.exp(2j * math.pi / 3)
    Pc = sum(s[x] * n[x] * w**es[x] for x in range(3)); Qc = sum(q[x] * n[x] * w**es[x] for x in range(3))
    zeta = 1j * Pc / (8 * (Pc * Qc.conjugate()).imag)                 # Im(P conj Q) = +-(3 sqrt 3 / 2) n1 n2 n3
    out = {}; aT = 0.0; m = 0.0
    for x in range(3):
        beta = n[x] * zeta * w**(-es[x])                 # = b w + b' w^2 with b the total weight of the coset y h K, b' of y h^2 K
        Bx = -2 * beta.real; d = 2 * beta.imag / math.sqrt(3)
        out[(x, 1)] = (Bx + d) / 2 / 4; out[(x, 2)] = (Bx - d) / 2 / 4          # per line (four lines in a coset)
        aT -= 2 * math.cos(2 * th[x]) * Bx; m -= 2 * (1 - q[x]) * (beta * w**es[x]).real
    out['T0'] = (aT + 2 * m) / 3 / 4; out['T1'] = out['T2'] = (aT - m) / 3 / 4          # cosets K, hK, h^2 K, per line
    return out
names = sorted(ANG); nlaw = 0; ntest = 0; mism = []; fdev = 0.0; nneg = 0
for tri in itertools.combinations(names, 3):
    gs = [ANG[t] for t in tri]
    distinct = not (same_mod_pi(gs[0], gs[1]) or same_mod_pi(gs[0], gs[2]) or same_mod_pi(gs[1], gs[2]))
    for es in itertools.product(range(3), repeat=3):
        pred = distinct and len(set(es)) == 3
        if BREAK == 'pred' and tri == tuple(names[:3]) and es == (0, 1, 2): pred = not pred
        labels = [ray(mul(g, P[e])) for g, e in zip(gs, es)]
        full = law(addresses(OLD + labels))[0]
        lab2, sol, info = solve(gs, es)
        ku = sol is not None
        ntest += 1; nlaw += full
        if not (full == ku == pred): mism.append((tri, es, full, ku, pred))
        if ku and pred:
            f = formula(gs, es)
            for kind, tag, wj in sol:
                fdev = max(fdev, abs(float(wj) - (f[tag] if kind == 'L' else f['T%d' % tag])))
            nneg += any(wj < 0 for kind, tag, wj in sol)
check('angles: the label 5+i has the same angle modulo pi as 5+, and 5- does not', same_mod_pi(ANG['5+i'], ANG['5+']) and not same_mod_pi(ANG['5+'], ANG['5-']) and not same_mod_pi(ANG['5+i'], ANG['5-']))
check('full exact test = coset-uniform exact solvability = prediction, on every pattern', not mism, '%d patterns, %d with a law; mismatches %s' % (ntest, nlaw, mism[:3]))
check('closed formula for the coset weights agrees with the exact solution', fdev < 1e-12 and nlaw > 0, 'largest deviation %.2e' % fdev)
check('every exact coset-uniform symmetric law has a negative weight', nneg == nlaw, '%d of %d' % (nneg, nlaw))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
