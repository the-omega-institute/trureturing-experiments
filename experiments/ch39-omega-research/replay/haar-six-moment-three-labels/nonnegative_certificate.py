"""No law with nonnegative weights: exact check of dual certificates.
A sextic form P = sum c_m x^m that is positive on every address line and has negative Haar mean excludes every
law with nonnegative weights on the label set: pairing the 84 equations with c gives
    mean(P) = sum over ordered pairs p(x, y) P(x conj(y)) / |x conj(y)|^6 >= 0,  a contradiction.
nonnegative-certificate.json holds, for each label set, the 84 integer numerators of c (common denominator 10^6,
monomials in the order of triples.MONO).  Default run: exact check with fractions (standard library and
python-flint through triples.py only).
  --make        recompute the certificates with a floating-point linear program (needs numpy and scipy), round, and
                rewrite the json; the check above is what counts.
Controls that must fail:  --break=sign (use -P)   --break=labels (same forms on the known four labels, which do
have a nonnegative law)   --break=coef (one coefficient changed by a large amount)
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, json, os
from fractions import Fraction as Fr
from triples import mul, conj, ray, OLD, addresses, col, B, MONO
HERE = os.path.dirname(os.path.abspath(__file__)); JS = os.path.join(HERE, 'nonnegative-certificate.json')
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
DEN = 10**6
h = (1, 1, 1, 1); h2 = (1, -1, -1, -1); P = {0: (1, 0, 0, 0), 1: h, 2: h2}
lab = lambda g, e: ray(mul(g, P[e]))
A5 = (4, 3, 0, 0); A13 = (12, 5, 0, 0)
SETS = {'13-10-10': [lab(A13, 0), lab(A5, 1), lab(conj(A5), 2)], '5-10-26': [lab(A5, 0), lab(conj(A5), 1), lab(A13, 2)]}
FOUR = [ray(A5), lab(A5, 1), ray(conj(A5)), lab(conj(A5), 1)]
def nsq(r): return sum(x*x for x in r)
def exact(labels, c):
    A = sorted(addresses(OLD + labels))
    mean = sum(ci * Fr(bi, 192) for ci, bi in zip(c, B))
    vals = [sum(ci * Fr(x, nsq(q)**3) for ci, x in zip(c, col(q))) for q in A]
    return mean, min(vals), len(A)
def make():
    import numpy as np
    from scipy.optimize import linprog
    out = {}
    for name, labels in SETS.items():
        A = sorted(addresses(OLD + labels)); n = len(A)
        E = np.array([[x / float(nsq(q))**3 for x in col(q)] for q in A], dtype=float)
        Hm = np.array(B, dtype=float) / 192.0
        cost = np.zeros(85); cost[-1] = -1.0                       # maximise delta: E c >= delta, mean = -1
        r = linprog(cost, A_ub=np.hstack([-E, np.ones((n, 1))]), b_ub=np.zeros(n), A_eq=np.hstack([Hm.reshape(1, 84), np.zeros((1, 1))]),
                    b_eq=[-1.0], bounds=[(-1e4, 1e4)] * 84 + [(None, None)], method='highs')
        assert r.status == 0 and r.x[-1] > 1e-6, 'no certificate found'
        out[name] = {'labels': [list(l) for l in labels], 'denominator': DEN, 'numerators': [int(round(v * DEN)) for v in r.x[:84]]}
    json.dump(out, open(JS, 'w'), indent=1)
    print('wrote', JS)
if __name__ == '__main__':
    if '--make' in sys.argv: make()
    D = json.load(open(JS)); ok = True
    assert len(MONO) == 84
    for name, labels in SETS.items():
        rec = D[name]
        ok &= ([list(l) for l in labels] == rec['labels'])
        c = [Fr(x, rec['denominator']) for x in rec['numerators']]
        if BREAK == 'sign': c = [-x for x in c]
        if BREAK == 'coef': c[0] -= 10**6
        use = FOUR if BREAK == 'labels' else labels
        mean, mn, n = exact(use, c)
        good = mean < 0 and mn > 0; ok &= good
        print(('[ok]     ' if good else '[FAILED] ') + name, '| labels', use, '| address lines', n, '| Haar mean of P = %s (%.6f)' % (mean, float(mean)),
              '| smallest value on an address line = %.6f' % float(mn))
    print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
