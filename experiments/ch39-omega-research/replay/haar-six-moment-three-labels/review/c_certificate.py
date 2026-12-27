"""Second reading, part C: own exact check of nonnegative-certificate.json (copied next to this file).
A sextic F with F > 0 on every address ray and Haar mean < 0 excludes every law with nonnegative weights.
Monomial order of the file: exponent vectors of degree 6 in lexicographic order (0,0,0,6), (0,0,1,5), ..., (6,0,0,0).
F is evaluated as a polynomial with integer coefficients at the integer ray; only the sign and size matter.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, os, json
from fractions import Fraction as Fr
from base import *
HERE = os.path.dirname(os.path.abspath(__file__)); ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
LEX = sorted(MON); assert LEX[0] == (0, 0, 0, 6) and LEX[-1] == (6, 0, 0, 0) and len(LEX) == 84
D = json.load(open(os.path.join(HERE, 'nonnegative-certificate.json')))
check('two records', sorted(D) == ['13-10-10', '5-10-26'])
want = {'13-10-10': [(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)], '5-10-26': [(4, 3, 0, 0), (7, 1, 7, 1), (17, -7, -7, -17)]}
def value(c, q):
    t = 0
    for ci, m in zip(c, LEX):
        if ci: t += ci * q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3]
    return t                                            # numerator; divide by denominator * |q|^6
for name in sorted(D):
    rec = D[name]; den = rec['denominator']; c = rec['numerators']
    labels = [tuple(l) for l in rec['labels']]
    check('%s: labels as in the note' % name, labels == want[name])
    check('%s: 84 integer numerators, positive denominator' % name, len(c) == 84 and all(isinstance(x, int) for x in c) and den > 0)
    A = address_rays(list(OLD) + labels)
    vals = {r: Fr(value(c, r), den * n2(r)**3) for r in A}
    mean = sum(ci * haar_moment(m) for ci, m in zip(c, LEX)) / den
    check('%s: positive on all %d address rays' % (name, len(A)), min(vals.values()) > 0, 'smallest value %.6f, largest %.1f' % (float(min(vals.values())), float(max(vals.values()))))
    check('%s: Haar mean negative' % name, mean < 0, mean)
    check('%s: Haar mean equals the printed -191999989/192000000' % name, mean == Fr(-191999989, 192000000))
    # the pairing identity: for the signed law of the note sum mu(r) F(r) = mean(F)
    import a_existence_core as core
    mu = core.signed_law(name)
    check('%s: sum of (signed law) x F equals the mean of F (so the pairing is set up correctly)' % name, sum(w * vals[r] for r, w in mu.items()) == mean)
    # controls
    check('%s: control, -F is not positive on the address rays' % name, min(-v for v in vals.values()) < 0)
    four = [(4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)]
    B4 = address_rays(list(OLD) + four)
    check('%s: control, F is not positive on the address rays of the four known labels (they have a nonnegative law)' % name, min(value(c, r) for r in B4) <= 0)
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
