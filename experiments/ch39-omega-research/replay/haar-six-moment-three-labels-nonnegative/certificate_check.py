"""Exact check of the sample certificates in certificates.json (456 triples of rational unit labels on the 18 circles; all pairs and triples of the nine axis types, with a label in {1,i,j,k}, with repeated classes).
For each triple the file gives a sextic form F with integer coefficients.  From the definition: the 11 labels are the 8 old ones and the 3 new ones, the addresses are a b^-1 for all 121 ordered pairs;
F >= 0 on every address and the Haar mean of F is negative, hence no nonnegative law, symmetric or not after averaging p(a,b) with p(b,a).  Fractions only; reads its own directory only."""
import json, os, sys
from fractions import Fraction as Fr
from math import isqrt
from quat import MON, OLD, O, OT, mul, conj, norm, moment, ev, nev, prim
def is_square(n): return isqrt(n)**2 == n
def check(ls, F):
    lab = OLD+ls
    if any(not is_square(norm(y)) for y in ls): return 'a label is not a rational unit quaternion'
    if any(prim(y) in OT for y in ls): return 'label in O minus T'
    if min(sum(a*b for a, b in zip(F, ev(mul(p, conj(q)))) if a) for p in lab for q in lab) < 0: return 'negative at an address'
    if sum(a*moment(m) for a, m in zip(F, MON) if a) >= 0: return 'mean not negative'
    return None
if __name__ == '__main__':
    D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.json'))); res = [check([tuple(y) for y in d['labels']], d['form']) for d in D]; ok = len(D) == 456 and not any(res)
    print(len(D), 'triples; failed', sum(r is not None for r in res), [r for r in res if r][:3]); print('denominators up to', max(isqrt(norm(y)) for d in D for y in d['labels']))
    good = all(sum(nev(o, [m])[0] for o in O)/24 == moment(m) for m in MON); print('Haar moments as the mean over the 24 octahedral rays', good); ok &= good
    c1 = check([tuple(y) for y in D[0]['labels']], [-x for x in D[0]['form']]); g = (4, 3, 0, 0); H = (1, 1, 1, 1); bad = [sum(a*b for a, b in zip(d['form'], ev(mul(p, conj(q))))) for d in D[:40] for y in [None] for p in OLD+[g, mul(g, H), conj(g), mul(conj(g), H)] for q in OLD+[g, mul(g, H), conj(g), mul(conj(g), H)]]
    n = 14*0+12*12; c2 = all(min(bad[i*n:(i+1)*n]) < 0 for i in range(40)); print('control: -F fails:', c1, ';  no form of the first 40 is nonnegative on the addresses of the four labels g, gh, g^-1, g^-1 h (which carry a law):', c2)
    ok &= c1 is not None and c2; print('RESULT:', 'as stated' if ok else 'FAILED')
