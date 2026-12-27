"""A boundary example (exact, fractions only): the three added labels  o = (1+i)/sqrt 2,  y1 = g h,  y2 = g^-1 h  with g = (4+3i)/5, h = (1+i+j+k)/2  carry a
nonnegative symmetric law with rational weights that matches all 84 sextic Haar moments.  The label o is NOT a rational unit quaternion (its ray (1,1,0,0) has norm 2),
so this does not answer the question; it shows that the hypothesis 'no label in O minus T' in the non-existence statement cannot be dropped."""
import itertools
from fractions import Fraction as Fr
from quat import MON84, OLD, mul, conj, norm, prim, moment, nev, O, T
G = (4, 3, 0, 0); H = (1, 1, 1, 1); LAB = {'o': (1, 1, 0, 0), 'y1': mul(G, H), 'y2': mul(conj(G), H)}
c, s = Fr(7, 25), Fr(24, 25)                                     # cos phi, sin phi for g = cos(phi/2) + i sin(phi/2)
def weights():
    """weight of every ordered pair (a, b) of labels, a, b in the 8 old labels and the 3 new ones; symmetric; keyed by the unordered pair"""
    old = {prim(u): u for u in OLD}; p = {}
    def add(a, b, w): k = tuple(sorted((a, b))); p[k] = p.get(k, Fr(0)) + w
    # targets for the address rays: rays y u^-1 (both orders together)
    target = {}
    for r in O:
        target[r] = Fr(1, 24)
    for r in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]: target[r] = (1-c*c/s/s)/24
    # group 0 of O minus T (1+-i, j+-k) is not an address of o: it is replaced by the circles through y1, y2
    for r in [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]: target[r] = Fr(0)
    used = {}
    for r, w in target.items():                                    # T: distribute over the ordered old pairs with a b^-1 = r; O - T: pairs with the label o
        if w == 0: continue
        prs = [(a, b) for a in old for b in old if prim(mul(old[a], conj(old[b]))) == r] if r in T else [(x, y) for u in old for x, y in [('o', u), (u, 'o')] if prim(mul(LAB['o'] if x == 'o' else old[x], conj(LAB['o'] if y == 'o' else old[y]))) == r]
        assert prs, r
        for a, b in prs: used[a, b] = used.get((a, b), Fr(0)) + w/len(prs)
    for l in ('y1', 'y2'):                                         # y u^-1 on the circles {C + S i} and {(C + S i) j}: total 1/(12 sin^2 phi) each
        for u in old:
            r = prim(mul(LAB[l], conj(old[u])))
            if (r[2] == 0 and r[3] == 0) or (r[0] == 0 and r[1] == 0):
                for pr in [(l, u), (u, l)]: used[pr] = used.get(pr, Fr(0)) + 1/(12*s*s)/4/2
    return old, used
def check(old, p):
    q = lambda a: LAB[a] if isinstance(a, str) else old[a]; sym = all(p.get((b, a), Fr(0)) == w for (a, b), w in p.items()); pos = all(w >= 0 for w in p.values()); tot = sum(p.values())
    mom = [sum(w*nev(mul(q(a), conj(q(b))), [m])[0] for (a, b), w in p.items()) for m in MON84]; return sym, pos, tot, sum(x == moment(m) for x, m in zip(mom, MON84))
if __name__ == '__main__':
    old, p = weights(); sym, pos, tot, good = check(old, p); print('ordered pairs with positive weight', sum(w > 0 for w in p.values()), 'smallest weight', min(w for w in p.values() if w > 0)); print('symmetric', sym, ' nonnegative', pos, ' total', tot, ' matching moments', good, 'of 84')
    ok = sym and pos and tot == 1 and good == 84; k = next(k for k in p if 'y1' in k); p2 = dict(p); p2[k] += Fr(1, 1000); p2[k[::-1]] += Fr(1, 1000); bad = check(old, p2); print('control (one weight changed): matching moments', bad[3]); ok = ok and bad[3] < 84
    ok = ok and norm(LAB['o']) == 2; print('RESULT:', 'as stated' if ok else 'FAILED')
