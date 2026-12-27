"""Second reading, part B: independent check of a certificate by full expansion.
usage: python3 p4_certs.py NAME DIR            NAME in id A1 A2 B C3 I1 I2 I3 I4 I5
1. read DIR/cert_NAME.txt, expand the signed orbit sums with the group described in the note (own code);
2. substitute the 46 address classes (22 for the identity map) and multiply everything out: must be the zero polynomial in (a,b,c,d);
3. Haar mean from the closed form of the sixth moments, compared with  C/192 * N^k * target;
4. controls that must fail.
Integers and dictionaries only (q195.py)."""
import sys, time
from q195 import *

name, folder = sys.argv[1], sys.argv[2]
MAPS = {'id': (ONE, ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'C3': ((1, 1, 1, 1), ONE),
        'I1': (K, ONE), 'I2': (I, K), 'I3': (K, K), 'I4': ((0, 1, 1, 0), ONE), 'I5': (ONE, K)}
ok = True
t0 = time.time()


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, flush=True)


o, v = MAPS[name]
gam = map_lin(o, v)
C, k, rows = read_cert(f'{folder}/cert_{name}.txt')
Gam = gamma_group(gam)
F = expand(rows, Gam)
nterms = sum(len(d) for d in F.values())
degs = {sum(a) for d in F.values() for a in d}
digits = max(len(str(abs(c))) for _, _, c in rows)
print(f'{name}: C = {C}, k = {k}, lines {len(rows)}, longest coefficient {digits} digits, |Gamma| = {len(Gam)}, expanded terms {nterms}, degree in g {sorted(degs)}, q-monomials {len(F)}')
check('F is a sextic form in q', all(sum(b) == 6 and min(b) >= 0 for b in F))
D = 4 if name == 'id' else 8 + 2*k
check('coefficients are forms of degree 8 + 2k in g (4 for the identity map)', degs == {D})
check('C > 0', C > 0)

g = GVAR
h = lin_poly(gam)


def powers(q):
    P = []
    for x in q:
        r = [pconst(1)]
        for _ in range(6):
            r.append(pmul(r[-1], x))
        P.append(r)
    return P


def substitute(F, q):
    """F_g(q(g)) multiplied out"""
    P = powers(q)
    two = {}
    tot = {}
    for b, d in F.items():
        k1, k2 = b[:2], b[2:]
        if (0, k1) not in two:
            two[0, k1] = pmul(P[0][k1[0]], P[1][k1[1]])
        if (1, k2) not in two:
            two[1, k2] = pmul(P[2][k2[0]], P[3][k2[1]])
        m = pmul(two[0, k1], two[1, k2])
        if not m:
            continue
        mi = list(m.items())
        for a, x in d.items():
            for n, y in mi:
                e = (a[0] + n[0], a[1] + n[1], a[2] + n[2], a[3] + n[3])
                tot[e] = tot.get(e, 0) + x*y
    return {e: x for e, x in tot.items() if x}


def addresses(hh, two_labels=True):
    A = [('hurwitz ' + str(t), qconst(t)) for t in sorted(Tset)]
    labels = [('g', g)] + ([('h', hh)] if two_labels else [])
    for n, x in labels:
        for c in U:
            A.append((f'{n} conj{c}', qmul_poly(x, qconst(conj(c)))))
            A.append((f'{c} conj {n}', qmul_poly(qconst(c), qconj_poly(x))))
    if two_labels:
        A.append(('g conj h', qmul_poly(g, qconj_poly(hh))))
        A.append(('h conj g', qmul_poly(hh, qconj_poly(g))))
    return A


addr = addresses(h, name != 'id')
check('number of address classes', len(addr) == (28 if name == 'id' else 46), len(addr))
bad = []
for lab, q in addr:
    if substitute(F, q):
        bad.append(lab)
check('F_g vanishes identically in g on every address class', not bad, bad)

mean = {}
for b, d in F.items():
    w = haar192(b)
    if w:
        mean = padd(mean, d, w)
S1, S2 = S1S2()
target = pconst(1) if name == 'id' else padd(S1, S2, 3)
target = pscale(pmul(ppow(NPOLY, k), target), C)
check('192 * Haar mean of F_g = C N^k (S1 + 3 S2)' if name != 'id' else '192 * Haar mean of F_g = C N^2', mean == target)
if name == 'id':
    check('mean = N^2 / 32', C*32 == 192)
    F1 = {b: d.get((4, 0, 0, 0), 0) for b, d in F.items()}
    F1 = {b: x for b, x in F1.items() if x}
    ex = {(2, 4, 0, 0): 1, (2, 0, 4, 0): 1, (2, 0, 0, 4): 1, (2, 2, 2, 0): -1, (2, 0, 2, 2): -1, (2, 2, 0, 2): -1}
    check('at g = 1 the form is q0^2 (q1^4 + q2^4 + q3^4 - q1^2 q2^2 - q2^2 q3^2 - q3^2 q1^2)', F1 == ex)
print('secs', int(time.time() - t0), flush=True)

# ---- controls: each of these must be detected
print('controls (each must be rejected):')
import copy
al, be, c = rows[len(rows)//2]
rows2 = list(rows)
rows2[len(rows)//2] = (al, be, c + 1)
F2 = expand(rows2, Gam)
hit = [lab for lab, q in addr[12:14] + addr[:12] if substitute(F2, q)]
check('one coefficient changed by 1: some address class is no longer zero', len(hit) > 0, len(hit))
other = {'A1': 'A2', 'A2': 'A1', 'B': 'A1', 'C3': 'A1', 'I1': 'I4', 'I2': 'I1', 'I3': 'I1', 'I4': 'I1', 'I5': 'I1', 'id': 'I5'}[name]
hw = lin_poly(map_lin(*MAPS[other]))
qs = [qmul_poly(hw, qconst(conj(c))) for c in U[:2]] + [qmul_poly(g, qconj_poly(hw))]
hit = [1 for q in qs if substitute(F, q)]
check(f'h replaced by the map {other}: addresses no longer zero', len(hit) > 0, len(hit))
hit = [n for n, q in [('g conj(1)', g), ('g conj(1+i)', qmul_poly(g, qconst((1, -1, 0, 0)))), ('generic (1,2,3,5)', qconst((1, 2, 3, 5))), ('1+i', qconst((1, 1, 0, 0)))] if substitute(F, q)]
check('places that are not addresses: g, g(1-i), 1+2i+3j+5k, 1+i', len(hit) == 4, hit)
F3 = expand(rows, Gam, group_sum=True)
hit = [lab for lab, q in addr[12:16] if substitute(F3, q)]
print('     information: with sums over all group elements instead of orbit sums the substitution', 'fails' if hit else 'also vanishes')
wrong = {}
for b, d in F.items():
    w = haar192(b) + (1 if b == (2, 2, 2, 0) else 0)
    if w:
        wrong = padd(wrong, d, w)
check('one Haar moment changed: mean differs', wrong != target)
if name != 'id':
    check('S1 + 2 S2 instead of S1 + 3 S2: mean differs', mean != pscale(pmul(ppow(NPOLY, k), padd(S1, S2, 2)), C))
print('secs', int(time.time() - t0))
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
