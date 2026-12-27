"""Second reading, part C: exhaustive exact census with the decision routine of p6 (kernel of the address matrix, own code).
usage: python3 p7_census.py int BOUND [names]     all integer rays with |coordinate| <= BOUND, representatives and the identity map
       python3 p7_census.py all96                 all 96 maps on the 40 rays with coordinates 0, 1, -1
       python3 p7_census.py fp P [names]          all rays of P^3(F_P) with N != 0 (ranks over F_P; information only, not over the reals)"""
import sys, time
from itertools import product
from flint import fmpz_mat, nmod_mat
from q195 import *

t0 = time.time()
ok = True
H = [haar192(m) for m in MONO6]
REPS = {'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'id': (ONE, ONE)}


def monos(q):
    P = [[1, x, x*x, x**3, x**4, x**5, x**6] for x in q]
    return [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]


ROWT = [monos(t) for t in sorted(Tset)]


def rows_for(g, h, two=True):
    M = list(ROWT)
    for x in ((g, h) if two else (g,)):
        for c in U:
            q = mul(x, conj(c))
            M.append(monos(q))
            M.append(monos(conj(q)))
    if two:
        q = mul(g, conj(h))
        M.append(monos(q))
        M.append(monos(conj(q)))
    return M


def law(g, h, two=True):
    """H in the rational row space of the address matrix: rank test with an extra row (rows are q^m, not divided by |q|^6: a positive factor)"""
    M = rows_for(g, h, two)
    return fmpz_mat(M).rank() == fmpz_mat(M + [H]).rank()


def coset(g):
    return frozenset(ray(mul(g, w)) for w in V)


def predicted(L, g):
    r = ray(g)
    return r in Wset and ray(lin_apply(L, r)) not in coset(r)


mode = sys.argv[1]
if mode == 'int':
    B = int(sys.argv[2])
    names = sys.argv[3:] or list(REPS)
    R = sorted({ray(p) for p in product(range(-B, B + 1), repeat=4) if any(p)})
    print('integer rays with |coord| <=', B, ':', len(R))
    for n in names:
        L = map_lin(*REPS[n])
        got = {g for g in R if law(g, lin_apply(L, g), n != 'id')}
        want = {g for g in R if predicted(L, g)}
        good = got == want
        ok &= good
        print('ok  ' if good else 'FAIL', n, 'rays with a law', len(got), 'as predicted', good, f'[{int(time.time() - t0)}s]', flush=True)
elif mode == 'all96':
    R = sorted({ray(p) for p in product((-1, 0, 1), repeat=4) if any(p)})
    tot = 0
    count = {}
    for o, v in ALLMAPS:
        L = map_lin(o, v)
        got = {g for g in R if law(g, lin_apply(L, g))}
        want = {g for g in R if predicted(L, g)}
        ok &= got == want
        tot += len(R)
        count[len(got)] = count.get(len(got), 0) + 1
    print('ok  ' if ok else 'FAIL', 'all 96 maps on', len(R), 'rays:', tot, 'decisions; number of maps by number of rays with a law', count, f'[{int(time.time() - t0)}s]')
elif mode == 'fp':
    p = int(sys.argv[2])
    names = sys.argv[3:] or ['C3', 'A1', 'A2', 'B', 'id']
    pts = [(1, b, c, d) for b in range(p) for c in range(p) for d in range(p)] + [(0, 1, c, d) for c in range(p) for d in range(p)] + [(0, 0, 1, d) for d in range(p)] + [(0, 0, 0, 1)]
    pts = [q for q in pts if norm(q) % p]
    EV = [i for i, m in enumerate(MONO6) if m[0] % 2 == 0]      # forms even under conjugation suffice (average the law over q -> conj q)

    def ev(q):
        P = []
        for x in q:
            x %= p
            r = [1]
            for _ in range(6):
                r.append(r[-1]*x % p)
            P.append(r)
        return [P[0][MONO6[i][0]]*P[1][MONO6[i][1]]*P[2][MONO6[i][2]]*P[3][MONO6[i][3]] % p for i in EV]
    TT = [ev(t) for t in sorted(Tset)]
    HE = [H[i] % p for i in EV]
    canon = lambda q: tuple(x*pow(next(y % p for y in q if y % p), -1, p) % p for x in q)
    for n in names:
        L = map_lin(*REPS[n])
        got = set()
        for g in pts:
            h = lin_apply(L, g)
            M = list(TT)
            for x in ((g, h) if n != 'id' else (g,)):
                for c in U:
                    M.append(ev(mul(x, conj(c))))
            if n != 'id':
                M.append(ev(mul(g, conj(h))))
            if nmod_mat(len(M), len(EV), [t for r in M for t in r], p).rank() == nmod_mat(len(M) + 1, len(EV), [t for r in M + [HE] for t in r], p).rank():
                got.add(canon(g))
        want = {canon(g) for g in Wset if predicted(L, g)}
        good = got == want
        print('ok  ' if good else 'DIFF', f'F_{p} {n}: {len(pts)} rays with N != 0, solvable {len(got)}, expected {len(want)}, equal {good}', '' if good else sorted(got - want)[:12], f'[{int(time.time() - t0)}s]', flush=True)
        ok &= good
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
