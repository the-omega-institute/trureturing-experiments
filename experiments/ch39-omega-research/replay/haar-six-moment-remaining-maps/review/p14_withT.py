"""Second reading, side check: the pairs left out by p12_pairs2.py, where one new label g lies on one of the twelve Hurwitz rays T and h is any
integer ray with |coord| <= BOUND.  The theorem is not concerned: gamma(T) = T, so g in T forces h in T, and that case has no law.
What is recorded here is only the scope of the census.  Exact ranks over Q.   usage: python3 p14_withT.py BOUND"""
import sys, time
from flint import fmpz_mat
from q195 import *

t0 = time.time()
BD = int(sys.argv[1])
H = [haar192(m) for m in MONO6]
R = sorted({ray(p) for p in product(range(-BD, BD + 1), repeat=4) if any(p)})


def vec(q):
    P = [[1, x, x*x, x**3, x**4, x**5, x**6] for x in q]
    return [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]


def law(labels):
    A = [vec(q) for q in sorted({ray(mul(x, conj(y))) for x in labels for y in labels})]
    return fmpz_mat(A).rank() == fmpz_mat(A + [H]).rank()


ok = not law(U) and law(U + [(1, 1, 0, 0), (1, 0, 1, 0)])
inT = [(g, h) for g in sorted(Tset) for h in sorted(Tset) if law(U + [g, h])]
print('both labels on Hurwitz rays:', len(Tset)**2, 'ordered pairs, with a law:', len(inT))
ok &= not inT
for name, S in (('g on an old label ray (g in U)', sorted(Uset)), ('g in V = {1, i, j, k}', V)):
    got = [(g, h) for g in S for h in R if h not in Tset and law(U + [g, h])]
    print(name, ':', len(S)*(len(R) - 12), 'pairs, with a law:', len(got), sorted({norm(h) for g, h in got}), got[:4])
    ok &= not got                                      # g in U is the case of a single new label
print('secs', int(time.time() - t0))
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
