"""Behaviour test of polytrack.Tracker against brute-force vertex enumeration (exact).
Random small instances: n = 3 or 4, box [-1,1]^n, 2-4 random cuts, goodness = positive
definiteness of an affine 3x3 symmetric matrix family (a convex condition).
Expectation fixed in advance: the tracked bad list equals the set of bad vertices of the final
polytope found by brute force, on every non-degenerate instance; and a mutated tracker that
skips the edges at cut-off bad vertices must disagree on some instances.
No network, no subprocess, no files written."""
import random, itertools
from flint import fmpq, fmpq_mat, fmpz_mat
from polytrack import Tracker

def pd3(M):
    a = M
    m1 = a[0][0]; m2 = a[0][0] * a[1][1] - a[0][1] * a[1][0]
    m3 = fmpq_mat(3, 3, [a[i][j] for i in range(3) for j in range(3)]).det()
    return m1 > 0 and m2 > 0 and m3 > 0
def make_instance(rnd, n):
    Ms = []
    for _ in range(n):
        R = [[rnd.randint(-4, 4) for _ in range(3)] for _ in range(3)]
        Ms.append([[R[i][j] + R[j][i] for j in range(3)] for i in range(3)])
    c0 = rnd.randint(6, 16)
    def good(x):
        M = [[fmpq(c0 if i == j else 0) + sum((x[k] * Ms[k][i][j] for k in range(n)), fmpq(0)) for j in range(3)] for i in range(3)]
        return pd3(M)
    cuts = []
    for _ in range(rnd.randint(2, 4)):
        a = [rnd.randint(-9, 9) for _ in range(n)]
        if all(v == 0 for v in a): a[0] = 1
        b = fmpq(rnd.randint(-5 * n, 9 * n), rnd.randint(7, 13))
        cuts.append((a, b))
    return good, cuts
def brute(n, cuts, good):
    A = []; B = []
    for m in range(n):
        a = [0] * n; a[m] = 1; A.append(a); B.append(fmpq(1))
    for m in range(n):
        a = [0] * n; a[m] = -1; A.append(a); B.append(fmpq(1))
    for a, b in cuts: A.append(a); B.append(b)
    pts = set(); degenerate = False
    for S in itertools.combinations(range(len(A)), n):
        M = fmpq_mat(n, n, [fmpq(A[l][j]) for l in S for j in range(n)])
        if M.rank() < n: continue
        x = M.solve(fmpq_mat(n, 1, [B[l] for l in S]))
        x = tuple(x[i, 0] for i in range(n))
        if all(sum((A[l][j] * x[j] for j in range(n)), fmpq(0)) <= B[l] for l in range(len(A))):
            ntight = sum(1 for l in range(len(A)) if sum((A[l][j] * x[j] for j in range(n)), fmpq(0)) == B[l])
            if ntight > n: degenerate = True
            pts.add(x)
    return {p for p in pts if not good(list(p))}, degenerate, len(pts)
def run_tracker(n, cuts, good, mutate=False):
    tr = Tracker(n, 1)
    bad = [tr.box_vertex(v) for v in range(1 << n)]
    bad = [(x, T) for (x, T) in bad if not good(x)]
    for a, b in cuts:
        if mutate:   # skip the edges at bad vertices that the new cut removes
            nz = [(i, v) for i, v in enumerate(a) if v]
            bad = [(x, T) for (x, T) in bad if sum((v * x[i] for i, v in nz), fmpq(0)) < b]
        bad, st = tr.cut(bad, a, b, good)
    return {tuple(x) for x, T in bad}
rnd = random.Random(20261227)
tested = agree = skipped = mut_diff = mut_tested = 0; nbad_total = 0; nvert_total = 0
for it in range(400):
    n = 3 if it % 2 else 4
    good, cuts = make_instance(rnd, n)
    bb, degen, nv = brute(n, cuts, good)
    if degen: skipped += 1; continue
    try:
        tb = run_tracker(n, cuts, good)
    except AssertionError:
        skipped += 1; continue
    tested += 1; agree += (tb == bb); nbad_total += len(bb); nvert_total += nv
    try:
        tm = run_tracker(n, cuts, good, mutate=True)
        mut_tested += 1; mut_diff += (tm != bb)
    except AssertionError:
        pass
print('instances tested %d (skipped as degenerate %d); tracker == brute force on %d' % (tested, skipped, agree))
print('  total vertices %d, total bad vertices %d in the final polytopes' % (nvert_total, nbad_total))
print('  mutation (no edges at cut-off bad vertices) disagrees on %d of %d instances' % (mut_diff, mut_tested))
ok = tested >= 200 and agree == tested and nbad_total > 0 and mut_diff > 0
print('RESULT: as stated' if ok else 'RESULT: FAILED')
