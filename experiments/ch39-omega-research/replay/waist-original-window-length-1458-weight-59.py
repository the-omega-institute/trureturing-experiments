#!/usr/bin/env python3
# Integer-only checks for the lag-363 original observation window at L = 1458, w = 59, c = 3:
# no realizing word has at most 4 ones in every 7 consecutive positions (partial result; see the note
# waist-original-window-length-1458-weight-59.md).
# A(j) = 3 + 4(7-j) for 1 <= j <= 6 and A(j) = 3 for 7 <= j <= 363.
# One line per check; the last line is "RESULT: as stated" or "RESULT: FAILED" (exit 1).
# Check 9 compiles waist-original-window-length-1458-weight-59-cert.c (same directory) with gcc into a temporary directory and runs it
# (about 4 minutes).
import itertools, os, re, subprocess, sys, tempfile
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
L, W, C, WIN = 1458, 59, 3, 363
def A(d):
    return C + 4 * (7 - d) if d <= 6 else C
OK = []
def report(name, ok, detail):
    print("[%s] %s: %s" % ("PASS" if ok else "FAIL", name, detail), flush=True)
    OK.append(bool(ok))

# 1. counting identities
short = sum(A(d) for d in range(1, 7)); win = 3 * (WIN - 6); tot = comb(W, 2); far = tot - short - win
report("1 counts", (short, win, tot, far, 2 * far, 2 * short - W) == (102, 1071, 1711, 538, 1076, 145),
       "short pairs %d, window pairs %d, all pairs %d, far pairs %d, unobserved lag sum %d, need sum v = %d"
       % (short, win, tot, far, 2 * far, 2 * short - W))

# 2. L1: some 7-window holds >= 4 points
s1 = 7 * W; s2 = 2 * sum((7 - d) * A(d) for d in range(1, 7))
report("2 L1", s1 == 413 and s2 == 854 and s2 > 2 * s1 and s2 <= 3 * s1,
       "sum n = %d, sum n(n-1) = %d > %d = 2*sum n, so some 7-window has >= 4 points; "
       "the bound 3*sum n = %d does not exclude 4" % (s1, s2, 2 * s1, 3 * s1))

# Four occurrences on the circle, cyclic gaps G_i >= 364 summing to 1458 (10 gap tuples).
GT = [g for g in itertools.product(range(364, 367), repeat=4) if sum(g) == L]
def loads(members, G, cap=WIN):
    """Exact lag counts of all cross pairs between four placed point sets (cyclic distance <= cap)."""
    u = [0, G[0], G[0] + G[1], G[0] + G[1] + G[2]]
    pts = [[(u[i] + x) % L for x in members[i]] for i in range(4)]
    ld = {}
    for i in range(4):
        for j in range(i + 1, 4):
            for p in pts[i]:
                for q in pts[j]:
                    d = (p - q) % L; d = min(d, L - d)
                    if 7 <= d <= cap:
                        ld[d] = ld.get(d, 0) + 1
    return ld
def four_copies_feasible(S, lagcap=3):
    for G in GT:
        ld = loads([S] * 4, G)
        if max(ld.values(), default=0) <= lagcap:
            return True, G
    return False, None

# 3. run-of-4 lemma: at most 3 blocks contain four consecutive integers
f, _ = four_copies_feasible((0, 1, 2, 3))
m363 = min(loads([(0, 1, 2, 3)] * 4, G).get(363, 0) for G in GT)
report("3 run-of-4 lemma", len(GT) == 10 and not f and m363 >= 6,
       "%d gap tuples; every one puts >= %d pairs on lag 363 (> 3), so <= 3 blocks contain 0,1,2,3" % (len(GT), m363))

# 4. L3: every 4-shape of diameter <= 11 lies in <= 3 blocks; first failure of the method
bad = []
for c in range(3, 12):
    for a, b in itertools.combinations(range(1, c), 2):
        if four_copies_feasible((0, a, b, c))[0]:
            bad.append((0, a, b, c))
first = None
for c in range(12, 20):
    fe = [(0, a, b, c) for a, b in itertools.combinations(range(1, c), 2) if four_copies_feasible((0, a, b, c))[0]]
    if fe:
        first = (c, fe); break
report("4 L3 (diameter <= 11)", not bad and first is not None,
       "165 shapes, none can sit in 4 blocks; method stops at diameter %d (%d lag-feasible shapes, e.g. %s)"
       % (first[0], len(first[1]), first[1][0]) if first else "no feasible shape found up to 19")

# 5. dense-window families F(l,k): blocks with k points in an l-window, 2k-l >= 4, at most 3 blocks
FAMS = [(6, 5), (7, 6), (8, 6), (8, 7), (9, 7), (10, 7), (9, 8), (10, 8)]
NL = 11; LAG0 = 353      # cross lags between consecutive members lie in 353..363 (packed, 3 bits each)
M4 = sum(4 << (3 * i) for i in range(NL))
def pair_vec(X, Y, g):
    v = 0
    for x in X:
        for y in Y:
            d = g + y - x
            if 7 <= d <= WIN:
                assert LAG0 <= d
                v += 1 << (3 * (d - LAG0))
    return v
def nonconsecutive_far(l):
    # pairs between members two apart are at cyclic distance >= 364 for every gap tuple
    return all(min((G[i] + G[(i + 1) % 4] + y - x) % L, L - (G[i] + G[(i + 1) % 4] + y - x) % L) > WIN
               for G in GT for i in range(4) for x in range(l) for y in range(l))
def family_feasible(l, k):
    mem = list(itertools.combinations(range(l), k))
    vec = {g: [[pair_vec(X, Y, g) for Y in mem] for X in mem] for g in (364, 365, 366)}
    for G in GT:
        v0, v1, v2, v3 = vec[G[0]], vec[G[1]], vec[G[2]], vec[G[3]]
        for a in range(len(mem)):
            for b in range(len(mem)):
                s1 = v0[a][b]
                if s1 & M4: continue
                for c in range(len(mem)):
                    s2 = s1 + v1[b][c]
                    if s2 & M4: continue
                    for d in range(len(mem)):
                        s3 = s2 + v2[c][d]
                        if s3 & M4: continue
                        if not (s3 + v3[d][a]) & M4:
                            return True
    return False
famres = [(l, k, 2 * k - l >= 4, nonconsecutive_far(l), family_feasible(l, k)) for l, k in FAMS]
report("5 families", all(r[2] and r[3] and not r[4] for r in famres),
       "four members infeasible for " + ", ".join("(%d,%d)" % (l, k) for l, k, _, _, fe in famres if not fe))

# 6. run lengths
combos = [t for t in itertools.combinations_with_replacement(range(7, 11), 3) if sum(x - 7 for x in t) <= 3]
report("6 run lengths", 11 - 7 > 3 and len(combos) == 7,
       "a run of 11 has 4 > 3 pairs on lag 7, so runs have length <= 10; three runs of length >= 7: %s" % combos)

# 7. dual certificate arithmetic for "every 7-window holds <= 4 points"
DEN, Z, DELTA = 117, 8, 38
Y = {1: 158, 2: 150, 3: 154, 4: 166, 5: 174, 6: 190, 7: 91, 8: 67, 9: 31, 11: 4, 15: 8}
obj = sum(A(d) * y for d, y in Y.items()) + 3 * Z; need = DEN * (2 * short - W)
report("7 dual arithmetic", obj - need == DELTA and all(Y[d] >= 0 for d in Y if d >= 7) and Z >= 0,
       "objective %d/117, need %d/117, Delta = %d/117 < 1" % (obj, need, obj - need))

# 8. independent enumeration of the blocks with at most 8 points (Python)
def py_blocks(nmax, kmax):
    sizes = [0] * (nmax + 1); minsl = None; cands = {}
    def rec(p, ac):
        nonlocal minsl
        n = len(p); sizes[n] += 1
        sh = sum(ac.get(d, 0) for d in range(1, 7))
        r4 = any(p[i + 3] - p[i] == 3 for i in range(n - 3))
        sl = sum(Y.get(d, 0) * c for d, c in ac.items()) + Z * r4 - DEN * (2 * sh - n)
        minsl = sl if minsl is None else min(minsl, sl)
        if sl <= DELTA:
            cands[tuple(p)] = sl
        if n == nmax:
            return
        for g in range(1, 7):
            q = p[-1] + g
            nac = dict(ac); ok = True
            for x in p:
                nac[q - x] = nac.get(q - x, 0) + 1
                if nac[q - x] > A(q - x): ok = False
            if ok and 1 + sum(1 for x in p if q - x <= 6) <= kmax:
                rec(p + [q], nac)
    rec([0], {})
    return sizes, minsl, cands
NSMALL = 8
psz, pmin, pc = py_blocks(NSMALL, 4)

# 9. the certificate program (C, integer arithmetic)
TMP = tempfile.TemporaryDirectory()
src = os.path.join(HERE, "waist-original-window-length-1458-weight-59-cert.c"); exe = os.path.join(TMP.name, "k4cert_check")
subprocess.run(["gcc", "-O2", "-o", exe, src], check=True)
args = [exe, "3", "4", str(DEN), str(Z), str(DELTA)] + ["%d:%d" % kv for kv in sorted(Y.items())]
dump = os.path.join(TMP.name, "k4cert_cands.txt")
r = subprocess.run(args, capture_output=True, text=True, env=dict(os.environ, DUMP=dump))
out = r.stdout
def grab(pat):
    m = re.search(pat, out); return m.groups() if m else None
p1 = grab(r"part1: blocks (\d+) max_points (\d+) max_diameter (\d+) min_slack (-?\d+) negative (\d+) candidates (\d+)")
sz = grab(r"part1 sizes:([ \d]+)")
p2 = grab(r"part2: search_nodes (\d+) multisets (\d+) identity_failures (\d+)")
p3 = grab(r"part3: control target .* multisets found (\d+)")
csizes = [int(x) for x in sz[0].split()] if sz else []
ccands = {}
if os.path.exists(dump):
    for line in open(dump):
        s, rest = line.split(":"); ccands[tuple(int(x) for x in rest.split())] = int(s)
small_c = {k: v for k, v in ccands.items() if len(k) <= NSMALL}
same_small = csizes[:NSMALL] == psz[1:NSMALL + 1] and small_c == pc and pmin == 0
report("8 small blocks re-enumerated", same_small,
       "sizes 1..%d: %s; min slack %d; %d candidates of size <= %d, equal to the C list"
       % (NSMALL, psz[1:], pmin, len(pc), NSMALL))
cert_ok = (r.returncode == 0 and p1 and int(p1[3]) == 0 and int(p1[4]) == 0 and int(p1[2]) < WIN
           and p2 and int(p2[1]) == 0 and int(p2[2]) == 0 and p3 and int(p3[0]) >= 1)
report("9 K<=4 certificate", cert_ok,
       ("%s blocks (max %s points, max diameter %s), min slack %s, %s candidates; %s search nodes, %s multisets; "
        "positive control finds %s" % (p1[0], p1[1], p1[2], p1[3], p1[5], p2[0], p2[1], p3[0]))
       if (p1 and p2 and p3) else "could not parse output, exit %d" % r.returncode)

# 10. control: a corrupted dual (Y6 = 189, Delta = 31) must be rejected
bad_args = [exe, "3", "4", str(DEN), str(Z), "31"] + ["%d:%d" % (d, (189 if d == 6 else y)) for d, y in sorted(Y.items())]
rb = subprocess.run(bad_args, capture_output=True, text=True, env=dict(os.environ, STOP_ON_NEG="1"))
report("10 control: corrupted dual", rb.returncode == 1 and "stopped at first negative" in rb.stdout,
       "exit %d, %s" % (rb.returncode, "negative slack found" if "stopped at first negative" in rb.stdout else "no negative slack reported"))

# 11. control: with lag cap 10 instead of 3 the run-of-4 argument must break (9 must still hold)
fc, Gc = four_copies_feasible((0, 1, 2, 3), lagcap=10)
f9, _ = four_copies_feasible((0, 1, 2, 3), lagcap=9)
report("11 control: corrupted lag cap", fc and not f9,
       "cap 10 admits four copies of 0,1,2,3 (gaps %s), cap 9 does not" % (Gc,))

# 12. where the block method stops: an integral block multiset for "every 7-window <= 5 points"
#     that meets every intra-block condition used above (found by a MILP, checked here exactly)
WIT = [((0, 1, 2, 3), 2), ((0, 4, 6, 8), 1), ((0, 4, 5, 9), 1), ((0, 1, 2, 5), 1), ((0, 2, 3, 5), 2),
       ((0, 1, 2, 7), 1), ((0, 3, 4, 6, 7, 9, 10), 1), ((0, 1, 2, 3, 4), 1),
       ((0, 1, 2, 4, 6, 12, 15, 16, 17, 20), 1), ((0, 1, 3, 4, 5), 1)]
blocks = [B for B, m in WIT for _ in range(m)]
prof = {}; inside = lambda B, t, l: sum(1 for x in B if t <= x < t + l)
for B in blocks:
    for x, y in itertools.combinations(B, 2):
        prof[y - x] = prof.get(y - x, 0) + 1
gaps_ok = all(1 <= B[i + 1] - B[i] <= 6 for B in blocks for i in range(len(B) - 1))
kmax = max(inside(B, t, 7) for B in blocks for t in range(B[0] - 6, B[-1] + 1))
shape_cnt = {}
for B in blocks:
    for S in {(s[1] - s[0], s[2] - s[0], s[3] - s[0]) for s in itertools.combinations(B, 4) if s[3] - s[0] <= 11}:
        shape_cnt[S] = shape_cnt.get(S, 0) + 1
fam_cnt = [sum(1 for B in blocks if any(inside(B, t, l) >= k for t in range(B[0] - l + 1, B[-1] + 1))) for l, k in FAMS]
w_ok = (gaps_ok and sum(len(B) for B in blocks) == W and all(prof.get(d, 0) == A(d) for d in range(1, 7))
        and all(prof.get(d, 0) <= 3 for d in range(7, WIN + 1)) and max(shape_cnt.values()) <= 3
        and max(fam_cnt) <= 3 and kmax == 5)
report("12 K=5 block-level witness", w_ok,
       "%d blocks, %d points, short profile %s, internal lags 7..363 <= %d, every 4-shape of diameter <= 11 in <= %d blocks, "
       "families <= %d, max 7-window %d; the block conditions alone cannot exclude K = 5"
       % (len(blocks), sum(len(B) for B in blocks), [prof.get(d, 0) for d in range(1, 7)],
          max(prof.get(d, 0) for d in range(7, WIN + 1)), max(shape_cnt.values()), max(fam_cnt), kmax))

TMP.cleanup()
print("RESULT: as stated" if all(OK) else "RESULT: FAILED", flush=True)
sys.exit(0 if all(OK) else 1)
