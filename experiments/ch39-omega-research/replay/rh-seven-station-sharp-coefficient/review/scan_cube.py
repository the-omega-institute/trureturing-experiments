"""All 2^20 vertices of the cube [-tau,tau]^20, each decided exactly (criterion 1 of core.py, pure Python integers).
No symmetry reduction: the reflection is used only as a check of the result.
usage: python3 scan_cube.py <num> <den> <outfile> [nproc]
"""
import sys, time, json
from multiprocessing import Pool
import core as c

P, Q = int(sys.argv[1]), int(sys.argv[2])
OUT = sys.argv[3]
NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 3
LOW = 10                                   # low 10 bits enumerated inside a block


def block(hi):
    base = [2 * Q if a == b else 0 for (a, b) in c.UP]
    for m in range(LOW, 20):
        s = P if (hi >> (m - LOW)) & 1 else -P
        row = c.TKU[m]
        for n in range(21):
            base[n] += s * row[n]
    # start with all low signs -1, Gray code through the low part
    for m in range(LOW):
        row = c.TKU[m]
        for n in range(21):
            base[n] -= P * row[n]
    bad = []
    code = 0
    for g in range(1 << LOW):
        if g:
            m = (g & -g).bit_length() - 1
            code ^= 1 << m
            s = 2 * P if (code >> m) & 1 else -2 * P
            row = c.TKU[m]
            for n in range(21):
                if row[n]:
                    base[n] += s * row[n]
        if not c.three_sum_positive(base):
            bad.append((hi << LOW) | code)
    return hi, bad


def main():
    t0 = time.time()
    bad = []
    done = 0
    with Pool(NPROC) as pool:
        for hi, b in pool.imap_unordered(block, range(1 << (20 - LOW)), chunksize=8):
            bad += b
            done += 1
            if done % 256 == 0:
                print("blocks", done, "/ 1024, bad so far", len(bad), "time %.0f s" % (time.time() - t0), flush=True)
    bad.sort()
    S = set(bad)
    assert len(S) == len(bad)
    refl = set()
    for v in bad:
        w = 0
        for m in range(20):
            if (v >> m) & 1:
                w |= 1 << c.REFL[m]
        refl.add(w)
    print("vertices tested", 1 << 20, " not positive:", len(bad), " reflection-invariant:", refl == S)
    # second exact criterion on the exceptional ones
    k = 0
    for v in bad:
        U = [2 * Q if a == b else 0 for (a, b) in c.UP]
        for m in range(20):
            s = P if (v >> m) & 1 else -P
            for n in range(21):
                U[n] += s * c.TKU[m][n]
        assert not c.three_sum_positive_ldl(U)
        k += 1
    print("second criterion (Bareiss on the 20x20 matrix) confirms", k)
    json.dump({"num": P, "den": Q, "bit": "bit m set <=> eps_m = +tau, pairs in lexicographic order without (0,6)",
               "bad": bad}, open(OUT, "w"))
    print("time %.0f s" % (time.time() - t0))
    print("RESULT: as stated" if refl == S else "RESULT: FAIL")


main()
