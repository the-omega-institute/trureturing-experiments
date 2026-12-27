"""The special cases of the census for odd parts n <= 13, exact, Python +
flint, in the convention of section 7.1: two labels of one class and one of
another (first class = orbit representative), three labels of one class, one or
two labels in K.  Counts the dependent ones without law (note: 27080) and laws."""
import os, re, sys, time
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'census5_py.py')).read()
head, tail = src.split("for i, r in enumerate(reps):\n    lst =", 1)
exec(head.replace("int(sys.argv[1]) if len(sys.argv) > 1 else 5", "int(sys.argv[1]) if len(sys.argv) > 1 else 13"))
t0 = time.time()
prs = list(combinations(K4, 2))
for i, r in enumerate(reps):
    treat([r, qmul(r, K4[1]), qmul(r, K4[2])], (LA[r],), 'ggg')
    for a, b in prs:
        treat([a, b, r], (LA[r],), '11g')
        treat([ONE, qmul(r, a), qmul(r, b)], (LA[r],), '1gg')
    for h in order:
        if h != r:
            for a, b in prs:
                treat([qmul(r, a), qmul(r, b), h], (LA[r], LA[h]), 'ggh')
            if orb[h] >= i:
                for a in K4:
                    for b in K4:
                        treat([ONE, qmul(r, a), qmul(h, b)], (LA[r], LA[h]), '1gh')
    print(f"orbit {i} rep {r} {time.time()-t0:.0f}s", file=sys.stderr, flush=True)
print("classes", len(order), "orbits", len(reps))
for k, v in sorted(st.items()):
    print("  ", *k, v)
dep = sum(v for k, v in st.items() if k[1] == 'dependent, no law')
print("cases", sum(st.values()), " dependent without law", dep, " laws", len(laws))
print("supports of relations", len(mine), "sizes",
      dict(sorted(Counter(len(s) for s in mine).items())),
      "of which in census_circuits.txt:", len(mine & pub))
print("RESULT:", "as stated" if dep == 27080 and not laws and mine <= pub else "CHECK")
