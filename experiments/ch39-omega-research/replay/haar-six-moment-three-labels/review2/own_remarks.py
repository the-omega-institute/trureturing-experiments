"""Third reader: the side remarks of 4.4 and the stored form of the review, with my own code (exact, over Z / Q).
 reads one file: ../review/f_01_13_10_10.json (the second reader's file)."""
import json
import os
import sys
from itertools import product

from own_base import *

ok = True


def check(name, c, info=""):
    global ok
    ok &= bool(c)
    print(("  ok    " if c else "  FAIL  ") + name + ("   " + str(info) if info != "" else ""))


def law(ys):
    A = sorted(addresses(ys))
    r = law_exists(A, exact=True)
    return r[0], len(A), r[1]


# 1. the condition s_x != 0
g = (1, 1)
for e1, e2 in ((0, 1), (0, 2), (1, 2)):
    check("labels (1+i)h^%d, (1+i)h^%d have a law" % (e1, e2), law([label(g, e1), label(g, e2)])[0], law([label(g, e1), label(g, e2)]))
check("1+i alone: no law", not law([label(g, 0)])[0])
n = 0
good = True
for third in ((4, 3), (4, -3), (12, 5), (2, 1), (3, 2), (1, -1)):
    for e in range(3):
        for k in (ONE, QJ):
            y = label(third, e, k)
            good &= law([label(g, 0), label(g, 1), y])[0]
            n += 1
check("with any third label the law stays (%d choices), although two angles are equal" % n, good)

# 2. two labels with s_1 s_2 != 0: no law
ANG = [(2, 1), (-1, 2), (1, 3), (2, -1), (3, 2), (4, 3), (4, -3), (12, 5), (7, 24)]
n = 0
good = True
for a in range(len(ANG)):
    for b in range(a, len(ANG)):
        for e1, e2 in product(range(3), repeat=2):
            for k1, k2 in product((ONE, QJ), repeat=2):
                good &= not law([label(ANG[a], e1, k1), label(ANG[b], e2, k2)])[0]
                n += 1
check("two labels in S*T with s_1 s_2 != 0 never have a law (%d pairs)" % n, good)
# one label
check("one label in S*T with s != 0: no law", not any(law([label(a, e, k)])[0] for a in ANG for e in range(3) for k in (ONE, QJ)))

# 3. removing any label of the two examples
for new in ([(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)], [(4, 3, 0, 0), (7, 1, 7, 1), (17, -7, -7, -17)]):
    L = OLD + new
    res = []
    for t in range(11):
        M = L[:t] + L[t + 1:]
        A = sorted({ray(mul(x, conj(y))) for x in M for y in M})
        res.append(law_exists(A, exact=True)[0])
    check("example %s: law, and none after removing any one of the 11 labels" % (new,), law(new)[0] and not any(res))

# 4. the stored sextic form
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "review", "f_01_13_10_10.json")
D = json.load(open(p))
order = [tuple(m) for m in D["monomial order"]]
co = [Fr(c) for c in D["coefficients"]]
ys = [(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)]
A = sorted(addresses(ys))
S = {ray(mul(label((12, 5), 2), k)) for k in K4}
S |= {ray(conj(a)) for a in S}


def ev(q):
    t = Fr(0)
    for (i, j, k, l), c in zip(order, co):
        t += c * q[0] ** i * q[1] ** j * q[2] ** k * q[3] ** l
    return t / norm(q) ** 3


vals = {a: ev(a) for a in A}
mean = sum(c * Fr(haar192(m), 192) for m, c in zip(order, co))
check("stored form: 84 different monomials, value 1 on the 8 rays of g_1 h^2 K and its inverse, 0 on the other %d" % (len(A) - 8),
      len(set(order)) == 84 and len(S) == 8 and S <= set(A) and all(vals[a] == (1 if a in S else 0) for a in A))
check("its Haar average is -28561/207360", mean == Fr(-28561, 207360), mean)
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
