"""Section 5 (the example) and the controls of section 7.1, exact.
The weights are produced by the first author's formulas
(../octahedral_label_example.py); everything about them is evaluated here with
my own toolkit."""
import os, sys
from itertools import combinations
from tk import *
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import octahedral_label_example as A

ok = True


def say(name, cond, extra=""):
    global ok
    ok &= bool(cond)
    print(("ok   " if cond else "FAIL ") + name, extra, flush=True)


old, p = A.weights()
g = (4, 3, 0, 0)
Hq = (1, 1, 1, 1)
LAB = {'o': (1, 1, 0, 0), 'y1': qmul(g, Hq), 'y2': qmul(conj(g), Hq)}
q = lambda a: LAB[a] if isinstance(a, str) else a
allowed = set(U8) | set(LAB.values())
say("all labels used are the 8 old ones or 1+i, gh, g^-1 h",
    all((ray(q(a)) in {ray(u) for u in allowed}) for k in p for a in k))
pos = {k: w for k, w in p.items() if w != 0}
say("96 ordered pairs with positive weight, none negative, symmetric",
    len(pos) == 96 and min(pos.values()) > 0
    and all(p.get((b, a)) == w for (a, b), w in p.items()), len(pos))
say("smallest weight 527/110592, total 1",
    min(pos.values()) == Fr(527, 110592) and sum(pos.values()) == 1,
    min(pos.values()))


def moments(p):
    good = 0
    for i, m in enumerate(MON84):
        s = Fr(0)
        for (a, b), w in p.items():
            x = qmul(q(a), conj(q(b)))
            v = 1
            for j in range(4):
                v *= x[j] ** m[j]
            s += w * Fr(v, nrm(x) ** 3)
        good += s == HAAR84[i]
    return good


say("84 of 84 moments", moments(p) == 84)
k = next(k for k in p if 'y1' in k)
p2 = dict(p)
p2[k] += Fr(1, 1000)
p2[k[::-1]] += Fr(1, 1000)
say("control: one weight changed (both orders)", moments(p2) < 84, moments(p2))
print("       largest weight of an address ray:",
      max(sum(w for (a, b), w in p.items()
              if rayc(qmul(q(a), conj(q(b)))) == r) for r in
          {rayc(qmul(q(a), conj(q(b)))) for a, b in p}), "(modulo inversion)")

TC = sorted({rayc(t) for t in T12})


def has_law(labels):
    s = set()
    for y in labels:
        for u in U8:
            s.add(rayc(qmul(y, conj(u))))
    for a, b in combinations(labels, 2):
        s.add(rayc(qmul(a, conj(b))))
    rows = [ev(r) for r in TC + sorted(s - set(TC))]
    return rankZ(rows) == rankZ(rows + [H192])


four = [g, qmul(g, Hq), conj(g), qmul(conj(g), Hq)]
say("the book's four labels have a signed law", has_law(four))
say("none of the four sub-triples has one",
    not any(has_law(list(t)) for t in combinations(four, 3)))
say("(4+3i)/5, (12+5j)/13, (15+8k)/17 have a signed law",
    has_law([(4, 3, 0, 0), (12, 0, 5, 0), (15, 0, 0, 8)]))
print("RESULT:", "as stated" if ok else "FAILED")
