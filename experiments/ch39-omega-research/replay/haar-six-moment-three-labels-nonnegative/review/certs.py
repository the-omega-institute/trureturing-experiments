"""The 456 certificates of the first author, evaluated with my toolkit."""
import json, os
from collections import Counter
from tk import *
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certificates.json')))
bad = 0
types = Counter()
for d in D:
    F = d['form']
    ls = [tuple(y) for y in d['labels']]
    assert len(F) == 50 and all(isinstance(t, int) for t in F)
    lab = U8 + ls
    for y in ls:
        r = int(nrm(y) ** .5 + .5)
        assert r * r == nrm(y) and ray(y) not in OT
    vals = {sum(a * b for a, b in zip(F, ev(qmul(p, conj(q)))))
            for p in lab for q in lab}
    mean = sum(a * b for a, b in zip(F, HAAR50))
    if min(vals) < 0 or mean >= 0:
        bad += 1
    # is every label on one of the 18 circles?
    for y in ls:
        a = sorted(abs(t) for t in y)
        on = a[1] == 0 or (a[0] == a[1] and a[2] == a[3])
        assert on, y
    types[len({ray(y) for y in ls})] += 1
print(len(D), "certificates, failures", bad, "distinct labels per triple", dict(types))
print("RESULT:", "as stated" if not bad else "FAILED")
