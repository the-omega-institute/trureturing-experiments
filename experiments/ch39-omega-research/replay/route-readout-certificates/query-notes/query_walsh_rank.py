"""Check the two-sided trigram moment ranks and optionally the first 10,000 tabulated zeros."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import sys

signs = tuple(product((-1, 1), repeat=3))
labels = tuple(product(signs, repeat=2))
axis_masks = (0, 1, 2, 4)
one = Counter(a ^ b for a, b in product(axis_masks, repeat=2))
two = Counter(a ^ b for a, b in product(one, repeat=2))
assert sorted(one.values()) == [2] * 6 + [4]
assert len(one) ** 2 == 49 and len(two) ** 2 == 64

def character(mask, sign):
    return prod(s for k, s in enumerate(sign) if mask & (1 << k))

def moments(counts):
    total = sum(counts.values())
    return {(i,j): Fraction(sum(counts[s,t]*character(i,s)*character(j,t)
                                for s,t in labels), total)
            for i,j in product(range(8), repeat=2)}

bias = {g: 2 + character(7, g[0]) for g in labels}
coeff = moments(bias)
assert {m:v for m,v in coeff.items() if v} == {(0,0): 1, (7,0): Fraction(1,2)}
print('one query rank',len(one)**2,'two queries rank',len(two)**2,'hidden bias',coeff[7,0])

if len(sys.argv) > 1:
    from hashlib import sha256
    from flint import arb, ctx
    raw = Path(sys.argv[1]).read_bytes()
    assert sha256(raw).hexdigest() == '3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632'
    ctx.prec = 128
    rates = [4*arb(p).log()/arb.pi() for p in (2,3)]
    counts = Counter()
    for row in raw.splitlines()[:10000]:
        g = arb(row.strip().decode(), '0.000000003')
        boxes = [(g*r).floor() for r in rates]
        assert all(b.is_exact() for b in boxes)
        counts[tuple(signs[int(b.unique_fmpz())%8] for b in boxes)] += 1
    coeff = moments(counts)
    seen = {k:v for k,v in coeff.items() if k != (0,0) and all(i in one for i in k)}
    hidden = {k:v for k,v in coeff.items() if 7 in k}
    distance = sum(one[i]*one[j]*v*v for (i,j),v in seen.items())/256
    print('support', len(counts), 'visible nonzero',sum(bool(v) for v in seen.values()),
          'hidden nonzero',sum(bool(v) for v in hidden.values()))
    for name, entries in [('largest visible', seen), ('largest hidden', hidden)]:
        m=max(map(abs, entries.values()))
        print(name, [(k,v) for k,v in entries.items() if abs(v)==m])
    print('squared normalized Choi Frobenius distance', distance)
