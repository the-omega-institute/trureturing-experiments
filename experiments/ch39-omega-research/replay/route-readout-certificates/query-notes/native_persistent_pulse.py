from collections import Counter
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from flint import arb,ctx
import sys
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632'
ctx.prec=160
perm=[5,7,1,3,4,6,0,2]
rates=[4*arb(p).log()/arb.pi() for p in (2,3)]
counts=Counter(); permuted=Counter()
for row in raw.splitlines()[:10000]:
    z=arb(row.strip().decode(),'0.000000003')
    for signed in (z,-z):
        bins=[(signed*r).floor() for r in rates]
        assert all(b.is_exact() for b in bins)
        i,j=(int(b.unique_fmpz())%8 for b in bins)
        counts[i,j]+=1
        permuted[perm[i],perm[j]]+=1
assert sum(counts.values())==sum(permuted.values())==20000
diff={p:counts[p]-permuted[p] for p in counts}
print('L1 count distance and number of opposite or equal pulse masses:',sum(map(abs,diff.values())),Counter((d>0)-(d<0) for d in diff.values()))
print('three-use / unrestricted success:',Fraction(1,2)+Fraction(sum(map(abs,diff.values())),80000))

assert len(counts) == 64
assert sum(map(abs, diff.values())) == 5172
assert Counter((d>0)-(d<0) for d in diff.values()) == {-1:36, 1:24, 0:4}
from math import comb
p, q = Fraction(4427, 20000), Fraction(67, 250)
for n, lower, upper in [(8, 55928054, 55928055), (9, 56508428, 56508430)]:
    differences = [comb(n, k) * (p**k*(1-p)**(n-k) - q**k*(1-q)**(n-k)) for k in range(n+1)]
    success = Fraction(1, 2) + sum(map(abs, differences))/4
    assert lower < 10**8 * success < upper
    if n == 9:
        assert [k for k, difference in enumerate(differences) if difference > 0] == [0, 1, 2]
    print('Independent redraws, number of measurements and optimal success:', n, float(success))
