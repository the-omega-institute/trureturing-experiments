"""Sign test for the ordered Landau limit of native fixed-pulse discrimination."""
from collections import Counter
from itertools import product
from pathlib import Path
import runpy

from flint import arb, ctx

finite = runpy.run_path(str(Path(__file__).with_name("native_persistent_pulse.py")))
ctx.prec = 180
signs = list(product((-1, 1), repeat=3))
perm = finite["perm"]
def eigencell_bias(prime):
    r = 1/arb(prime).sqrt()
    pi = arb.pi()
    # Poisson masses on the first four eighths of a turn; reflection gives the rest.
    ends = [arb(0)] + [((1+r)/(1-r)*(pi*j/8).tan()).atan()/pi for j in (1,2,3)] + [arb(1)/2]
    mass = [b-a for a,b in zip(ends,ends[1:])]
    masses = mass + list(reversed(mass))
    # Walsh inversion gives the bin bias itself: -(log p)/(2 pi) (mass_i - 1/8).
    # In differences the 1/8 cancels. The joint bin adds the other side's 1/8.
    return [-arb(prime).log()/(16*pi)*(masses[i]-masses[perm.index(i)]) for i in range(8)]

levels = [eigencell_bias(p) for p in (2, 3)]
hist = Counter()
turned = []
values = []
for i,j in product(range(8), repeat=2):
    is_fixed = (i,j) == (perm[i],perm[j])
    v = arb(0) if is_fixed else levels[0][i]+levels[1][j]
    if not is_fixed:
        assert v>0 or v<0
    sign = int(v>0)-int(v<0)
    count = finite["diff"][i,j]
    observed = (count>0)-(count<0)
    hist[sign,observed] += 1
    if sign != observed:
        turned.append((i,j))
    values.append(v)
print("Agreement of ordered-limit and empirical signs:",hist,turned)
print("Persistent coefficient:",sum(abs(v) for v in values)/4)
print("Smallest nonzero address margin:",min(abs(v) for v in values if not v.is_zero()))

assert hist == {(-1,-1):36,(1,1):24,(0,0):4}
coefficient = sum(abs(v) for v in values)/4
assert coefficient * 10**14 > 6375412425294 and coefficient * 10**14 < 6375412425295
for i,j in product(range(8), repeat=2):
    predict_direct = j in (2,5) or (i in (2,5) and j not in (0,7))
    assert predict_direct == (finite["diff"][i,j] > 0)
assert (8*levels[1][2] + 4*levels[0][2] + 2*levels[1][1] - coefficient).contains(0)
