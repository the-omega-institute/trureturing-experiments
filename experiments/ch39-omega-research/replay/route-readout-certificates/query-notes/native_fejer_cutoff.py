"""Certify the least permanent Fejer resolution for the native decision signs."""
from itertools import product
from pathlib import Path
import runpy
from flint import arb, ctx

law = runpy.run_path(str(Path(__file__).with_name("native_persistent_landau.py")))
perm = law["perm"]
cells = [(i,j) for i,j in product(range(8),repeat=2) if (perm[i],perm[j]) != (i,j)]
expected = {z: (law["finite"]["diff"][z]>0) for z in cells}
ctx.prec = 170
pi = arb.pi()
h = arb(2).sqrt()/2
sines = [0,h,1,h,0,-h,-1,-h]
radius = [1/arb(p).sqrt() for p in (2,3)]
coeff = [-arb(p).log()/(16*pi*pi) for p in (2,3)]
tail = sum(4*abs(c)*r/(1-r) for c,r in zip(coeff,radius))
margin = min(abs(v) for v in law["values"] if not v.is_zero())
bound = 4096
assert tail/(bound+1) < margin
sums = [[arb(0) for _ in range(8)] for _ in radius]
weighted = [[arb(0) for _ in range(8)] for _ in radius]
powers = [arb(1),arb(1)]
last = {}
for k in range(1,bound):
    levels=[]
    def ds(i):
        return sines[(k*(i+1))%8]-sines[(k*i)%8]
    for side, r in enumerate(radius):
        powers[side] *= r
        for i in range(8):
            val = coeff[side]*powers[side]*(ds(i)-ds(perm.index(i)))
            sums[side][i] += val/k
            weighted[side][i] += val
        levels.append([s-w/(k+1) for s,w in zip(sums[side],weighted[side])])
    if k in (101,102):
        probe = levels[0][2]+levels[1][0]
        assert (probe>0 if k==101 else probe<0)
        print("Order and signed margin at (2,0):",k,probe)
    for i,j in cells:
        gap = levels[0][i] + levels[1][j]
        if not (gap>0 if expected[i,j] else gap<0):
            last[i,j] = (k, float(gap.mid()),float(gap.rad()))
latest = max(v[0] for v in last.values())
print('last unresolved/wrong order',latest,'cells',[(x,v) for x,v in last.items() if v[0]==latest])
print('uniform elementary tail constant',tail)

assert latest == 101 and {x for x,v in last.items() if v[0]==101} == {(2,0),(2,7),(5,0),(5,7)}
