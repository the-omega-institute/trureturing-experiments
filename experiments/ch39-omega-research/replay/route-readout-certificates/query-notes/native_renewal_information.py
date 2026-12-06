"""Information per independently renewed pulse in the ordered Landau limit."""
from pathlib import Path
from itertools import product
import runpy
from flint import arb

prior = runpy.run_path(str(Path(__file__).with_name("native_persistent_landau.py")))
cells = list(product(range(8), repeat=2))
scores = dict(zip(cells, prior["values"]))
total = 64 * sum(v*v for v in scores.values())
ordered = sorted(cells, key=lambda cell: float(scores[cell].mid()), reverse=True)
# The classes tied by reflection have identical limiting coefficients.
prefix = arb(0)
information = {}
for count, cell in enumerate(ordered[:-1],1):
    prefix += scores[cell]
    mass = arb(count)/64
    information[count] = prefix**2/(mass*(1-mass))
best = max(information, key=lambda key: float(information[key].mid()))
print("Full terminal label information:", total)
print("Best single bit, number of cells and information:",best, information[best])
print("Best subset:",ordered[:best])
print("Top four subset sizes:",sorted(information,key=lambda k:float(information[k].mid()),reverse=True)[:4])
for p in (2,3):
    r = 1/arb(p).sqrt()
    a = -arb(p).log()*(r.atan()+(r*r).atan())/(2*arb.pi()**2)
    print("Base",p,"click information:",16*a*a/3)

# Joint reflection at either prime preserves its single-prime Poisson masses.
# Hence each class of equal signed coefficients contains at least the four
# independent sign reflections. Enclose every consecutive class to prove that
# no further equality occurs.
representatives = sorted(((i,j) for i in range(4) for j in range(4)),
                         key=lambda cell: float(scores[cell].mid()), reverse=True)
assert all(scores[x]>scores[y] for x,y in zip(representatives, representatives[1:]))
ordered = [z for rep in representatives
           for z in cells if (min(z[0],7-z[0]), min(z[1],7-z[1])) == rep]
assert all((scores[z]-scores[min(z[0],7-z[0]),min(z[1],7-z[1])]).contains(0) for z in cells)
assert best == 24 and all(information[24] > v for k,v in information.items() if k!=24)
assert set(ordered[:24]) == {z for z,v in scores.items() if v>0}
assert 10119091080 < total*10**11 < 10119091082
assert 6936897466 < information[24]*10**11 < 6936897468
print("Information retained by the best single bit:",information[24]/total)
