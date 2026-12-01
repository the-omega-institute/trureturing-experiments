"""A clock-charge-one Wilson walk with the native three-face offset and four CKM windows."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb

here = Path(__file__).parent
angular = run_path(str(here/"ch39-six-face-angular-action.py"))
fourth = run_path(str(here/"ch39-six-face-flavor-degree-fourth.py"))
geom = fourth["invariant"]["flavor"]["geom"]
sites = geom["sites"]
edges = {(i,j): length for i,j,length,_ in geom["edges"]}
R = 867
pole = (17,17,17)


def reduce_pair(x, y):
    """Preserve the directed complex ray of x+i sqrt(3)y."""
    scale = gcd(x, y)
    assert scale
    return x//scale, y//scale


def multiply(u, v):
    a,b = u
    c,d = v
    return reduce_pair(a*c - 3*b*d, a*d + b*c)


def closed_phase(walk):
    assert walk[0] == walk[-1]
    value = (1,0)
    charges = Counter()
    for i,j in zip(walk, walk[1:]):
        length = edges[min(i,j),max(i,j)]
        u,v = sites[i],sites[j]
        real = R*(R + geom["dot"](pole,u) + geom["dot"](u,v) + geom["dot"](v,pole))
        imag = -17*geom["det"](pole,u,v)
        sign = -1 if length == 200 else 1
        value = multiply(value,reduce_pair(sign*real,sign*imag))
        if length in (724,804):
            charges[length] += 1 if i<j else -1
    return value,(charges[724],charges[804])


faces = []
for i,j,k in combinations(range(len(sites)),3):
    lens = sorted(edges.get(e,0) for e in ((i,j),(j,k),(i,k)))
    if lens != [32,724,804]:
        continue
    (real,imag), (charge_a,charge_b) = closed_phase((i,j,k,i))
    assert abs(charge_b) == 1 and charge_a == -charge_b
    assert real == 816 and abs(imag) == 23
    faces.append(imag*charge_b)
assert Counter(faces) == {-23:3,23:3}
alpha = (arb(23)*arb(3).sqrt()/816).atan()
cube = multiply(multiply((816,-23),(816,-23)),(816,-23))
walk = (8,0,2,7,0,2,8,3,1,8)
assert closed_phase(walk) == (cube,(-1,1))
assert 2*alpha < arb(".14526") < 3*alpha
shift = 3*alpha
weight = arb(922327)/10**6
cubic = [2867901074317936,2244783646089153,-26159596064554,316974242699]
checks = [
    ("up",angular["up"],angular["up_error"],".003731",".003733",True),
    ("charm",angular["charm"],angular["charm_error"],".04182",".04184",True),
    ("signed CP",angular["cp"],arb(0),".00003079",".00003081",False),
    ("strange",lambda t:fourth["estimator"](cubic,t.cos()),arb("3.936e-8"),".22500",".22502",True)
]
for name, function, error, low, high, rms in checks:
    narrow = angular["arc_mean"](function,shift,arb(".00001"),4)
    broad = angular["arc_mean"](function,arb(0),arb(".32"),4096)
    value = weight*narrow+(1-weight)*broad+arb(0,error)
    if rms:
        value = value.sqrt()
    assert arb(low)<value<arb(high)
    print(name,value.str(14))
print("native doubled-edge walk",walk,"phase pair",cube,"centre",shift.str(18))
