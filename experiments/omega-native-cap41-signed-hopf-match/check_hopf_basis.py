from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

if not __debug__ or len(sys.argv) != 3:
    raise SystemExit("Use python3 -I -B check_hopf_basis.py KERNEL NATIVE24_LAUNCHES")
kernel = Path(sys.argv[1]).resolve()
assert sha256(kernel.read_bytes()).hexdigest() == (
    "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
)
K = run_path(str(kernel))
data = json.loads(Path(sys.argv[2]).read_text())
words=[K["word"](("gate-word",(seed,gates))) for gates,seed in data["launches"]]
axis=(0,1,0,0)
multiply=K["multiply"]
orbits=[[multiply(multiply(q,axis),(q[0],*(-x for x in q[1:])))[1:]
         for q in cycle] for cycle in words]
matrix=[[] for _ in range(23)]
for orbit in orbits:
    p=len(orbit)
    n=sum(x*x for x in orbit[0])
    assert all(sum(x*x for x in point)==n for point in orbit)
    for j in range(1,24):
        matrix[j-1].append(Q(sum(sum((a-b)**2 for a,b in zip(point, orbit[(t+j)%p]))
                                 for t,point in enumerate(orbit)),2*p*n))
inverse = K["inverse"](matrix)
target=[K["rhs"](j,K["I"](Q("0.0104")/41)) for j in range(1,24)]
bounds=[sum((a*b for a,b in zip(row,target)),K["I"](0)) for row in inverse]
negative=[i+1 for i,w in enumerate(bounds) if w.hi<0]
print("Negative Hopf basis weights at T=0.0104:",negative)
print("Smallest enclosed upper endpoint:",float(min(w.hi for w in bounds)))
assert negative == [1, 2, 3, 6, 11, 13, 16, 20, 21, 23]
print("The unique weights for these projected cycles cannot be probabilities.")
