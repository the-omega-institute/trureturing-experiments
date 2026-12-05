"""Check the one-call information coefficient in the quaternion Bell basis."""
from pathlib import Path
from itertools import product
import runpy
from flint import arb

g = runpy.run_path(str(Path(__file__).with_name("native_renewal_information.py")))
s = [(1, *triple) for triple in g["prior"]["signs"]]
levels = g["prior"]["levels"]
def marginal(weights):
    return [[sum(w*row[i]*row[j]/4 for w,row in zip(weights,s)) for j in range(4)] for i in range(4)]
x,y = map(marginal, levels)
basis = list(product(range(4),repeat=2))
tangent_squared = sum((2*(x[i][k]*int(j==l)+int(i==k)*y[j][l]))**2
                      for i,j in basis for k,l in basis)
one_call = 16*tangent_squared
assert (one_call-g["total"]/2).contains(0)
assert 50595455404 < one_call*10**12 < 50595455406
print("One-call optimal information coefficient:", one_call)

# Each marginal has an isolated scalar coordinate and a traceless three-by-three
# block with zero diagonal. Bisect its three distinct real roots.
from fractions import Fraction
def ball(q):
    return arb(q.numerator)/q.denominator
def eigenvalues(matrix):
    a,b,c = matrix[1][2],matrix[1][3],matrix[2][3]
    def sign(q):
        z=ball(q); p=z**3-(a*a+b*b+c*c)*z-2*a*b*c
        assert p>0 or p<0
        return 1 if p>0 else -1
    roots=[arb(0)]
    for index in range(-100,100):
        lo,hi=Fraction(index,1000),Fraction(index+1,1000)
        if sign(lo)==sign(hi):
            continue
        for _ in range(54):
            mid=(lo+hi)/2
            if sign(mid)==sign(lo):lo=mid
            else:hi=mid
        roots.append(ball(lo).union(ball(hi)))
    assert len(roots)==4
    return roots
spectrum=sorted((2*(a+b) for a in eigenvalues(x) for b in eigenvalues(y)),key=lambda v:float(v.mid()))
gap=min(r-l for l,r in zip(spectrum,spectrum[1:]))
assert gap>0
print("Smallest separation of the sixteen Bell tangent eigenvalues:",gap)
