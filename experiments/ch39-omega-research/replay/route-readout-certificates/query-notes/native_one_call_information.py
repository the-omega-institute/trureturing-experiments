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
