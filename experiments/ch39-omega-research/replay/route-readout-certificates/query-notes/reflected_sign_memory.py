"""Two-step return for correlated choices of ordinate reflection."""
from pathlib import Path
import runpy
from flint import fmpq,fmpq_mat
# Reuse the exact histogram convention; hold out positive records for each step.
import sys
from collections import Counter
from hashlib import sha256
from itertools import product
from flint import arb,ctx
g=runpy.run_path(str(Path(__file__).with_name('paired_ordinate_spectrum.py')))
counts=Counter()
for row in g['raw'].splitlines()[:10000]:
    z=arb(row.strip().decode(),'0.000000003')
    bins=[(z*r).floor() for r in g['rates']]
    assert all(v.is_exact() for v in bins)
    counts[tuple(int(v.unique_fmpz())%8 for v in bins)]+=1
rot=g['rot'];I=range(3);P=list(product(I,repeat=2))
positive=[]
for side in (0,1):
    positive.append(fmpq_mat([[fmpq(sum(n*rot[z[side]][i][j] for z,n in counts.items()),10000) for j in I] for i in I]))
positive.append(fmpq_mat([[fmpq(sum(n*rot[s][i][k]*rot[t][j][l] for (s,t),n in counts.items()),10000) for k,l in P] for i,j in P]))
norm=lambda m:sum(x*x for x in m.entries())
a=[];b=[]
for m,z in zip(positive,g['blocks']):
    assert (m+m.transpose())/2==z
    a.append(norm(z));b.append(norm((m-m.transpose())/2))
print('squared symmetric and skew norms per block',a,b)
print('Bell intercept/slope magnitude',sum(a)/16,sum(b)/16,'zero correlation',sum(a)/sum(b))
print('real intercept/slope magnitude',a[2]/12,b[2]/12,'zero correlation',a[2]/b[2])
corr=fmpq(1705,1819);same=(1+corr)/2
print('equality probability of same orientation',same,'remaining Bell difference',(sum(a)-corr*sum(b))/16)
k=g['blocks'][2];skew=(positive[2]-positive[2].transpose())/2
delta=k*k+corr*skew*skew-k
# Coordinate ray e_0 has T_{ij}-expectations delta_{ij}; e_1 has signs (+1,-1,-1) on this diagonal.
coord=fmpq_mat([[int(i==j)] for i,j in P])
print('same-e0 return difference at cancellation', (coord.transpose()*delta*coord)[0,0]/4)

assert b==[fmpq(v,25000000) for v in (153,183,1819)]
assert (sum(a)-corr*sum(b))/16==fmpq(236903403,181900000000)
assert (coord.transpose()*delta*coord)[0,0]/4==fmpq(83801927,45475000000)
assert (a[2]-corr*b[2])==0
