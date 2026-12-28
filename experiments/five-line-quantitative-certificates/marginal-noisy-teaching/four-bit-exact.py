"""Exact benign finite teaching decision certificate; no numerical optimizer required."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
n=4
p=beta=F(1,8)
q=[F(73,112),F(1,16),F(1,112),F(1,112),F(1,112)]
assert sum(comb(n,l)*q[l] for l in range(n+1))==1
assert sum(l*comb(n,l)*q[l] for l in range(n+1))==n*p
def bayes(k):
    return sum(comb(k,j)*comb(n-k,l)*min((1-beta)*q[j+l],beta*q[k-j+l])
               for j in range(k+1) for l in range(n-k+1))
R=[bayes(k) for k in range(n+1)]
assert min(R)==F(23,448)
assert min(R[2:])==F(23,448)
weights={2:F(27,49),3:F(47,147),4:F(19,147)}
assert sum(weights.values())==1
def decision(k,j,l):
    if k==2:return F(j==2 and l==0)
    if k==3:return F(1) if (j,l)==(3,0) else F(29,47) if (j,l)==(3,1) else F(0)
    return F(j>=3)
def mask_error(mask):
    out=F(0)
    for k,w in weights.items():
        for S in combinations(range(n),k):
            d=sum(1<<i for i in S)
            def g(y):
                return decision(k,(y&d).bit_count(),(y&(~d)).bit_count())
            out+=w/comb(n,k)*((1-beta)*g(mask)+beta*(1-g(mask^d)))
    return out
for mask in range(1<<n):
    assert mask_error(mask)==F(23,224)*mask.bit_count()
print('adversarial per-word masses',q,'Bayes errors by separation',R)
print('exact robust error 23/448, success 425/448; depolarizing error 11/256')
print('all 16 mask error coefficients',[(m,mask_error(m)) for m in range(1<<n)])
