"""Certify the least detectable first-five discrepancy for all admissible split margins up to 1/3."""
from fractions import Fraction
from itertools import product
from flint import acb,arb,ctx

ctx.prec=192
a=[z.imag for z in acb.zeta_zeros(1,9)]
assert all(a[i] < a[i+1] and ((a[i]+a[i+1])/2).zeta_nzeros()==i+1 for i in range(8))
assert (a[0]/2).zeta_nzeros() == 0 and (a[-1]+arb(1)/1000).zeta_nzeros() == len(a)
gap=a[4]-a[3]
def r(x):
    return (1-(x/100).sinc())/2
def score(g,h,k,s):
    return (r(g-s*h-(1-s)*k)+r(g-(1-s)*h-s*k))/2
def critical(s):
    return (r(s*gap)+r((1-s)*gap))/2

tail=arb(19)/480*min(1,2*((a[8]-a[4])/600)**2)
assert tail > arb(".0000499426") > arb(".0000262535") > critical(0)
assert (a[7]-a[0])/100 < arb.pi()/2
# On the finite interval containing these contrasts, r is strictly convex by its
# integral representation, so symmetric-split scores decrease with s on [0,1/2].
witness={(3,3,4),(4,3,4)}
rows=[t for t in product(range(8),repeat=3) if min(t)<5 and t[1]<=t[2] and len(set(t))>1 and t not in witness]
least=None
for i in range(6):
    left=arb(i)/18;right=arb(i+1)/18
    target=critical(left)
    for g,h,k in rows:
        excess=score(a[g],a[h],a[k],right)-target
        assert excess>0,(i,g,h,k)
        if least is None or excess<least:least=excess
assert len(rows) == 263 and least > arb(".00000265")
# Uniform direct choice and a fair leg swap give the same marginal on all roles.
witness_law = [(g, h, k) for g in (3, 4) for h, k in ((3, 4), (4, 3))]
for role in range(3):
    assert sum(Fraction(1, 4) for triple in witness_law if triple[role] == 3) == Fraction(1, 2)
print('finite rows besides witness',len(rows),'subintervals',6,'least comparison margin',least)
print('high-tail rejection lower bound',tail,'largest witness rejection',critical(0))
for s in [arb(0),arb(1)/4,arb(1)/3]:
    print('split',s.str(8),'sharp multiplier',1/critical(s))
