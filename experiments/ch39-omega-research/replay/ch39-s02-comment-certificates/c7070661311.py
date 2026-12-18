from sympy import Poly, Rational as Q, symbols
from itertools import product
l=symbols('l')
def top3(so,si,x):
    triv=(l-so)*(l-2*si)-4*(1+x)
    std=(l*l-1)*(l+si)-(l+so)*(Q(5,2)-2*x)-(l-so)*Q(3,2)
    char=Poly(triv*(l+so)*std**2,l)
    intervals=[]
    for (lo,hi),m in char.intervals(eps=Q(1,10**20)):
        intervals.extend([(lo,hi)]*m)
    assert len(intervals)==9
    return sum(lo for lo,hi in intervals[-3:]),sum(hi for lo,hi in intervals[-3:])
for so,si in [(1,1),(-1,1),(-1,-1)]:
    maximum=Q(0)
    for j in range(129):
        r=Q(j,128)
        cosine=(1-6*r*r+r**4)/(1+r*r)**2
        lo,hi=top3(so,si,cosine)
        maximum=max(maximum,hi)
    # 3*sqrt(2)*4/(2*128) < 67/1000.
    assert maximum+Q(67,1000)<Q(765,100)
    print('remaining sector',so,si,'certified upper bound',float(maximum+Q(67,1000)),flush=True)

from sympy import Poly,Rational as Q,symbols,cancel,factor,together
from flint import arb,ctx
ctx.prec=170
s=symbols('s')
def x(t):return (-t*t+2*t+3-3/(t+1))/2
def h(t):return 2*(t-1)-3/(t+1)**2
P=Poly(factor(together(h(s)**2-25-16*x(s)).as_numer_denom()[0]),s)
print('stationary polynomial',factor(P.as_expr()))
print('square-free',P.sqf_part().degree(),P.degree())
assert P.count_roots(Q(29,10),Q(16,5))==1
def bisect(F,lo,hi):
    lo,hi=arb(lo),arb(hi)
    assert F(lo)<0<F(hi)
    for _ in range(110):
        m=(lo+hi)/2;w=F(m)
        assert w<0 or w>0
        if w<0:lo=m
        else:hi=m
    return lo.union(hi)
coeff=list(map(int,P.all_coeffs()))
def polynomial(t):
    y=arb(0)
    for a in coeff:y=y*t+a
    return y
root=bisect(polynomial,'2.9','3.2')
cosine=x(root);theta=cosine.acos()
S0=(-1+(25+16*cosine).sqrt())/2+2*root
print('s,x,flux,beta/pi,three-body E',*[a.str(20) for a in [root,cosine,theta,theta/arb.pi(),-S0]])
assert 0<h(root) and -1<cosine<1
splits=[bisect(lambda t:-x(t)+a,1,4) for a in [-1,0,1]]
for a,v in zip([-1,0,1],splits):
    total=(-1+arb(25+16*a).sqrt())/2+2*v
    der=4/arb(25+16*a).sqrt()-2/(v-1-arb(3)/(2*(v+1)**2))
    print(a,'energy difference', (S0-total).str(12),'top-sum derivative',der.str(12))
    if a==-1:assert der>0
    if a==1:assert der<0
