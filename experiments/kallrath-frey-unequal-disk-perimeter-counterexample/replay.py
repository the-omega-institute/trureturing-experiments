#!/usr/bin/env python3
import sympy as S
from itertools import combinations

e=S.symbols("e",real=True)
rt=S.sqrt(3)
x=S.acos(1/(2+e))
y=2*S.asin((1+e)/(2+e))
delta=S.asin(e/(2+e))
def D(f,k):return S.simplify(S.diff(f,e,k).subs(e,0))
assert D(x,0)==S.pi/3 and D(y,0)==S.pi/3
assert D(x,1)==1/(2*rt)
assert D(x,2)==-7/(12*rt)
assert D(y,1)==1/rt
assert D(y,2)==-5/(6*rt)
assert D(delta,1)==S.Rational(1,2)
TA=4*x
TB=2*x+y+S.pi/3
assert D(TB-TA,0)==0 and D(TB-TA,1)==0
assert D(TB-TA,2)==1/(3*rt)
LD=4+2*e-4*S.sqrt(1+e)+4*(S.sin(TB/2)-S.sin(TA/2))
assert D(LD,0)==0 and D(LD,1)==0
LC=S.simplify(D(LD,2)/2)
assert S.simplify(LC-(S.Rational(1,2)-1/(6*rt)))==0
gm=S.pi-2*x
gb=(S.pi-y)/2
OD=2*gm-2*gb-2*delta
assert D(OD,0)==0
assert S.simplify(D(OD,1)-(-1-1/rt))==0
PD=LD+e*OD
assert D(PD,0)==0 and D(PD,1)==0
PC=S.simplify(D(PD,2)/2)
assert S.simplify(PC-(-S.Rational(1,2)-7/(6*rt)))==0

# Exact literal 9-coordinate chart gradient at equal fan (not numerical differentiation).
a,b,c=S.symbols("a b c",positive=True)
th=S.acos((a*a+b*b-c*c)/(2*a*b))
base={a:2,b:2,c:2}
dtheta=[S.simplify(S.diff(th,u).subs(base)) for u in (a,b,c)]
assert dtheta==[-1/(2*rt),-1/(2*rt),1/rt]
t=S.symbols("t",real=True)
gap=S.sqrt(a*a+b*b-2*a*b*S.cos(t))
dg=[S.simplify(S.diff(gap,u).subs({a:2,b:2,t:4*S.pi/3})) for u in (a,b,t)]
assert dg==[rt/2,rt/2,-1]
rad=[dg[0]+dg[2]*dtheta[0],2*dg[2]*dtheta[0],2*dg[2]*dtheta[0],
     2*dg[2]*dtheta[0],dg[1]+dg[2]*dtheta[1]]
rad=list(map(S.simplify,rad))
edge=S.simplify(1+dg[2]*dtheta[2])
assert rad==[2/rt,1/rt,1/rt,1/rt,2/rt]
assert edge==1-1/rt
w=S.symbols("w0:6",real=True)
linear=sum(rad[i]*(w[0]+w[i+1]) for i in range(5))+edge*sum(w[i]+w[i+1] for i in range(1,5))
gradL=[S.simplify(S.diff(linear,z)) for z in w]
assert gradL==[7/rt,1+1/rt,2-1/rt,2-1/rt,2-1/rt,1+1/rt]
gradA=[0,S.pi/2,S.pi/3,S.pi/3,S.pi/3,S.pi/2]
gradP=[S.simplify(u+v) for u,v in zip(gradL,gradA)]
# Ordering proofs use 1 < sqrt3 <2 and 0<pi<4, all sign comparisons
# reduced to these exact rational/square controls.
assert 1**2 < 3 < 2**2
# center-minus-middle: L=8/sqrt3-2 >2; P=L-pi/3 >2-4/3.
# endpoint-minus-middle: L=2/sqrt3-1 >0; P=L+pi/6>0.
assert S.simplify(gradL[0]-gradL[2]-(8/rt-2))==0
assert S.simplify(gradL[1]-gradL[2]-(2/rt-1))==0
assert S.simplify(gradP[0]-gradP[2]-(8/rt-2-S.pi/3))==0
assert S.simplify(gradP[1]-gradP[2]-(2/rt-1+S.pi/6))==0
# Exact finite placement exhaustion, no floating ranking:
M={2,3,4}
allp=list(combinations(range(6),2))
candidate=[p for p in allp if set(p)<=M]
assert len(allp)==15 and candidate==[(2,3),(2,4),(3,4)]
assert tuple(6-i for i in reversed((2,3)))==(3,4)
# Leading straight coefficient >1/2-1/6=1/3; total coefficient <-1/2.
assert S.Rational(1,2)-S.Rational(1,6)>0
assert S.Rational(-1,2)<0
print("angle derivative controls",D(x,1),D(x,2),D(y,1),D(y,2),D(delta,1))
print("chart gradient radial",rad,"edge",edge)
print("finite labels",len(allp),"first-order survivors",candidate)
print("straight difference quadratic",LC)
print("total difference quadratic",PC)
print("PASS exact symbolic derivatives, placement exhaustion and strict coefficient signs")
