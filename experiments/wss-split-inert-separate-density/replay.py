from fractions import Fraction as F
from itertools import pairwise
# One finite affine partition on x in [0,15], no floats.
END=F(15)
def affine(a=0,b=0):return [(F(0),END,F(a),F(b))]
X=affine(1);Z=affine()
def coeff(P,x):
 return next((a,b) for l,r,a,b in P if l<=x<=r)
def merge(P):
 Q=[]
 for l,r,a,b in P:
  if Q and Q[-1][2:]==(a,b):Q[-1]=(Q[-1][0],r,a,b)
  else:Q.append((l,r,a,b))
 return Q
def binary(P,Q,op):
 kn=sorted({l for l,_,_,_ in P+Q}|{r for _,r,_,_ in P+Q})
 R=[]
 for l,r in pairwise(kn):
  a,b=coeff(P,(l+r)/2);c,d=coeff(Q,(l+r)/2)
  if op=='+':R.append((l,r,a+c,b+d));continue
  if op=='-':R.append((l,r,a-c,b-d));continue
  cross=-(b-d)/(a-c) if a!=c else None
  sub=[l]+([cross] if cross is not None and l<cross<r else [])+[r]
  for u,v in pairwise(sub):
   choose=(a-c)*(u+v)/2+b-d
   R.append((u,v,*((a,b) if ((choose>=0)==(op=='max')) else (c,d))))
 return merge(R)
def add(*P):
 R=Z
 for Q in P:R=binary(R,Q,'+')
 return R
def sub(P,Q):return binary(P,Q,'-')
def scale(P,c):return [(l,r,a*c,b*c) for l,r,a,b in P]
def mn(*P):
 R=P[0]
 for Q in P[1:]:R=binary(R,Q,'min')
 return R
def mx(*P):
 R=P[0]
 for Q in P[1:]:R=binary(R,Q,'max')
 return R
def const(c):return affine(0,c)
def total(P):return sum(a*(r*r-l*l)/2+b*(r-l) for l,r,a,b in P)
def extrema(P):return min(a*x+b for l,r,a,b in P for x in (l,r)),max(a*x+b for l,r,a,b in P for x in (l,r))
def value(P,x):
 a,b=coeff(P,x);return a*x+b
def raw(i,x):
 al,be,tau=([(F(1,5),F(1,3),F(2,3)),(F(1,3),F(3,5),F(2,5))])[i]
 O=min(F(2,3),tau*x/2);E=min(F(1,3),al*x/2);t=(be-al)*x/2
 z=max(F(0),min(F(1,3),be*x/2)-al*x/2)
 uo=max(F(0),min(F(4,3),tau*x,x-F(2,3),2*x-F(4,3)))/2
 ue=max(F(0),min(F(2,3),al*x,x-F(4,3)))/2
 h=max(F(0),2*(O+E)+z-1-min(uo+ue,t-z))
 b=max(F(0),2*(O+E)+z-1-min(uo+ue,t-z+2*min(uo,ue)))
 return h-b,b
qs=[];bs=[];checks=0
for i,(al,be,tau) in enumerate([(F(1,5),F(1,3),F(2,3)),(F(1,3),F(3,5),F(2,5))]):
 O=mn(const(F(2,3)),scale(X,tau/2));E=mn(const(F(1,3)),scale(X,al/2))
 t=scale(X,(be-al)/2);z=mx(Z,sub(mn(const(F(1,3)),scale(X,be/2)),scale(X,al/2)))
 uo=scale(mx(Z,mn(const(F(4,3)),scale(X,tau),sub(X,const(F(2,3))),sub(scale(X,2),const(F(4,3))))),F(1,2))
 ue=scale(mx(Z,mn(const(F(2,3)),scale(X,al),sub(X,const(F(4,3))))),F(1,2))
 u=add(uo,ue);m=sub(t,z);top=sub(add(scale(add(O,E),2),z),const(1))
 h=mx(Z,sub(top,mn(u,m)));b=mx(Z,sub(top,mn(u,add(m,scale(mn(uo,ue),2)))))
 q=sub(h,b);qs.append(q);bs.append(b)
 knots=sorted({l for l,_,_,_ in q+b}|{r for _,r,_,_ in q+b})
 for l,r in pairwise(knots):
  for k in range(5):
   x=l+(r-l)*F(k,4);assert (value(q,x),value(b,x))==raw(i,x);checks+=1
 assert extrema(q)[0]>=0
 print('shape',i+1,'int q',total(q),'int b',total(b),'q max',extrema(q)[1],'q pieces',q)
assert total(qs[0])==F(16,3) and total(qs[1])==F(229,132)
assert extrema(qs[0])==(0,F(2,3))
assert (total(bs[0])+total(bs[1]))/2==F(3901,11088)
# Independent exact rational reflection profile, using periodic distances
# on r in [1,41], integrate over each piece. Transform x=2/(3r).
def dist(r,parity):return min(abs(r-j) for j in range(-2,86) if j%2==parity)
# Build each unit linear segment from analytical nearest-parity distances; split at crossings.
def refl_raw(r,cap):
 wo=min(F(2,5),dist(r,1),dist(2*r,0))
 we=min(cap,dist(r,0),dist(2*r,1))
 return max(wo,we)
def reflect(cap):
 # distance functions are affine on half-integer r intervals (dist(2r,parity)).
 R=[]
 for k in range(2,82):
  l=F(k,2);r=l+F(1,2)
  x=l+(r-l)/4;y=l+3*(r-l)/4
  # min/max of affine functions; split all pair intersections, including constants.
  lines=[]
  for fun in [lambda z:dist(z,1),lambda z:dist(2*z,0),lambda z:dist(z,0),lambda z:dist(2*z,1)]:
   a=(fun(y)-fun(x))/(y-x);b=fun(x)-a*x;lines.append((a,b))
  lines += [(F(0),F(2,5)),(F(0),cap)]
  knots={l,r}
  for i,(a,b) in enumerate(lines):
   for c,d in lines[i+1:]:
    if a!=c:
     t=(d-b)/(a-c)
     if l<t<r:knots.add(t)
  for u,v in pairwise(sorted(knots)):
   x=u+(v-u)/4;y=u+3*(v-u)/4
   a=(refl_raw(y,cap)-refl_raw(x,cap))/(y-x);b=refl_raw(x,cap)-a*x
   assert all(refl_raw(u+(v-u)*F(j,4),cap)==a*(u+(v-u)*F(j,4))+b for j in range(5))
   R.append((u,v,a,b))
 return R
C=sum((-a/r-b/(2*r*r))-(-a/l-b/(2*l*l)) for cap in (F(1,5),F(1,3)) for l,r,a,b in reflect(cap))*F(2,9)
assert C>F(69041,10**6)
D=F(8,3)-F(89,27)+F(3901,11088)+F(77,250)+F(69041,10**6)
assert D==F(206305739,2079000000)
assert D/5==F(206305739,10395000000)>F(198,10000)
# ln2 > 2*(1/3+1/(3*27)+1/(5*243)) from atanh series;
# verify prime2 lower 4/9 ln2 >77/250.
assert F(4,9)*2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(3))>F(77,250)
print('PASS',checks,'affine checks; each separate matrix reflection budget and dyadic lower; classwise relative density',D/5)
