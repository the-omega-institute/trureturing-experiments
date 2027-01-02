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

qs=[];bs=[];hs=[];old=[]
for al,be,oc in [(F(1,5),F(1,3),F(2,3)),(F(1,3),F(3,5),F(2,5))]:
 O=mn(const(F(2,3)),scale(X,oc/2));E=mn(const(F(1,3)),scale(X,al/2))
 t=scale(X,(be-al)/2);z=scale(mx(Z,sub(mn(const(F(2,3)),scale(X,be)),scale(X,al))),F(1,2))
 zr=scale(mx(Z,sub(scale(X,be),mx(scale(X,al),const(F(2,3)),sub(X,const(F(4,3)))))),F(1,2))
 uo=scale(mx(Z,mn(const(F(4,3)),scale(X,oc),sub(X,const(F(2,3))),sub(scale(X,2),const(F(4,3))))),F(1,2))
 ue=scale(mx(Z,mn(const(F(2,3)),scale(X,al),sub(X,const(F(4,3))))),F(1,2))
 u=add(uo,ue)
 vz=scale(mx(Z,sub(mn(scale(X,be),const(F(2,3))),mx(scale(X,al),sub(X,const(F(4,3)))))),F(1,2))
 for j,zz in enumerate([z,add(z,zr),add(z,zr,vz)]):
  m=add(sub(t,zz),scale(vz,2)) if j==2 else sub(t,zz);top=sub(add(scale(add(O,E),2),zz),const(1))
  h=mx(Z,sub(top,mn(u,m)));b=mx(Z,sub(top,mn(u,add(m,scale(mn(uo,ue),2)))));q=sub(h,b)
  def raw(x):
   O=min(F(2,3),oc*x/2);E=min(F(1,3),al*x/2);T=(be-al)*x/2
   zE=max(F(0),min(F(2,3),be*x)-al*x)/2
   zR=max(F(0),be*x-max(al*x,F(2,3),x-F(4,3)))/2
   v=max(F(0),min(be*x,F(2,3))-max(al*x,x-F(4,3)))/2
   zz=zE+(zR if j else F(0))+(v if j==2 else 0)
   m=T-zz+(2*v if j==2 else 0)
   uo=max(F(0),min(F(4,3),oc*x,x-F(2,3),2*x-F(4,3)))/2
   ue=max(F(0),min(F(2,3),al*x,x-F(4,3)))/2;u=uo+ue
   top=2*(O+E)+zz-1
   h=max(F(0),top-min(u,m));b=max(F(0),top-min(u,m+2*min(uo,ue)))
   return h,b,h-b
  knots=sorted({l for l,r,a,b in h+b+q}|{r for l,r,a,b in h+b+q})
  for l,r in pairwise(knots):
   for k in range(5):
    x=l+(r-l)*F(k,4);assert (value(h,x),value(b,x),value(q,x))==raw(x)
  assert value(h,F(2,3))==value(b,F(2,3))==value(h,15)==value(b,15)==0
  assert extrema(q)[0]>=0
  print('shape',al,'new?',j,'h',total(h),'b',total(b),'q',total(q),'qmax',extrema(q)[1])
  if j==2:hs.append(h);bs.append(b);qs.append(q)
  elif j==0:old.append(q)
def dilation(P,s):
 return [(s*l,s*r,a/s,b) for l,r,a,b in P]+([(END*s,END,F(0),F(0))]if s<1 else [])
def running(P):
 Q=[];mx0=F(0)
 for l,r,a,b in P:
  if a<=0:Q.append((l,r,F(0),mx0));continue
  cross=(mx0-b)/a
  if cross>=r: Q.append((l,r,F(0),mx0));continue
  if cross>l:Q.append((l,cross,F(0),mx0))
  Q.append((max(l,cross),r,a,b));mx0=a*r+b
 return merge(Q)
def cut(P,R):
 return [(l,min(r,R),a,b) for l,r,a,b in P if l<R]

s=[F(21,128)**j for j in range(5)];qbar=scale(add(*qs),F(1,2));mix=scale(add(*(dilation(qbar,t)for t in s)),1/sum(s))
G=F(89,27);B=(total(bs[0])+total(bs[1]))/2
f=mn(const(F(243,500)),running(mix));R=F(187,16)
H=total(cut(mn(f,mix),R));FF=total(cut(f,R));ans=(H+B-G+F(77,250)+F(69041,10**6))/FF
print('B',B,'qbar',total(qbar),'H',H,'F',FF,'ans',ans)
assert H==F(4861979401447321565026384690618811,1353474472921637572665409536000000)
assert FF==F(597288701044557578327985152181,105165071711082950479052800000)
assert ans==F(30597507983518115300010735357117527,161429217231312576694704547079958870)>F(1895,10000)
assert all((3*128**4*t).denominator==1 and (3*128**4*t)%3==0 for t in s)
print('PASS retuned exact five scales and legal lattice')
