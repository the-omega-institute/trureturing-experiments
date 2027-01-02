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
s=[F(7,32)**j for j in range(5)];qbar=scale(add(*qs),F(1,2));mix=scale(add(*(dilation(qbar,t)for t in s)),1/sum(s))
G=F(89,27);B=(total(bs[0])+total(bs[1]))/2
f=mn(const(F(221,500)),running(mix));R=F(79,6)
H=total(cut(mn(f,mix),R));FF=total(cut(f,R));ans=(H+B-G+F(77,250)+F(69041,10**6))/FF
print('B',B,'qbar',total(qbar),'H',H,'F',FF,'ans',ans,float(ans))

assert [total(h)for h in hs]==[F(169,28),F(121,52)]
assert [total(b)for b in bs]==[F(59,84),F(49,468)]
assert [total(q)for q in qs]==[F(16,3),F(20,9)]
assert extrema(qs[0])[1]==F(2,3)
assert B==F(661,1638) and total(qbar)==F(34,9)
assert H==F(4564024073006457712043011,1288882120714837032960000)
assert FF==F(14042518464275339125141,2413636930177597440000)
assert ans==F(3006559854841835664526067369,17059553556324895736177543850)>F(881,5000)
assert 4*F(1,9)*2*sum(F(1,(2*j+1)*3**(2*j+1))for j in range(3))>F(77,250)
delta=F(8,3)-G+B+F(77,250)+F(69041,10**6)
assert delta/5==F(370889737,12285000000)>F(3,100)
print('PASS exact full reflected-pole profiles and unchanged five scales;',ans,'classwise',delta/5)


"""Exact actual reflected-pole WSS matrix replay, no sampled density inference."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
def mod(x,p):
 x=F(x);return x.numerator*pow(x.denominator,-1,p)%p
def rank(A,p):
 A=[r[:]for r in A];n=len(A);r=0
 for j in range(len(A[0])if A else 0):
  i=next((i for i in range(r,n)if A[i][j]%p),None)
  if i is None:continue
  A[r],A[i]=A[i],A[r];v=pow(A[r][j]%p,-1,p)
  for i in range(r+1,n):
   if A[i][j]%p:
    t=A[i][j]*v%p;A[i]=[(a-t*b)%p for a,b in zip(A[i],A[r])]
  r+=1
  if r==n:break
 return r
def primes(n):return [p for p in range(17,n+1)if all(p%d for d in range(2,isqrt(p)+1))]
@lru_cache(None)
def terms(d,c,u,opp):return tuple(abs(d*j-c)for j in range(-u-1,u+2)if (j-u-opp)%2==0 and abs(d*j-c)<d*u)
@lru_cache(None)
def D(a,j,k):
 c,opp=(2,1)if k else (1,0)
 return sum((F(3,e)**j for e in terms(3,1,a,0)),F(0))-sum((F(5,e)**j for e in terms(5,c,a,opp)),F(0))
@lru_cache(None)
def S(a,b,k):
 if a>b:return S(b,a,k)
 return D(a,2,k)/F(2*a) if a==b else (D(a,1,k)-D(b,1,k))/F(b*b-a*a)
def weight(a,L,p,k):
 outer=max(F(a)+F(2*L,3),F(a,2)+F(2*L,3))if a%2 else F(a)+F(4*L,3)
 c,opp=(2,1)if k else (1,0)
 return int(p<=outer or any(e%p==0 for e in terms(3,1,a,0)+terms(5,c,a,opp)))
def invsmall(B,p):
 if len(B)==1:return [[pow(B[0][0],-1,p)]]
 a,b=B[0];c,d=B[1];v=pow((a*d-b*c)%p,-1,p)
 return [[d*v%p,-b*v%p],[-c*v%p,a*v%p]]
panels=cleared=regular=evenp=oddp=doubles=schur=ranktests=strictgain=0
for L in (18,24,36,48,60):
 I=list(range(1,4*L//3+1,2))+list(range(2,2*L//3+1,2));IS=set(I);assert len(I)==L
 for k in (0,1):
  for p in primes(15*L):
   if p*p<=10*L or p/L<2/3:continue
   shape1=(p%5 in (1,4))!=bool(k)
   al,be,oc,eps,de,do=(F(1,5),F(1,3),F(2,3),-1,5,3)if shape1 else (F(1,3),F(3,5),F(2,5),1,3,5)
   T=[m for m in range(2,p,2)if al*p<m<be*p]
   J=[a for a in I if a<(oc if a%2 else al)*p]
   P={m:[a for a in (m,p-m)if a in IS]for m in T};P={m:v for m,v in P.items()if v}
   PP=[a for B in P.values()for a in B];R=J+PP
   assert len(set(R))==len(R) and all(0<a<p for a in R)
   assert len({a*a%p for a in J+[v[0]for v in P.values()]})==len(J)+len(P)
   w={a:weight(a,L,p,k)for a in I}
   # All full original integer matrix entries actually reduced.
   A=[[mod(2*a*S(a,b,k)*p**(w[a]+w[b]),p)for b in I]for a in I];cleared+=L*L
   B={(a,b):mod(S(a,b,k)*p**(w[a]+w[b]),p)for a in R for b in R}
   resc={a:pow(2*a,-1,p)for a in R}
   assert all(B[a,b]==A[I.index(a)][I.index(b)]*resc[a]%p for a in R for b in R)
   invs={}
   for m,V in P.items():
    M=[[B[a,b]for b in V]for a in V]
    for a in V:
     t1=F(eps*de)if a==m else F(-eps*do,2)
     t2=F(eps*de*de)if a==m else F(-eps*do*do,4)
     c,opp=(2,1)if k else(1,0)
     poles=[(d,e,sign)for d,cc,op,sign in [(3,1,0,1),(5,c,opp,-1)]for e in terms(d,cc,a,op)if e%p==0]
     assert len(poles)==1 and w[a]==1
     assert mod(p*D(a,1,k)-t1,p)==mod(p*p*D(a,2,k)-t2,p)==0
     assert B[a,a]==mod(t2/F(2*a),p)
     if a==m:evenp+=1
     else:oddp+=1
     for x in J:assert B[x,a]==mod(-p**w[x]*t1/F(a*a-x*x),p)
     assert all(B[a,b]==0 for b in PP if b not in V)
    if len(V)==2:
     doubles+=1;det=de*de*do*do/F(4)-(de+F(do,2))**2
     assert det==(14 if shape1 else 26)
     assert M==[[mod(F(eps,2*m)*v,p)for v in row]for row in [[de*de,-(de+F(do,2))],[-(de+F(do,2)),F(do*do,4)]]]
    invs[m]=invsmall(M,p)
   H=[sum(pow(t,-1,p)for t in range(1,p)if al*p<t<be*p and t%2==z)%p for z in (0,1)]
   U=[a for a in J if not w[a]];uo=sum(a%2 for a in U);ue=len(U)-uo
   # Regular harmonic vectors and exact rank-one expressions.
   vect={(m,a):pow((m*m-a*a)%p,-1,p)*pow(p,w[a],p)%p for m in T for a in J}
   single={m for m,V in P.items()if len(V)==1};remaining=set(T)-single
   Synth=[];Sch=[]
   for a in J:
    rr=[];ss=[]
    for b in J:
     harm=sum(eps*2*m*vect[m,a]*vect[m,b]for m in T)%p
     residue=0 if a==b else mod(F(2*eps*(H[a%2]-H[b%2]),b*b-a*a)*p**(w[a]+w[b]),p)
     assert B[a,b]==(harm+residue)%p;regular+=1
     elim=0
     for m,V in P.items():
      z=sum(B[a,x]*invs[m][i][j]*B[y,b]for i,x in enumerate(V)for j,y in enumerate(V))%p
      if len(V)==1:
       assert z==eps*2*m*vect[m,a]*vect[m,b]%p
      else:
       # Exact double coefficient, derived from literal Gram pivot.
       coef=mod(F(2*de*F(do,2),de*F(do,2)+de+F(do,2)),p) if (de*F(do,2)+de+F(do,2)).numerator%p else None
       assert coef is not None and z==eps*2*m*vect[m,a]*vect[m,b]*coef%p
      elim+=z;schur+=1
     rr.append((harm+residue-elim)%p);ss.append((harm-elim)%p)
    Sch.append(rr);Synth.append(ss)
   r0=len(remaining);z=len(PP);u=len(U)
   b=max(0,2*len(J)+z-L-min(u,r0+2*min(uo,ue)))
   h=max(0,2*len(J)+z-L-min(u,r0))
   assert rank(Sch,p)<=min(u,r0+2*min(uo,ue))
   assert rank(Synth,p)<=min(u,r0)
   assert L-rank(A,p)>=b
   # Conditional WSS corank: erase ONLY the exact cross parity residual on J.
   assert len(R)-z-rank(Synth,p)>=max(0,h-(L-len(R)))
   old=[m for m in T if m in IS];oldh=max(0,2*len(J)+len(old)-L-min(u,len(T)-len(old)))
   assert h>=oldh;strictgain+=int(h>oldh)
   ranktests+=4;panels+=1
print('PASS',panels,'panels;',cleared,'actual full entries;',regular,'regular identities;',evenp,'even poles;',oddp,'reflected odd poles;',doubles,'double pivots;',schur,'literal Schur terms;',ranktests,'rank tests;',strictgain,'strict finite WSS profile gains')
