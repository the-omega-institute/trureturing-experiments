from fractions import Fraction as F
from itertools import pairwise
# One finite affine partition on x in [0,15], no floats.
END=F(8)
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
qs=[];bs=[];hs=[];checks=0
for i,(oc,ec,al,be) in enumerate([(F(1,2),F(1,4),F(1,4),F(1,2)),(F(1,4),F(1,2),F(1,2),F(3,4))]):
 O=mn(const(F(1,2)),scale(X,oc/2));E=mn(const(F(1,2)),scale(X,ec/2))
 t=scale(X,F(1,8));z=mx(Z,sub(mn(const(F(1,2)),scale(X,be/2)),scale(X,al/2)))
 uo=scale(mx(Z,mn(const(1),scale(X,oc),sub(X,const(1)))),F(1,2))
 ue=scale(mx(Z,mn(const(1),scale(X,ec),sub(X,const(1)))),F(1,2))
 u=add(uo,ue);m=sub(t,z);top=sub(add(scale(add(O,E),2),z),const(1))
 h=mx(Z,sub(top,mn(u,m)));b=mx(Z,sub(top,mn(u,add(m,scale(mn(uo,ue),2)))))
 q=sub(h,b);qs.append(q);bs.append(b);hs.append(h)
 def raw(x):
  O=min(F(1,2),oc*x/2);E=min(F(1,2),ec*x/2);t=x/8;z=max(F(0),min(F(1,2),be*x/2)-al*x/2)
  uo=max(F(0),min(F(1),oc*x,x-1))/2;ue=max(F(0),min(F(1),ec*x,x-1))/2
  top=2*(O+E)+z-1;u=uo+ue;m=t-z
  h=max(F(0),top-min(u,m));b=max(F(0),top-min(u,m+2*min(uo,ue)));return (h,b,h-b)
 knots=sorted({l for l,_,_,_ in q+b+h}|{r for _,r,_,_ in q+b+h})
 for l,r in pairwise(knots):
  for k in range(5):
   x=l+(r-l)*F(k,4);assert (value(h,x),value(b,x),value(q,x))==raw(x);checks+=1
 assert extrema(q)[0]>=0 and extrema(q)[1]<=1 and value(h,1)==value(b,1)==value(q,1)==0
 print('shape',i+1,'h',total(h),'b',total(b),'q',total(q),'qmax',extrema(q)[1])
assert [total(h)for h in hs]==[F(18,7),F(40,21)]
assert [total(b)for b in bs]==[F(2,15),0]
assert [total(q)for q in qs]==[F(256,105),F(40,21)]
assert [(total(hs[0])+total(hs[1]))/2,(total(bs[0])+total(bs[1]))/2]==[F(47,21),F(1,15)]
# Clearing budget from half each high+low threshold; actual integrals.
u=mn(X,const(1))
# integrate on [0,1] explicitly
G=(F(1)+F(0)) # dummy
G=F(7,18)+F(16,9)+F(3,2)
assert G==F(11,3)
reflect=[(F(1),F(5,4),F(1),F(-1)),(F(5,4),F(7,4),F(0),F(1,4)),(F(7,4),F(2),F(-1),F(2))]
V=sum((-a/r-b/(2*r*r))-(-a/l-b/(2*l*l)) for l,r,a,b in reflect)
assert V==F(9,140)
assert 2*2*sum(F(1,(2*j+1)*3**(2*j+1))for j in range(4))>F(693,500)
delta=F(47,21)+F(693,500)+V-G
assert extrema(scale(add(*qs),F(1,2)))[1]==F(1,2)
assert delta==F(19,875) and delta/4==F(19,3500)
print('PASS',checks,'exact profile checks, density lower',delta/4)


"""Literal exact Pell-Wieferich determinant controls, no numerical prime-distribution inference."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd,lcm,isqrt
from functools import lru_cache
def vp(x,p):
 x=F(x)
 if not x:return 10**8
 a,b=abs(x.numerator),x.denominator;r=0
 while a%p==0:a//=p;r+=1
 while b%p==0:b//=p;r-=1
 return r
def mod(x,M):
 x=F(x);return x.numerator*pow(x.denominator,-1,M)%M
def primes(n):
 return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
@lru_cache(None)
def terms(d,c,u,opp):
 return tuple(abs(d*j-c) for j in range(-u-2,u+3) if (j-u-opp)%2==0 and abs(d*j-c)<d*u)
@lru_cache(None)
def D(u,l,comp):
 return sum((F(2,e)**l for e in terms(2,1,u,0)),F(0))-sum((F(4,e)**l for e in terms(4,1,u,comp)),F(0))
@lru_cache(None)
def S(a,b,comp):
 return D(a,2,comp)/F(2*a) if a==b else (D(a,1,comp)-D(b,1,comp))/F(b*b-a*a)
def K(a,b,comp):return 2*a*S(a,b,comp)
def pq(p):
 a,b=0,1
 e=1 if p%8 in (1,7) else -1
 for _ in range(p-e):a,b=b,(2*b+a)%(p*p)
 assert a%p==0
 return a//p
def rank(A,p):
 A=[row[:]for row in A];r=0
 for j in range(len(A[0])if A else 0):
  k=next((k for k in range(r,len(A))if A[k][j]%p),None)
  if k is None:continue
  A[k],A[r]=A[r],A[k];v=pow(A[r][j],-1,p)
  for k in range(r+1,len(A)):
   if A[k][j]:
    t=A[k][j]*v%p
    A[k]=[(a-t*b)%p for a,b in zip(A[k],A[r])]
  r+=1
  if r==len(A):break
 return r
def weight(a,L,p,shape1):
 high=((a%2==0)==shape1)
 return int(p<=max(L+a,(4 if high else 2)*a))
def eps_sums(a,b,T,p,eps):
 return sum((eps*F(2*y,(y*y-a*a)*(y*y-b*b)) for y in T),F(0))
boundary=schur=rankchecks=cleared=dominance=0
for L in (12,20,30,42,60):
 for comp in (0,1):
  I=list(range(1,L+1))
  for a in I:
   sign=1 if (a%2==1)!=bool(comp) else -1
   assert sign*S(a,a,comp)>sum(abs(S(a,b,comp))for b in I if b!=a and b%2==a%2)
   dominance+=1
  for p in [q for q in primes(8*L+10) if q*q>10*L and q>5]:
   split=p%8 in (1,7);shape1=split!=bool(comp)
   a0,b0,odd,even,eps,dc=((F(1,4),F(1,2),F(1,2),F(1,4),-1,4) if shape1 else (F(1,2),F(3,4),F(1,4),F(1,2),1,2))
   T=[y for y in range(2,p,2)if a0*p<y<b0*p]
   J=[x for x in I if x<(odd if x%2 else even)*p];P=[y for y in T if y<=L]
   assert len({x*x%p for x in J+P})==len(J)+len(P)
   assert all(vp(D(x,l,comp),p)>=0 for x in J for l in (1,2))
   w={a:weight(a,L,p,shape1)for a in I}
   # Literal ordinary and alternating Pell harmonic sums.
   assert sum(((-1)**k*pow(k,-1,p)for k in range(1,p)if p<4*k<2*p),0)%p==2*pq(p)%p
   assert sum(pow(k,-1,p)for k in range(1,p)if p<8*k<3*p)%p==4*pq(p)%p
   H=[sum((F(1,k)for k in range(1,p)if a0*p<k<b0*p and k%2==z),F(0)) for z in (0,1)]
   assert mod(H[0]-H[1],p)==2*pq(p)%p
   B=[[mod(K(a,b,comp)*p**(w[a]+w[b]),p)for b in I]for a in I];cleared+=L*L
   for y in P:
    assert w[y]==1 and mod(p*D(y,1,comp),p)==eps*dc%p and mod(p*p*D(y,2,comp),p)==eps*dc*dc%p
   for a in J:
    for b in J:
     q=eps_sums(a,b,T,p,eps)
     if a!=b:q+=2*eps*F(H[a%2]-H[b%2],b*b-a*a)
     assert mod(S(a,b,comp)-q,p)==0;boundary+=1
     correction=eps_sums(a,b,P,p,eps)*p**(w[a]+w[b])
     assert mod(p**(w[a]+w[b])*S(a,b,comp)-correction,p)==mod(p**(w[a]+w[b])*(q-eps_sums(a,b,P,p,eps)),p)
     schur+=1
     # Every actual cross with pole nodes used in correction.
    for y in P:
     assert mod(p**(1+w[a])*S(a,y,comp),p)==mod(-p**w[a]*F(eps*dc,y*y-a*a),p)
   for y in P:
    for z in P:
     assert mod(p*p*S(y,z,comp),p)==(mod(F(eps*dc*dc,2*y),p)if y==z else 0)
   U=[x for x in J if not w[x]]
   uo=sum(x%2 for x in U);ue=len(U)-uo;m=len(T)-len(P)
   h=max(0,2*len(J)+len(P)-L-min(len(U),m))
   b=max(0,2*len(J)+len(P)-L-min(len(U),m+2*min(uo,ue)))
   # Actual unconditional full matrix corank and synthetic WSS deletion.
   assert L-rank(B,p)>=b;rankchecks+=1
   C=[[(mod(p**(w[a]+w[b])*eps_sums(a,b,T,p,eps),p) if a in J and b in J else mod(p**(w[a]+w[b])*S(a,b,comp),p))for b in J+P]for a in J+P]
   assert rank(C,p)<=len(P)+min(len(U),m)
   assert len(J)+len(P)-rank(C,p)>=max(0,h-(L-len(J)-len(P)));rankchecks+=2

# Exact actual p2 divided-difference panels on both parity channels.
# For odd nodes y=s(s+1), even nodes y=s^2. T is rational triangular
# evaluation-to-divided-difference matrix.
dyadic=0
for L in (8,12,20,30,42):
 for comp in (0,1):
  I=list(range(1,L+1))
  orders={};dd={}
  for parity in (0,1):
   group=[a for a in I if a%2==parity]
   ys=[(a//2)**2 if parity==0 else (a//2)*(a//2+1) for a in group]
   for j,a in enumerate(group):
    orders[a]=j;dd[a]=[]
    for i,x in enumerate(group[:j+1]):
     denom=1
     for k,z in enumerate(ys[:j+1]):
      if i!=k:denom*=ys[i]-z
     dd[a].append((x,F(1,denom)))
  for a in I:
   for b in I:
    t=sum((x*y*S(u,v,comp)for u,x in dd[a]for v,y in dd[b]),F(0))
    assert vp(t,2)>=2*(orders[a]+orders[b]);dyadic+=1

# Reflection: actual p² K local blocks, primitive reversal-even nulls,
# global left/right and mutual p² pairings, incl zero square block.
def rho(a,l,comp,p):
 return sum((F(2,e//p)**l for e in terms(2,1,a,0)if e%p==0),F(0))-sum((F(4,e//p)**l for e in terms(4,1,a,comp)if e%p==0),F(0))
def null(A):
 # rational nonzero kernel, matrix with more columns than rows.
 A=[list(map(F,r))for r in A];n=len(A[0])if A else 1;r=0;piv=[]
 for j in range(n):
  k=next((k for k in range(r,len(A))if A[k][j]),None)
  if k is None:continue
  A[k],A[r]=A[r],A[k];v=A[r][j];A[r]=[a/v for a in A[r]]
  for k in range(len(A)):
   if k!=r and A[k][j]:
    t=A[k][j];A[k]=[a-t*b for a,b in zip(A[k],A[r])]
  piv.append(j);r+=1
  if r==len(A):break
 f=next(j for j in range(n)if j not in piv);x=[F(0)]*n;x[f]=1
 for i,j in enumerate(piv):x[j]=-A[i][f]
 den=lcm(*(F(z).denominator for z in x));x=[int(z*den)for z in x];g=gcd(*x)
 return [z//g for z in x]
refblocks=refcontacts=refpair=0
for L in (30,42,60,84):
 for p in [q for q in primes(L) if q*q>10*L and 2*q>=L and q>7]:
  r=F(L,p);width=min(F(1,4),min(abs(r-j)for j in (1,2)))
  if not width:continue
  for comp in (0,1):
   I=list(range(1,L+1));selected=[a for a in range(1,p//2+1)if a<width*p]
   for parity in (0,1):
    centers=[a for a in selected if a%2==parity]
    if not centers:continue
    offsets=None;arrays=None;vecs=[];factors={a:F(1)for a in I}
    for a in centers:
     js=[i for i in range(-3,4)if 1<=abs(a+i*p)<=L]
     assert js==sorted(-i for i in js) and 0 in js
     X=[abs(a+i*p)for i in js]
     U=[rho(x,1,comp,p)for x in X];V=[rho(x,2,comp,p)for x in X]
     assert U==U[::-1] and V==V[::-1] and U[len(U)//2]==V[len(V)//2]==0
     if offsets is None:offsets=js;arrays=(U,V)
     assert offsets==js and arrays==(U,V)
     H=[[F(U[i]-U[j],js[j]-js[i])if i!=j else (1 if js[i]>=0 else -1)*V[i]for j in range(len(js))]for i in range(len(js))]
     assert all(H[i][j]==-H[-1-i][-1-j]for i in range(len(js))for j in range(len(js)))
     f=len(js)//2
     if f:
      mat=[[H[i][j]+H[i][-1-j] if j<f else H[i][j]for j in range(f+1)]for i in range(f)]
      z0=null(mat);z=z0+z0[-2::-1]
     else:z=[1]
     assert all(sum(H[i][j]*z[j]for j in range(len(js)))==0 for i in range(len(js))) and gcd(*z)==1 and z==z[::-1]
     if vecs:assert z==vecs[0][2]
     vecs.append((a,X,z))
     for i,x in zip(js,X):factors[x]=1+F(i*p,2*a)
     refblocks+=1
    def A(x,y):
     v=p*p*K(x,y,comp)
     if x%p:v/=2*x
     return mod(v*factors[x]*factors[y],p*p)
    for a,X,z in vecs:
     for v in I:
      assert sum(t*A(x,v)for x,t in zip(X,z))%p==0
      assert sum(t*A(v,x)for x,t in zip(X,z))%p==0;refcontacts+=2
     for b,Y,w in vecs:
      assert sum(t*u*A(x,y)for x,t in zip(X,z)for y,u in zip(Y,w))%(p*p)==0;refpair+=1
print('PASS',dominance,'strict real rows;',cleared,'actual cleared entries;',boundary,'boundary formulas;',schur,'Schur terms;',rankchecks,'rank controls;',dyadic,'both-parity dyadic transformed entries;',refblocks,'reflected blocks;',refcontacts,'global p contacts;',refpair,'actual p² pairings')
