from itertools import product
from collections import defaultdict
def dot(a,b):return sum(x*y for x,y in zip(a,b))%3
def neg(a):return tuple(-x%3 for x in a)
def add(a,b):return tuple((x+y)%3 for x,y in zip(a,b))
def canon(sig,psi):
 # P candidate slots (x,Z_i) iff sign=psi, Q slots iff sign=-psi
 slots=[(0,i)for i,s in enumerate(sig)if s==psi]+[(1,i)for i,s in enumerate(sig)if s==-psi]
 assert len(slots)==2
 for co in [(1,0),(1,1),(1,2),(0,1)]:
  P=[0,0];Q=[0,0]
  for (j,i),x in zip(slots,co):(P if j==0 else Q)[i]=x
  yield tuple(P),tuple(Q)
def params(a0,plane):
 mu=int(a0==2)
 if plane:
  A,B,D=(1,0),(0,0),(0,1);sig=(-1,-1)
  for V in ([2]if mu else range(3)):
   W=mu;M=(V,2);F=(0,-W%3)
   for S in product(range(3),repeat=2):
    for psi in [-1,1]:
     for P,Q in canon(sig,psi):
      yield ('plane',A,B,D,sig,V,W,M,S,F,psi,P,Q,0,0,9)
 else:
  sig=(-1,1)
  for a,d in [(1,0),(1,1),(1,2),(0,1)]:
   if mu*(a-d)%3:continue
   A,B,D=(a,0),(0,1),(d,0);V=W=0;M=neg(D)
   for S0,T in product(range(3),repeat=2):
    S=(S0,0);F=(0,T)
    for psi in [-1,1]:
     for P,Q in canon(sig,psi):
      yield (str(a)+str(d),A,B,D,sig,V,W,M,S,F,psi,P,Q,int(a==1),int(a==0),27)
def solve(a0,typ):
 mu=int(a0==2);out=[];stat=defaultdict(int)
 for label,A,B,D,sig,V,W,M,S,F,psi,P,Q,fixa,fixd,old in params(a0,typ):
  J=(dot(P,B)-dot(Q,A))%3;K=(dot(P,D)-dot(Q,B))%3
  for a,b,k,d in product(range(3),repeat=4):
   if b!=(k+J+K)%3:continue
   if typ and (a or d):continue
   if not typ and ((fixa and a)or(fixd and d)or b):continue
   if (V*k+dot(Q,S))%3 or (W*b+dot(P,F))%3:continue
   L=(V*a+dot(P,S)-d-2*K-dot(Q,M))%3
   R=(a+J+dot(P,M)+L)%3
   if (mu*R+W*d+dot(Q,F))%3:continue
   eu=(b-dot(P,D)+J)%3
   # solve exact tame on canonical z,w. Lvec uniquely determined on row basis A,B,D.
   for Lvec in product(range(3),repeat=2):
    if dot(Lvec,A)!=(dot(P,B)-(psi+1)*a)%3:continue
    if dot(Lvec,B)!=(dot(P,D)-(psi-1)*b)%3:continue
    if dot(Lvec,D)!=(-(psi+1)*d)%3:continue
    if dot(Lvec,B)!=((1-psi)*k-2*dot(Q,B))%3:continue
    if ((psi+1)*L-dot(Q,M)+dot(Lvec,M))%3:continue
    for Y,G in product(range(3),repeat=2):
     if ((psi+1)*Y+V*eu+dot(Lvec,S))%3:continue
     if ((psi-1)*G+W*(d-K)+dot(Lvec,F))%3:continue
     # Negative top Y varies Bockstein: keep Y=0 representative; 3 actual lifts.
     if psi==-1 and Y!=0:continue
     out.append((label,A,B,D,sig,V,W,M,S,F,psi,P,Q,a,b,k,d,Lvec,J,K,L,Y,G,old))
     stat[label,psi]+=old*3
 return out,dict(stat)
if __name__=='__main__':
 for a in [2,3]:
  total=0
  for typ in [False,True]:
   out,st=solve(a,typ)
   print(a,'plane'if typ else'mixed',len(out),st,sum(st.values()));total+=sum(st.values())
  print('total penultimate',total,'class5',total+(8505 if a==2 else 34263))
# Literal direct group constructions, no Lie logarithm.
import random
rng=random.Random(1077)
checks=dict(tables=0,rel=0,power=0,assoc=0,tame=0,terminal=0)
def model(a0,cfg):
 label,A,B,D,sig,V,W,M,S,F,psi,P,Q,a,b,k,d,Lv,J,K,L,Y,G,old=cfg
 m=3**(a0-1);z0=(0,)*6;E=[tuple(int(i==j)for j in range(6))for i in range(6)];c,u,v,z,w,t=E
 # c,u,v,z,w,t, last three central; triangular cube relations.
 rel=[(0,0,0,*M,L),(0,0,0,0,0,dot(P,M)),(0,0,0,0,0,dot(Q,M)),z0,z0,z0]
 def red(g):
  g=list(g)
  for i in range(6):
   q,g[i]=divmod(g[i],3)
   for j in range(i+1,6):g[j]+=q*rel[i][j]
  return tuple(g)
 def cm(g,h):
  f=[x+y for x,y in zip(g,h)]
  f[5]-=J*g[1]*h[0]+K*g[2]*h[0]
  return red(f)
 def cp(g,k):
  r=z0
  for _ in range(k%27):r=cm(r,g)
  return r
 def ci(g):return cp(g,-1)
 def prod(*G):
  r=z0
  for g in G:r=cm(r,g)
  return r
 def lin(im,g):return prod(*(cp(v0,k0)for v0,k0 in zip(im,g)))
 def Z(v0):return prod(cp(z,v0[0]),cp(w,v0[1]))
 al=[cm(u,c),prod(Z(A),cp(t,a),u),prod(Z(B),cp(t,b),v),cm(cp(t,P[0]),z),cm(cp(t,P[1]),w),t]
 be=[cm(v,c),prod(Z(B),cp(t,k),u),prod(Z(D),cp(t,d),v),cm(cp(t,Q[0]),z),cm(cp(t,Q[1]),w),t]
 YY=prod(cp(u,V),Z(S),cp(t,Y));XX=prod(cp(v,W),Z(F),cp(t,G))
 bp=[E]
 for _ in range(3):bp.append([lin(be,g)for g in bp[-1]])
 ap=[E];pref=[z0]
 for _ in range(m):
  pref.append(cm(ap[-1][0],pref[-1]));ap.append([lin(al,g)for g in ap[-1]])
 assert lin(al,XX)==XX and lin(be,YY)==YY,(label,'fixed')
 for i in range(6):
  assert bp[3][i]==prod(YY,E[i],ci(YY)),(label,'beta3',cfg)
  assert ap[m][i]==prod(XX,E[i],ci(XX)),(label,'alphaM',cfg)
 assert pref[m]==prod(XX,ci(lin(be,XX))),(label,'prefix',cfg)
 for im in [al,be]:
  for i in range(6):assert cp(im[i],3)==lin(im,red(rel[i]))
 def nm(g,h):
  k0=g[6]+h[6];return prod(g[:6],lin(bp[g[6]],h[:6]),cp(YY,k0//3))+(k0%3,)
 def np(g,k0):
  r=z0+(0,)
  for _ in range(k0):r=nm(r,g)
  return r
 def act(g,i):return nm(lin(ap[i],g[:6])+(0,),np(pref[i]+(1,),g[6]))
 id=z0+(0,0)
 def mul(g,h):
  k0=g[-1]+h[-1];r0=nm(g[:7],act(h[:7],g[-1]));return nm(r0,cp(XX,k0//m)+(0,))+(k0%m,)
 def gp(g,k0):
  r0=id
  while k0:
   if k0%2:r0=mul(r0,g)
   g=mul(g,g);k0//=2
  return r0
 def inv(g):return gp(g,m*3**7-1)
 def comm(g,h):return mul(mul(mul(g,h),inv(g)),inv(h))
 xx=z0+(0,1);yy=z0+(1,0);EE=[g+(0,0)for g in E]
 for i in range(6):
  assert comm(xx,EE[i])==cm(al[i],ci(E[i]))+(0,0),(cfg,'comm x')
  assert comm(yy,EE[i])==cm(be[i],ci(E[i]))+(0,0),(cfg,'comm y')
  checks['rel']+=2
 assert gp(xx,m)==XX+(0,0)and gp(yy,3)==YY+(0,0);checks['power']+=2
 eu=(b-dot(P,D)+J)%3
 ta=[prod(Z(neg(D)),cp(t,dot(Q,D)-d-K),v,ci(c)),prod(Z(B),cp(t,eu),ci(u)),prod(Z(D),cp(t,d-K),v),prod(cp(z,sig[0]),cp(t,Lv[0])),prod(cp(w,sig[1]),cp(t,Lv[1])),cp(t,psi)]
 def tau(g):return mul(mul(lin(ta,g[:6])+(0,0),gp(inv(yy),g[6])),gp(xx,g[7]))
 for _ in range(8):
  pt=lambda:tuple(rng.randrange(3)for _ in range(7))+(rng.randrange(m),)
  g,h,k0=pt(),pt(),pt()
  assert mul(mul(g,h),k0)==mul(g,mul(h,k0)),(cfg,'assoc')
  assert tau(mul(g,h))==mul(tau(g),tau(h))and tau(tau(g))==g,(cfg,'tame')
  checks['assoc']+=1;checks['tame']+=2
 checks['tables']+=1
for a0 in [2,3,4]:
 for typ in [False,True]:
  out,stat=solve(a0,typ)
  for cfg in rng.sample(out,min(60,len(out))):model(a0,cfg)
 # prior-negative rank1 old constituent pair counts, exact common quotient model.
 mu=int(a0==2);by={}
 for A,D in [(1,0),(1,1),(1,2),(0,1)]:
  ct=0
  for V,W,S in product(range(3),repeat=3):
   if (mu*(A*(V+1)-D)+W*D)%3:continue
   pp=qq=0
   for j in range(3):
    aa=0 if A else j;dd=j if A else 0
    if (mu*(aa*(V+1)+S-dd+V*A)+W*dd)%3==0:pp+=1
    if (V*j+S)%3==0 and W*(j-A)%3==0:qq+=1
   ct+=pp*qq
  by[A,D]=ct
 assert list(by.values())==([7,7,7,5]if mu else[33,27,27,27])
 total=sum(by.values())*243+(2187 if mu else 6561)
 assert total==(8505 if mu else 34263);checks['terminal']+=1
print('PASS',checks)
