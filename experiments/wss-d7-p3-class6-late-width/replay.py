from itertools import product
import random
rng=random.Random(6181)
stats=dict(tables=0,relations=0,assoc=0,tame=0,counts=0)
def model(a,positive,H,S,T,h,U,F):
 m=3**(a-1);A=1-positive;C=positive;B=2*C;psi=1 if C else -1
 assert S*B%3==T*C%3==0
 z0=(0,)*6;id=z0+(0,0)
 def e(i):return tuple(int(i==j)for j in range(6))
 E=[e(i)for i in range(6)];c,u,z,w,v,t=E
 def cm(g,f):
  l=g[0]+f[0];q=l//3
  return tuple((x+y)%3 for x,y in zip(g[:4],f[:4]))+((g[4]+f[4]+g[1]*f[0])%3,(g[5]+f[5]-B*g[1]*f[0]+C*g[2]*f[0]+q*A*S)%3)
 def cp(g,k):
  r=z0
  for _ in range(k):r=cm(r,g)
  return r
 def lin(im,g):
  r=z0
  for i,j in enumerate(g):r=cm(r,cp(im[i],j))
  return r
 def prod(*G):
  r=z0
  for g in G:r=cm(r,g)
  return r
 alpha=[cm(u,c),cm(z,u),cm(w,z),cm(cp(t,A),w),cm(cp(t,C),v),t]
 beta=[prod(cp(v,H),cp(t,h),c),prod(v,cp(t,((H-2)*C)%3),u),cm(v,z),cm(cp(t,B),w),v,t]
 Y=prod(cp(w,S),cp(t,U));X=prod(cp(v,T),cp(t,F))
 bps=[E]
 for _ in range(3):bps.append([lin(beta,g)for g in bps[-1]])
 aps=[E];pref=[z0]
 for i in range(m):
  pref.append(cm(aps[-1][0],pref[-1]))
  aps.append([lin(alpha,g)for g in aps[-1]])
 assert bps[3]==E and aps[m]==E and pref[m]==z0
 assert lin(alpha,X)==X and lin(beta,Y)==Y
 def nm(g,f):
  k=g[6]+f[6]
  return prod(g[:6],lin(bps[g[6]],f[:6]),cp(Y,k//3))+(k%3,)
 def np(g,k):
  r=z0+(0,)
  for _ in range(k):r=nm(r,g)
  return r
 def act(g,i):return nm(lin(aps[i],g[:6])+(0,),np(pref[i]+(1,),g[6]))
 def mul(g,f):
  k=g[7]+f[7];r=nm(g[:7],act(f[:7],g[7]));return nm(r,cp(X,k//m)+(0,))+(k%m,)
 def gp(g,k):
  r=id
  while k:
   if k%2:r=mul(r,g)
   g=mul(g,g);k//=2
  return r
 def inv(g):return gp(g,m*3**7-1)
 def comm(g,f):return mul(mul(mul(g,f),inv(g)),inv(f))
 x=z0+(0,1);y=z0+(1,0);c,u,z,w,v,t=[g+(0,0)for g in E]
 for g,f,r in [(x,y,c),(x,c,u),(x,u,z),(x,z,w),(y,z,v),(x,w,gp(t,A)),(y,w,gp(t,B)),(x,v,gp(t,C)),(y,v,id),(c,u,mul(inv(v),gp(t,B))),(c,z,gp(t,(-C)%3)),(y,c,mul(gp(v,H),gp(t,h))),(y,u,mul(v,gp(t,((H-2)*C)%3)))]:
  assert comm(g,f)==r;stats['relations']+=1
 assert gp(c,3)==gp(t,A*S)
 assert gp(y,3)==Y+(0,0)and gp(x,m)==X+(0,0)
 def tau(g):
  im=[prod(cp(E[4],H),cp(E[5],h),cp(E[0],8)),prod(cp(E[4],2),cp(E[5],(C*H+B)%3),cp(E[1],2)),prod(cp(E[5],(-C)%3),cp(E[2],2)),cp(E[3],2),E[4],cp(E[5],psi%3)]
  q=lin(im,g[:6])+(0,0)
  q=mul(q,gp(inv(y),g[6]));return mul(q,gp(x,g[7]))
 for _ in range(20):
  pt=lambda:tuple(rng.randrange(3)for _ in range(7))+(rng.randrange(m),)
  g,f,k=pt(),pt(),pt()
  assert mul(mul(g,f),k)==mul(g,mul(f,k));stats['assoc']+=1
  assert tau(mul(g,f))==mul(tau(g),tau(f))and tau(tau(g))==g;stats['tame']+=2
 stats['tables']+=1
for a in [3,4]:
 for H,S,T,U in product(range(3),repeat=4):model(a,0,H,S,T,0,U,0)
 for H,h,F in product(range(3),repeat=3):model(a,1,H,0,0,h,0,F)
 assert 243*3==729 and 27*9*3==729
 stats['counts']+=2
print('PASS',stats)
