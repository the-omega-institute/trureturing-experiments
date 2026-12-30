from itertools import product
import random
rng=random.Random(88631)
stats=dict(tables=0,relations=0,assoc=0,tame=0,census=0,graded=0,Qprofiles=0)
for (a,b,d),P,R in product([(1,0,0),(1,0,1),(1,0,2),(0,0,1),(0,1,0)],[0,1],[0,1]):
 Q,S=1-P,1-R
 cond=[b*P*R-2*a*Q*R+a*P*S,2*d*P*S-b*Q*S-d*Q*R,d*P*R-3*b*Q*R+3*b*P*S-a*Q*S]
 assert all(x%3==0 for x in cond)==(((a,b,d),P,R) in [((1,0,0),1,1),((0,0,1),0,0),((0,1,0),1,0),((0,1,0),0,1)])
 stats['graded']+=1
# C digits c,u,v,z,r,t. All pair commutators in r,t central.
def model(a,branch,param):
 m=3**(a-1);mu=int(a==2)
 R=[(0,)*6 for _ in range(6)];Z=(0,)*6;E=[tuple(int(i==j)for j in range(6))for i in range(6)]
 c,u,v,z,r,t=E
 def word(**kw):return tuple(kw.get(q,0)for q in 'cuvzrt')
 K={}
 def setk(i,j,g):K[i,j]=g
 def red(g):
  g=list(g)
  for i in range(6):
   q,g[i]=divmod(g[i],3)
   for j in range(i+1,6):g[j]+=q*R[i][j]
  return tuple(g)
 def cm(g,h):
  f=[x+y for x,y in zip(g,h)]
  for (i,j),k in K.items():
   for l in range(6):f[l]-=g[j]*h[i]*k[l]
  return red(f)
 def cp(g,k):
  if k<0:k%=27
  r0=Z
  for _ in range(k):r0=cm(r0,g)
  return r0
 def prod(*g):
  r0=Z
  for v0 in g:r0=cm(r0,v0)
  return r0
 def lin(im,g):return prod(*(cp(v0,k)for v0,k in zip(im,g)))
 if branch=='A':
  V,W,S,d,Y0,e,U=param
  assert (mu*(1+V))%3==0 and (mu*(S-d+V)+W*d)%3==0
  assert (Y0+S+V+(W-1)*e)%3==0 if a==2 else (V*(V+1)+W*e)%3==0 if a==3 else W*e%3==0
  setk(0,2,word(t=d))
  R[0]=word(z=V,r=S-d,t=Y0-e-2*d);R[1]=word(r=V,t=S-d);R[3]=word(t=V)
  al=[cm(u,c),cm(z,u),prod(cp(t,d),v),cm(r,z),cm(t,r),t]
  be=[cm(v,c),u,prod(cp(r,d),cp(t,e),v),z,r,t]
  Y=prod(cp(u,V),cp(z,S),cp(r,Y0),cp(t,U));X=prod(cp(v,W),cp(r,-W*d),cp(t,W*(d-e)))
  ta=[prod(cp(r,-d),cp(t,-e-d),v,cp(c,-1)),cp(u,-1),prod(cp(r,d),cp(t,e-d),v),cp(z,-1),cp(r,-1),cp(t,-1)]
 elif branch=='D':
  V,W,k,F,aa,KK,U=param
  S=(-V*k)%3;Y0=V*k%3;l=(k+KK)%3
  assert W*k%3==0 and W==mu
  assert ((V+1)*aa-1+F)%3==0 if a==2 else F==(2 if a==3 else 0)
  setk(0,2,word(t=KK))
  R[0]=word(z=-1,r=1,t=V*aa+S*l-1-2*KK);R[1]=word(t=-l);R[2]=word(r=-1,t=1);R[3]=word(t=-1)
  al=[cm(u,c),prod(cp(t,aa),u),prod(cp(r,k),cp(t,-k+KK),v),prod(cp(t,l),z),r,t]
  be=[cm(v,c),prod(cp(r,k),cp(t,-k),u),cm(z,v),cm(r,z),cm(t,r),t]
  Y=prod(cp(u,V),cp(z,S),cp(r,Y0),cp(t,U));X=prod(cp(v,W),cp(z,-W),cp(r,F),cp(t,W*(1+KK)+F))
  ta=[prod(r,cp(z,-1),v,cp(c,-1),cp(t,-1-KK)),prod(cp(r,k),cp(t,k),cp(u,-1)),prod(cp(t,-KK),z,v),cp(z,-1),prod(cp(t,-1),r),cp(t,-1)]
 elif branch=='P':
  aa,d,KK,F,Y0=param
  assert (mu*(aa-1+KK-d)+F)%3==0
  setk(0,1,word(r=1,t=-1));setk(0,2,word(t=KK));setk(0,3,word(t=-1));setk(1,2,word(t=1))
  R[0]=word(t=KK-d)
  al=[cm(u,c),prod(cp(r,2),cp(t,aa),u),cm(z,v),cm(r,z),r,t]
  be=[cm(v,c),prod(z,cp(r,-1),cp(t,1-KK),u),prod(cp(t,d),v),prod(cp(t,1-KK),z),cm(t,r),t]
  Y=cp(t,Y0);X=cp(r,F)
  ta=[prod(cp(t,-d-KK),v,cp(c,-1)),prod(z,r,cp(u,-1)),prod(cp(t,d-KK),v),z,r,cp(t,-1)]
 else:
  A,D,T,S,aa,d,Y0=param;M=(2-D)%3
  assert (mu*(A+M)+T)%3==0 and (a!=2 or (aa+S-d+1)%3==0)
  setk(0,2,word(r=-1,t=D-1));setk(0,3,word(t=1));setk(1,2,word(t=1))
  R[0]=word(r=M,t=S-d+D-1);R[1]=word(t=M)
  al=[cm(u,c),prod(cp(r,A),cp(t,aa),u),cm(z,v),z,cm(t,r),t]
  be=[cm(v,c),prod(z,r,cp(t,M),u),prod(cp(r,D),cp(t,d),v),cm(r,z),r,t]
  Y=prod(cp(r,S),cp(t,Y0));X=prod(cp(z,T),cp(t,-T*(1+D)))
  ta=[prod(cp(r,1-D),cp(t,-d-D+1),v,cp(c,-1)),prod(z,cp(t,M),cp(u,-1)),prod(cp(r,1+D),cp(t,d-D+1),v),prod(cp(t,1+D),z),cp(r,-1),cp(t,-1)]
 # Group action/power relations checked by literal generated product and conjugacy.
 bp=[E]
 for _ in range(3):bp.append([lin(be,g)for g in bp[-1]])
 ap=[E];pref=[Z]
 for _ in range(m):
  pref.append(cm(ap[-1][0],pref[-1]));ap.append([lin(al,g)for g in ap[-1]])
 def ci(g):return cp(g,26)
 assert lin(al,X)==X and lin(be,Y)==Y
 for i in range(6):
  assert bp[3][i]==prod(Y,E[i],ci(Y)),(branch,param,'beta3')
  assert ap[m][i]==prod(X,E[i],ci(X)),(branch,param,'alphaM')
 assert pref[m]==prod(X,ci(lin(be,X))),(branch,param,'prefix',pref[m],prod(X,ci(lin(be,X))))
 def nm(g,h):
  k=g[6]+h[6];return prod(g[:6],lin(bp[g[6]],h[:6]),cp(Y,k//3))+(k%3,)
 def np(g,k):
  r0=Z+(0,)
  for _ in range(k):r0=nm(r0,g)
  return r0
 def act(g,i):return nm(lin(ap[i],g[:6])+(0,),np(pref[i]+(1,),g[6]))
 id=Z+(0,0)
 def mul(g,h):
  k=g[-1]+h[-1];r0=nm(g[:7],act(h[:7],g[-1]));return nm(r0,cp(X,k//m)+(0,))+(k%m,)
 def gp(g,k):
  r0=id
  while k:
   if k%2:r0=mul(r0,g)
   g=mul(g,g);k//=2
  return r0
 def inv(g):return gp(g,m*3**7-1)
 def comm(g,h):return mul(mul(mul(g,h),inv(g)),inv(h))
 xx=Z+(0,1);yy=Z+(1,0);EE=[g+(0,0)for g in E]
 for i in range(6):
  assert comm(xx,EE[i])==cm(al[i],ci(E[i]))+(0,0)
  assert comm(yy,EE[i])==cm(be[i],ci(E[i]))+(0,0)
  stats['relations']+=2
 assert gp(xx,m)==X+(0,0)and gp(yy,3)==Y+(0,0)
 def tau(g):return mul(mul(lin(ta,g[:6])+(0,0),gp(inv(yy),g[6])),gp(xx,g[7]))
 for _ in range(8):
  pt=lambda:tuple(rng.randrange(3)for _ in range(7))+(rng.randrange(m),)
  g,h,k=pt(),pt(),pt()
  assert mul(mul(g,h),k)==mul(g,mul(h,k)),(branch,param,'assoc')
  assert tau(mul(g,h))==mul(tau(g),tau(h))and tau(tau(g))==g,(branch,param,'tame')
  stats['assoc']+=1;stats['tame']+=2
 stats['tables']+=1
for a in [2,3,4]:
 mu=int(a==2);AA=[]
 for V,W,S,d,Y,e,U in product(range(3),repeat=7):
  if mu*(1+V)%3 or (mu*(S-d+V)+W*d)%3:continue
  if a==2:ok=(Y+S+V+(W-1)*e)%3==0
  elif a==3:ok=(V*(V+1)+W*e)%3==0
  else:ok=W*e%3==0
  if ok:AA.append((V,W,S,d,Y,e,U))
 DD=[]
 for V,k,F,aa,K,U in product(range(3),repeat=6):
  W=mu
  if W*k%3:continue
  if a==2 and ((V+1)*aa-1+F)%3:continue
  if a>=3 and F!=(2 if a==3 else 0):continue
  DD.append((V,W,k,F,aa,K,U))
 PP=[]
 for aa,d,K,F,Y in product(range(3),repeat=5):
  if not (mu*(aa-1+K-d)+F)%3:PP.append((aa,d,K,F,Y))
 QQ=[]
 for A,D,T,S,aa,d,Y in product(range(3),repeat=7):
  if (mu*(A+2-D)+T)%3:continue
  if a==2 and (aa+S-d+1)%3:continue
  QQ.append((A,D,T,S,aa,d,Y))
 # Each group list includes arbitrary last Y/U, actual obstruction chooses one in 3.
 # A/D old multiplicity per fixed earlier params 27 fields; A fixes old Y, multiplicity9.
 totals=[len(AA)*9,len(DD)*27,len(PP)*81,len(QQ)*9] # Q old per A,D,T,S is 9 fields (27 per tuple over all S); see tally below
 # Q old per A,D,T,S may not be uniform; actual each A,D,T allows total81 fields, S cancels via sum; parameter count divides accordingly.
 from collections import Counter
 profiles=Counter((A,D,T,S)for A,D,T,S,aa,d,Y in QQ)
 assert len(profiles)==27
 assert set(profiles.values())=={9 if a==2 else 27}
 # Three possible S for each earlier (A,D,T) do not represent extra fields;
 # each actual quotient has a fixed S, with same number of new options.
 totals[3]=sum(v for (A,D,T,S),v in profiles.items()if S==0)*81
 stats['Qprofiles']+=len(profiles)
 assert totals[0]==(729 if a==2 else 5832 if a==3 else 8019) and totals[1]==(2187 if a==2 else 6561) and totals[2]==6561
 assert sum(totals)==(16038 if a==2 else 38637 if a==3 else 40824)
 stats['census']+=1
 for name,L in [('A',AA),('D',DD),('P',PP),('Q',QQ)]:
  for prm in rng.sample(L,min(25,len(L))):model(a,name,prm)
print('PASS',stats)
