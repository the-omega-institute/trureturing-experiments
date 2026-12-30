from math import comb
count=dict(deformation=0,relation=0,carry=0,defect=0,vanish=0)
for p in [7,11,13,17,19,23]:
 q=p-1
 for t in [1,2,3]:
  rho=t*q+2;n=(2*t+1)*q+1
  U=[comb(p,i+1)//p if i<q else 0 for i in range(n)]
  inv=[1]+[0]*(n-1)
  for i in range(1,n):inv[i]=-sum(U[j]*inv[i-j] for j in range(1,i+1))
  for lam in range(p):
   F=[0 if i<q else -inv[i-q] for i in range(n)]
   F[-1]+=lam
   def red(v):
    c=(list(v)+[0]*n)[:n]
    for i in range(n):
     a,c[i]=divmod(c[i],p)
     if a:
      for j in range(q,n-i):c[i+j]+=a*F[j]
    return c
   phi=[comb(p,i+1) for i in range(q+1)]
   for i in range(n):
    a=[0]*i+phi
    a=(a+[0]*n)[:n]
    if i==0:a[-1]-=lam
    assert not any(red(a));count['relation']+=1
   for a in [1,t,t+1,2*t]:
    for i in [0,2,q-1,q,rho,rho+q-3,rho+q-2,rho+q-1]:
     v=red([0]*i+[p**a]);d=i+a*q
     assert (v[d]==(-1)**a%p and not any(v[:d])) if d<n else not any(v)
     count['carry']+=1
   assert not any(red([0]*rho+[p**(t+1)]));count['vanish']+=1
   for J in range(1,p):
    K=(-(q-2)*J)%p
    assert K==3*J%p
    # actual leading coefficient from scalar A²-A times B0 in the deformed cyclic ring
    scalar=red([0]*(rho+q-2)+[(-1)**t*J*K*p**t])
    cross=red([0]*(rho+q-2)+[(-1)**t*(q-2)*J*K*p**t])
    D=red([a+b for a,b in zip(scalar,cross)])
    assert D[-1]==(-6*J*J)%p and D[-1]!=0 and not any(D[:-1])
    count['defect']+=1
   count['deformation']+=1
print('PASS',count)
