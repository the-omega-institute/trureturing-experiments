from fractions import Fraction as F
n=0
for j in range(1,257):
 e=F(j,256);lam=e*e/8
 assert e>=lam>0
 assert 1-1/(1+e)>=e/2
 assert 2*(e/4)**2==lam
 assert lam/420*420==lam
 for D in [F(1,20),1/(1+e),(1+e),F(199,10)]:
  if D<=1/(1+e):
   h=(1-D)/2
   assert h>=e/4
   x2=h*h/D
   assert 1+2*x2>=1+lam
 for d in range(1,41):
  # Consecutive strict intervals are disjoint in sorted integer price controls.
  W=[3*k for k in range(d)]
  P=[3*k+1 for k in range(d-1)]
  assert len(set(P))==d-1
  assert all(W[k]<P[k]<W[k+1] for k in range(d-1))
  n+=1
print("PASS",n,"exact threshold and interval packing panels")
