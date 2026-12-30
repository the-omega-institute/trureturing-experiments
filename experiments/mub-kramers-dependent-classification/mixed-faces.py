from itertools import product
import sympy as s
m=s.symbols('m',real=True)
for p,q in product([1,-1],repeat=2):
 da=p*m*m; db=q*(1-m)**2
 ks=[s.expand((db-da)**2),s.expand((db+da)**2)]
 want=[s.expand((2*m-1)**2),s.expand((m*m+(1-m)**2)**2)]
 assert sorted(map(str,ks))==sorted(map(str,want))
assert s.expand(m*m+(1-m)**2-(2*m-1)-2*(1-m)**2)==0
assert s.expand(m*m+(1-m)**2+(2*m-1)-2*m*m)==0
w=-s.Rational(1,2)+s.I*s.sqrt(3)/2
P,Q,Pr,Qr=s.symbols('P Q Pr Qr')
N=0
for c,d,k in product(range(3),range(3),[1,2]):
 f=[w**((c*i*i+d*i)%3)*(P+Q*w**((k*i)%3)) for i in range(3)]
 fc=[w**((-c*i*i-d*i)%3)*(Pr+Qr*w**((-k*i)%3)) for i in range(3)]
 out=s.expand(sum(fc[i]*f[(i+1)%3] for i in range(3)))
 if c==0: expected=3*w**d*(Pr*P+Qr*Q*w**k)
 elif (2*c+k)%3==0:expected=3*w**((c+d+k)%3)*Pr*Q
 else:expected=3*w**((c+d)%3)*Qr*P
 assert s.simplify(s.expand(out-expected))==0
 N+=1
# Four triple faces on four vertices, exact mixed-anchor pattern audit.
fac=[set(range(4))-{i} for i in range(4)]
for bits in product([0,1],repeat=4):
 n=sum(bits)
 if n in (1,2):
  for j,k in enumerate(bits):
   if k:
    for a in fac[j]:
     incident=[bits[t] for t,F in enumerate(fac) if a in F]
     assert 0 in incident and 1 in incident
 if n==3:
  j=bits.index(0)
  A=next(iter(fac[j]))
  incident=[bits[t] for t,F in enumerate(fac) if A in F]
  assert sorted(incident)==[0,1,1]
print('PASS all4 constant mode signs, all18 chirp autocorrelations, all16 dependence patterns')
