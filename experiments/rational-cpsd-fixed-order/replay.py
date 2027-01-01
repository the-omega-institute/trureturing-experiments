from fractions import Fraction as F
from itertools import product
from math import floor
import sympy as S
# exact p5 certificate
t=S.symbols('t'); p=t**5-5*t**3+4*t-1
assert p.subs(t,-2)==-1 and p.subs(t,S.Rational(-3,2))==S.Rational(73,32)
assert p.subs(t,2)==-1 and p.subs(t,3)==119
for q in [t,t+1,t*t+t+1]:
    assert not S.rem(p,q,domain=S.GF(2))==0
# Actual exact spectral-tetris construction, color sums.
count=0
for den in range(1,9):
  for num in range(2*den,5*den//2+1):
    lam=F(num,den); d=lam.denominator
    budget=[lam]*d; cols=[]
    for i in range(d):
      while budget[i]>=1:
        v=S.zeros(d,1);v[i]=1;cols.append(v);budget[i]-=1
      x=budget[i]
      if x:
        assert i+1<d and budget[i+1]>=2-x
        for sg in [1,-1]:
          v=S.zeros(d,1);v[i]=S.sqrt(S.Rational(x.numerator,2*x.denominator))
          v[i+1]=sg*S.sqrt(1-S.Rational(x.numerator,2*x.denominator));cols.append(v)
        budget[i]=0;budget[i+1]-=2-x
    assert all(x==0 for x in budget)
    colors=[S.zeros(d) for _ in range(5)]
    occupied=[set() for _ in range(5)]
    for v in cols:
      support={i for i in range(d) if v[i]!=0}
      c=next(i for i in range(5) if not support&occupied[i])
      occupied[c] |= support
      assert S.simplify((v.T*v)[0]-1)==0
      colors[c]+=v*v.T
    assert sum(colors,S.zeros(d)).applyfunc(S.simplify)==S.Rational(lam.numerator,lam.denominator)*S.eye(d)
    for C in colors: assert (C*C-C).applyfunc(S.simplify)==S.zeros(d)
    count+=1
print("spectral tetris panels",count)
# Actual restriction of scalars over Q(sqrt(3)); contraction dilation X=1/2.
a=S.Rational(1,2); b=S.sqrt(3)/2
U=S.Matrix([[a,-b],[b,a]])
assert U.T*U==S.eye(2)
def rho(M):
    out=S.zeros(2*M.rows,2*M.cols)
    for i in range(M.rows):
      for j in range(M.cols):
        v=S.expand(M[i,j]);r=v.coeff(S.sqrt(3),0);s=v.coeff(S.sqrt(3),1)
        assert r.is_Rational and s.is_Rational
        out[2*i:2*i+2,2*j:2*j+2]=S.Matrix([[r,3*s],[s,r]])
    return out
G=S.diag(2,6,2,6); UR=rho(U)
assert UR.T*G*UR==G and UR+UR.inv()==S.eye(4)
# Three noncommuting projections of a tight frame sum 3/2 I; add I and 0
vs=[S.Matrix([1,0]), S.Matrix([a,b]),S.Matrix([a,-b])]
Ps=[v*v.T for v in vs]+[S.eye(2),S.zeros(2)]
assert sum(Ps,S.zeros(2))==S.Rational(5,2)*S.eye(2)
PR=[rho(P) for P in Ps]
R=S.zeros(10,4)
R[0,0]=R[1,0]=1; R[2,1]=2;R[3,1]=R[4,1]=1
R[5,2]=R[6,2]=1;R[7,3]=2;R[8,3]=R[9,3]=1
assert R.T*R==G
E=R*G.inv()*R.T
H=[R*P*G.inv()*R.T for P in PR]
for P,J in zip(PR,H):
    assert P*P==P and P.T*G==G*P
    assert J==J.T and J*J==J and J.trace()==P.trace()
assert sum(H,S.zeros(10))==S.Rational(5,2)*E
for i,j in product(range(5),repeat=2):
    assert (H[i]*H[j]).trace()==(PR[i]*PR[j]).trace()
# Duman compensation with actual noncommuting rational-metric projections
Fs=PR[:3]; n=len(Fs); alpha=F(1,64*(1+3*n)**2)
rhoP=[(S.eye(4)-P,P) for P in Fs]
P={(i,a,j,b): F((rhoP[i][a]*rhoP[j][b]).trace()/4) for i,j in product(range(n),repeat=2) for a,b in product(range(2),repeat=2)}
m={(i,a):F(rhoP[i][a].trace()/4) for i in range(n) for a in range(2)}
weights={}
for u in product(range(2),repeat=n):
    h=1+sum(2*m[i,u[i]]-1 for i in range(n))+sum(4*P[i,u[i],j,u[j]]-2*m[i,u[i]]-2*m[j,u[j]]+1 for i in range(n) for j in range(i+1,n))
    weights[u]=(1-alpha*h)/(1-alpha)/2**n
assert sum(weights.values())==1 and min(weights.values())>=0
checks=0
for i,a,j,b in P:
    q=F(int(a==b),2) if i==j else F(1,4)
    pn=sum(w for u,w in weights.items() if u[i]==a and u[j]==b)
    assert alpha*P[i,a,j,b]+(1-alpha)*pn==q;checks+=1
# rational four-square weight beta/d=1/12=3*(1/6)^2
scaled=[S.diag(H[i]/6,H[i]/6,H[i]/6) for i in range(5)]
for i,j in product(range(5),repeat=2):
    assert (scaled[i]*scaled[j]).trace()==(PR[i]*PR[j]).trace()/12
print("field restriction, 5-projector exact trace Gram, rational metric embedding, compensation checks:",checks)
print("PASS")
