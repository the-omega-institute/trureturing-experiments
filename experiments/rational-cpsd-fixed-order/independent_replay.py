from fractions import Fraction as F
from itertools import product
import sympy as s
I=s.eye(2); O=s.zeros(2)
P=s.diag(1,0)
Q=s.Matrix([[F(9,25),F(12,25)],[F(12,25),F(16,25)]])
# Three questions, padded alphabet three, with exact consistency and forbidden diagonal.
Fs=[P,I-P,O,P,I-P,O,Q,I-Q,O]
L=len(Fs); questions=[list(range(i,i+3)) for i in [0,3,6]]
forb=[(2,2),(5,5),(8,8),(0,4),(1,3)]
w=[]
def add(i):w.extend([1]*i+[3]+[2]*i)
for ids in questions:
 for i in ids:add(i)
 w.append(4)
for i,j in forb:add(i);add(j);w.append(5)
w.append(6)
def code(w):
 z=F(0)
 for d in w[::-1]:z=(z+d)/16
 return z
while not 0<code(w)<F(1,max(len(w),L)):w.insert(0,0)
M=len(w);th=code(w); cs=[code(w[t:]) for t in range(M)]
# Actual time/address block model; exact per-transition checks.
a=0;acc=O.copy(); states=[]
for d in w:
 states.append((a,acc.copy()))
 if d==1:a+=1
 if d==2:a-=1
 if d==3:acc+=Fs[a]
 if d==4:assert acc==I;acc=O.copy()
 if d in [5,6]:acc=O.copy()
 assert 0<=a<L and acc.is_symmetric() and all(z>=0 and z<=1 for z in acc.eigenvals())
assert a==0 and acc==O
checks=0
for t,d in enumerate(w):
 n=(t+1)%M
 assert ((n-1)%M)*th==((t-1)%M)*th+th-(M*th if t==0 else 0)
 z=2*(16*cs[t]-d);assert 0<=z<=1 and cs[n]==z/2+(th if d==6 else 0)
 at,A=states[t];an,B=states[n]
 for j in range(L):
  nj=(j+1)%L
  assert ((nj-1)%L)*th==((j-1)%L)*th+th-(L*th if j==0 else 0)
  Sj=Fs[(at-j)%L];Sn=Fs[(an-j)%L]
  assert Sn==Fs[(at-j+(1 if d==1 else -1 if d==2 else 0))%L]
  Aj=A if j==0 else O;Bj=B if j==0 else O
  assert Bj==(Aj+(Sj if j==0 else O) if d==3 else O if d in [4,5,6] else Aj)
  if d==4:assert Aj==(I if j==0 else O)
  checks+=1
# Rational restriction of scalars for the spectral-tetris lambda 5/2.
rt=s.sqrt(3)
cols=[s.Matrix([1,0]),s.Matrix([1,0]),s.Matrix([F(1,2),rt/2]),s.Matrix([F(1,2),-rt/2]),s.Matrix([0,1])]
Ps=[v*v.T for v in cols]
assert sum(Ps,O)==F(5,2)*I
G=s.diag(1,3,1,3)
def lift(A):
 rows=[]
 for row in range(2):
  for r0 in range(2):
   rr=[]
   for col in range(2):
    v=s.expand(A[row,col]);b=v.coeff(rt);a=v-b*rt
    B=s.Matrix([[a,3*b],[b,a]]);rr+=list(B.row(r0))
   rows.append(rr)
 return s.Matrix(rows)
LP=[lift(A) for A in Ps]
assert sum(LP,s.zeros(4))==F(5,2)*s.eye(4)
for A in LP:assert A*A==A and G*A==A.T*G and all(x.is_Rational for x in A)
# Post-restriction moments need not reproduce one embedding; use actual rational trace.
fs=[LP[2],s.eye(4)-LP[2],LP[3]];n=len(fs)
tau=lambda A:F(s.trace(A),4)
F0=lambda u,i:fs[i] if u[i] else s.eye(4)-fs[i]
alpha=F(1,64*(1+3*n)**2);mu=F(1,2**n)
def h(u):
 return 1+sum(2*tau(F0(u,i))-1 for i in range(n))+sum(4*tau(F0(u,i)*F0(u,j))-2*tau(F0(u,i))-2*tau(F0(u,j))+1 for i in range(n) for j in range(i+1,n))
us=list(product([0,1],repeat=n));beta={u:(1-alpha*h(u))*mu/(1-alpha) for u in us}
assert sum(beta.values())==1 and min(beta.values())>0
for i,j in product(range(n),repeat=2):
 for a,b in product([0,1],repeat=2):
  Pi=fs[i] if a else s.eye(4)-fs[i];Pj=fs[j] if b else s.eye(4)-fs[j]
  val=alpha*tau(Pi*Pj)+(1-alpha)*sum(v for u,v in beta.items() if u[i]==a and u[j]==b)
  assert val==(F(1,4) if i!=j else F(1,2) if a==b else 0)
# Algebraic switch root signs.
p=lambda t:t**5-5*t**3+4*t-1
assert p(F(-2))==-1 and p(F(-3,2))==F(73,32) and p(F(2))==-1 and p(F(3))==119
print('PASS exact padded reader',M,'digits',L,'addresses',checks,'time-address blocks; spectral-tetris 5 rational positive-metric projections; 36 compensated bit-pair entries; switch root signs')
