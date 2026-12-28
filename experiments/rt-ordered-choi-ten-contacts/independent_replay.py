# Independent ordered Choi merge identity and anchored ten-contact exact arithmetic.
import sympy as S
from fractions import Fraction as F
from itertools import combinations
p,q,b,C,D,r=S.symbols('p q b C D r')
den=(b+D*q)*(b+C*q+D*p)*(b+D*(p+q))
lhs=p/(b+C*q+D*p)+q/(b+D*q)-(p+q)/(b+D*(p+q))
assert S.cancel(den*lhs-p*q*(-b*(C-2*D)+D**2*(p+q)))==0
D0=r*r-r+1;t=r**4/D0;U=1/(r*r*D0);a=(1-r)**2/D0
assert S.cancel(1+a-t-(1-r)*(r+2))==0
assert S.cancel(U-t-2*(1+a-t)-(1-r)**2*(r*r+3*r+1)/r**2)==0
assert F(99,100)**2*(F(99,100)**2+3*F(99,100)+1)/9>F(1,2)
N=4;types=list(combinations(range(N),2))+list(combinations(range(N),3));coords=[(i,i)for i in range(N)]+list(combinations(range(N),2))
def entry(i,j,S0):
 if i not in S0 or j not in S0:return S.Integer(0)
 if i==j:return S.Integer(1)
 return r**((3 if len(S0)==2 else 2)*(S0.index(j)-S0.index(i)))
A=S.Matrix([[entry(i,j,S0)for S0 in types]for i,j in coords])
det=S.factor(A.det());assert S.cancel(det-r**14*(r-2)*(r*r-r+1)**2*(2*r*r-3*r+4))==0
q0=F(999,1000);D0= q0*q0-q0+1;t=q0**4/D0;U=1/(q0*q0*D0);a=(1-q0)**2/D0;M=[[1+a if i==j else U if i<j else t for j in range(N)]for i in range(N)]
p01=(6*q0**6-3*q0**4-3*q0**3+2*q0*q0+q0-1)/(3*q0*(1-q0)*(2*q0**3-1)*(q0*q0+q0+1))
p12=(q0+1)*(3*q0*q0-q0-1)/(3*q0*(1-q0)*(q0*q0+q0+1))
p02=(3*q0**5-2*q0*q0-q0+1)/(3*q0*(1-q0)*(q0*q0+q0+1))
p0=[1+p01+p02,(1+p01+p12)/2,(1+p12+p02)/3]
n=[1,2,4,6];na=[17,40,60,3];g=[0,1,2,0];w=[F(17,20),F(1),F(1),F(3,20)]
pi=[w[i]*p0[g[i]]/20 for i in range(N)]
weights=list(map(F,A.subs(r,S.Rational(q0)).inv()*S.Matrix([S.Rational(n[i]*pi[j])for i,j in coords])))
for lam,l in zip(weights,[135,34,12,145,62,173,63,24,13,13]):assert l<20*lam<l+1
Nm=[[F(0)for j in range(N)]for i in range(N)];Lm=[[F(0)for j in range(N)]for i in range(N)]
for mass,S0 in zip(weights,types):
 Q=[F(0)]*N;P=Q[:]
 for i,j in enumerate(S0):
  P[j]=q0**(i*(3 if len(S0)==2 else 2));Q[j]=1/P[j]
 assert sum(M[i][j]*Q[i]*P[j]for i in range(N)for j in range(N))==len(S0)**2
 for i in S0:
  for j in S0:Nm[i][j]+=mass*Q[i]*P[j];Lm[i][j]+=mass
for i in range(N):
 for j in range(N):
  gap=pi[j]*n[i]-Nm[i][j];assert gap==0 if i<=j else gap>0
# Build anchor from its four literal homogeneous contact types, cloned by w.
An=[[F(0)for j in range(N)]for i in range(N)];Al=[[F(0)for j in range(N)]for i in range(N)]
for mass,S0 in [(F(1),(0,1,2)),(p01,(0,1)),(p12,(1,2)),(p02,(0,2))]:
 X=[F(0)]*3;Y=X[:]
 for i,j in enumerate(S0):X[j]=q0**(i*(3 if len(S0)==2 else 2));Y[j]=1/X[j]
 for i in range(N):
  for j in range(N):
   An[i][j]+=mass*w[i]*w[j]*Y[g[i]]*X[g[j]]
   if g[i]in S0 and g[j]in S0:Al[i][j]+=mass*w[i]*w[j]
caps=[]
for j in range(N):
 c=F(0)
 for i in range(N):
  Mij=M[g[i]][g[j]];gap=pi[j]*na[i]-An[i][j];assert gap>=0 and (Mij==t or gap==0)
  c+=n[i]*(M[i][j]-t)+na[i]*(Mij-t)
 caps.append(c)
assert caps==[F(62979,1000000),F(83839104979,332667000000),F(63220626097,110889000000),F(119755164967,998001000000)]
assert all(0<c<F(3,4)for c in caps)
SN=sum(map(sum,Nm))+sum(map(sum,An));SL=sum(map(sum,Lm))+sum(map(sum,Al));assert SL==t*SN+sum(c*p for c,p in zip(caps,pi))
print('PASS merge, determinant',det,'all ten positive,16+16 exact price routes and caps',caps,'joint normalization',SN)
