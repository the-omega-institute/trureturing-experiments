import sympy as S
from itertools import combinations,permutations,product
# Proper midpoint geometry literal six equations.
a,b,c,w,h=S.symbols('a b c w h',real=True)
n=S.Matrix([a,b,c]);I=S.eye(3);one=S.ones(3,1)
K=S.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
S0=w*I+(1-w)*n*n.T
Fm=S0-h*K;Fp=S0+h*K
rr=S.symbols('r:9');R=S.Matrix(3,3,rr)
F=[Fm,Fp,R]
def e(p,q,r):return F[q][:,0].dot(F[r][:,1])+F[p][:,0].dot(F[r][:,2])+F[p][:,1].dot(F[q][:,2])
def red(f):
 f=S.rem(S.expand(f),h*h-(1-w*w),h)
 return S.factor(S.rem(S.expand(f),c*c-(1-a*a-b*b),c))
E=[];Fs=[]
# i=1: p,q,r positions; i=2: p,r,q; i=3: r,p,q
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 ei,ej,ek=I[:,i],I[:,j],I[:,k]
 E.append((S0*ei).dot(R*(ej+ek)))
 Fs.append(n.cross(ei).dot(R*(ej-ek)))
pairs=[((0,1,2),(1,0,2),1),((0,2,1),(1,2,0),-1),((2,0,1),(2,1,0),1)]
for i,(p,q,sg) in enumerate(pairs):
 j,k=(i+1)%3,(i+2)%3
 assert red(e(*p)+e(*q)-2*(E[i]+2*(1-w*w)*n[j]*n[k]))==0
 assert red(sg*(e(*p)-e(*q))-2*h*(Fs[i]-2*w*n[i]))==0
# S and linear combination identities: no norm reduction needed for coefficients.
P=a*b*c;P2=a*a*b*b+a*a*c*c+b*b*c*c; P3=P*P
Smat=2*w*S.diag(1/a,1/b,1/c)-one*(w*S.Matrix([1/a,1/b,1/c])+(1-w)*n).T
Sprime=(P*Smat).applyfunc(S.cancel)
T=w*w+(1-w*w)*P2; A=w*w*P2+(1-w*w)*P3
C=S.zeros(3)
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 C[i,i]=T-2*((1-w*w)*n[j]**2*n[k]**2+w*w*n[i]**2)
 C[i,j]=C[j,i]=(1-w*w)*n[i]**2*n[j]**2-w*w*n[k]**2
 combo=E[i]/n[i]-E[j]/n[j]-E[k]/n[k]-w*Fs[i]/(n[j]*n[k])+w*Fs[j]/(n[i]*n[k])+w*Fs[k]/(n[i]*n[j])
 assert S.cancel(combo-2*(Smat*R)[i,i])==0
 rhs=[-2*(1-w*w)*n[(l+1)%3]*n[(l+2)%3]for l in range(3)];frhs=[2*w*n[l]for l in range(3)]
 value=P*(rhs[i]/n[i]-rhs[j]/n[j]-rhs[k]/n[k]-w*frhs[i]/(n[j]*n[k])+w*frhs[j]/(n[i]*n[k])+w*frhs[k]/(n[i]*n[j]))/2
 assert red(S.cancel(value-C[i,i]))==0
 combo2=-E[k]/n[k]-w*Fs[k]/(n[i]*n[j])
 assert S.cancel(combo2-(Smat*R)[i,j]-(Smat*R)[j,i])==0
 assert S.cancel(P*(-rhs[k]/n[k]-w*frhs[k]/(n[i]*n[j]))/2-C[i,j])==0
assert red(S.trace(C)-T)==0
assert red(sum(v*v for v in Sprime)-3*A)==0
assert red(Sprime.det(method='domain-ge')+4*w*w*P*P)==0
Adj=Sprime.adjugate();assert red(sum(v*v for v in Adj)-8*w*w*P*P*T)==0
SS=Sprime*Sprime.T
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
 assert red(SS[i,i]-A)==0
 assert red(SS[i,j]-(w*w*(2*n[i]**2*n[j]**2-P2)+(1-w*w)*P3))==0
 # diagonal parity not needed; offdiag factor is exact
 factor=(w*w*n[k]**2-(1-w*w)*n[i]**2*n[j]**2)*(T-3*((1-w*w)*n[i]**2*n[j]**2+w*w*n[k]**2))
 assert red((C*C-SS)[i,j]-factor)==0
# Davenport determinant in signed diagonal singular values.
p,q,r,l=S.symbols('p q r l');v=[p+q+r,p-q-r,-p+q-r,-p-q+r]
N=p*p+q*q+r*r;A2=p*p*q*q+p*p*r*r+q*q*r*r
assert S.expand(S.prod(l-t for t in v)-(l**4-2*N*l*l-8*p*q*r*l+N*N-4*A2))==0
assert S.expand(l**4-6*A*l*l+32*w*w*P*P*l+9*A*A-32*w*w*P*P*T-((l*l-3*A)**2+32*w*w*P*P*(l-T)))==0
# quaternion square symmetric invariant and exceptional matching case.
s,x,y,z=S.symbols('s x y z');al=[s,(1-s)*x,(1-s)*y,(1-s)*z];sig2=sum(u*v for u,v in combinations(al,2));sig3=sum(u*v*t for u,v,t in combinations(al,3))
P2x=x*y+x*z+y*z;P3x=x*y*z;Tx=s+(1-s)*P2x;Ax=s*P2x+(1-s)*P3x
def sumred(f):return S.factor(S.rem(S.expand(f),z-(1-x-y),z))
assert sumred((1-s)*Tx-sig2)==0
assert sumred((1-s)**2*Ax-sig3)==0
a0,a1,a2,a3=S.symbols('a0:4');m1=a0*a1+a2*a3;m2=a0*a2+a1*a3;m3=a0*a3+a1*a2
assert S.factor(m1-m2)==(a0-a3)*(a1-a2)
assert S.factor(m1-m3)==(a0-a2)*(a1-a3)
aa,bb=S.symbols('aa bb')
assert S.factor(((3*aa*bb+3*bb*bb)**2-3*(3*aa*bb*bb+bb**3)+12*aa*bb**3).subs(aa,1-3*bb))==0
# scalar-zero boundary norm identity
x1,x2,x3=S.symbols('x1 x2 x3',nonzero=True,real=True);n0=S.Matrix([x1,x2,x3]);ll=S.Matrix([x2*x3/x1-x1*x3/x2-x1*x2/x3,x1*x3/x2-x1*x2/x3-x2*x3/x1,x1*x2/x3-x1*x3/x2-x2*x3/x1])
PP=[x1*x1*x2*x2,x1*x1*x3*x3,x2*x2*x3*x3]
assert S.simplify((ll.dot(ll)-n0.dot(n0))*x1*x1*x2*x2*x3*x3-S.Rational(3,2)*sum((u-v)**2 for u,v in combinations(PP,2)))==0
# Literal exact sign pattern identity for n8/n12 possible t values.
for N0 in [8,12]:
 allowed=[t for t in range(-N0,N0+1)if all((N0+t*e)%8==0 and N0+t*e>=0 for e in [-1,1])]
 if N0==8:assert allowed==[-8,0,8]
 else:assert allowed==[-12,-4,4,12]
# all legal h-profile partitions for n8,n12 and 4p examples.
def profiles(N):
 ds=[d for d in range(2,N)if N%d==0];out=[]
 def rec(v,m):
  if m==N-1:
   if len(v)>1:out.append(tuple(v))
   return
  for d in ds:
   if (not v or d>=v[-1]) and m+d-1<=N-1 and all(N%(d*h)==0 for h in v):rec(v+[d],m+d-1)
 rec([],0);return out
assert set(profiles(8))=={(2,)*7,(2,)*4+(4,)}
assert set(profiles(12))=={(2,)*11,(2,)*6+(6,),(2,)*9+(3,)}
for p in [3,5,7,11]:
 N=4*p;assert set(profiles(N))=={(2,)*(N-1),(2,)*(2*p)+(2*p,),(2,)*(3*p)+(p,)}
for p in [3,5,7,11]:assert profiles(p*p)==[(p,)*(p+1)]
# parity proof for mixed n8 flat coefficient matrix
for eps in product((-1,1),repeat=6):
 E=S.zeros(4)
 for (i,j),v in zip(combinations(range(4),2),eps):E[i,j]=E[j,i]=v
 assert int(E.det())%2
# support count and Parseval integer saturation
assert 21%2==1 and 9*4*4==12**2
print('PASS exact literal midpoint sums/differences, six symmetric-part coefficient identities, trace and three invariants, signed Davenport polynomial, exceptional matching and all offdiag factors, scalar-zero norm identity, n8/n12 and prime-square/4p profiles, 64 signed parity panels')
