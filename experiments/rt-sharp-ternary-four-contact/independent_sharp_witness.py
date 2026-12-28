# Independent exact four-type contact and optimum price audit.
import sympy as S
from fractions import Fraction as F
r=F(99,100);D=r*r-r+1;a=(1-r)**2/D;b=1/D;c=r*r/D
assert 0<a<1 and b>c>0 and a+b+c==2 and b*c==(1-a)**2
M0=[[1+a if i==j else b if (j-i)%3==1 else c for j in range(3)]for i in range(3)]
g=[F(1),1/r**2,1/r**4];M=[[M0[i][j]*g[j]/g[i]for j in range(3)]for i in range(3)]
t=c*c/b;assert 0<t<1 and all(M[i][j]==t for i in range(3)for j in range(i))
B=[[M[i][j]-t for j in range(3)]for i in range(3)];assert all(z>=0 for row in B for z in row)
n=[1,2,3];gamma=[sum(n[i]*B[i][j]for i in range(3))for j in range(3)]
assert all(0<z<1 for z in gamma)
# Homogeneous squared amplitudes, no square roots or numerical optimizer.
types=[([F(1)]*3,[F(1)]*3,[1]*3)]
for i,j in [(0,1),(1,2),(2,0)]:
 X=[F(0)]*3;Y=X[:];z=[0]*3
 X[i]=Y[i]=F(1);X[j]=r;Y[j]=1/r;z[i]=z[j]=1
 types.append((X,Y,z))
Ns=[];Ls=[]
for X0,Y0,z in types:
 X=[X0[i]/g[i]for i in range(3)];Y=[Y0[i]*g[i]for i in range(3)]
 N=[[Y[i]*X[j]for j in range(3)]for i in range(3)]
 L=[[z[i]*z[j]for j in range(3)]for i in range(3)]
 assert all(X[i]*Y[i]==z[i]**2 for i in range(3))
 assert sum(M[i][j]*N[i][j]for i in range(3)for j in range(3))==sum(sum(row)for row in L)
 Ns.append(N);Ls.append(L)
# Independent equation matrix directly from literal contact moments, with order (triple,01,12,20).
A=S.Matrix([[S.Rational(Ns[k][i][j]-F(n[i],n[j])*Ls[k][j][j])for k in range(4)]for i,j in [(0,1),(1,2),(0,2)]])
assert A.rank()==3
kernel=A.nullspace();assert len(kernel)==1
v=kernel[0]/kernel[0][0];assert all(x>0 for x in v)
v=list(map(F,v))
N=[[sum(v[k]*Ns[k][i][j]for k in range(4))for j in range(3)]for i in range(3)]
L=[[sum(v[k]*Ls[k][i][j]for k in range(4))for j in range(3)]for i in range(3)]
pi=[F(L[j][j],n[j])for j in range(3)]
reverse=[]
for i in range(3):
 for j in range(3):
  gap=pi[j]*n[i]-N[i][j]
  assert gap==0 if i<=j else gap>0
  if i>j:reverse.append(gap)
SN=sum(map(sum,N));SL=sum(map(sum,L));assert SL==t*SN+sum(x*y for x,y in zip(pi,gamma))
assert v==[1,F(90319793320300,4148600127903),F(189109700,8821197),F(9027701497,882119700)]
print('unique four-contact ray',v,'caps',gamma,'prices',pi)
print('reverse slacks',reverse,'normalization',SN,'loss',t)
