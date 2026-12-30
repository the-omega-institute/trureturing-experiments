from fractions import Fraction as F
from itertools import product
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mk(k,v,x,xc,y,yc):
    assert k*k+1==v*v and x*x+xc*xc==2 and y*y+yc*yc==2
    assert x>1 and y>1
    r=x/v;q=y/v;p=k*r;s=k*q;delta=p*s-q*r
    a=abs(delta)*xc/y;b=abs(delta)*yc/x
    P=((p,q),(r,s));Q=((s*a/delta,-r*b/delta),(-q*a/delta,p*b/delta))
    A=tuple(tuple((P[i][j]+Q[i][j])/2 for j in range(2)) for i in range(2))
    B=tuple(tuple((P[i][j]-Q[i][j])/2 for j in range(2)) for i in range(2))
    X=(A[0]+B[0],A[1]+B[1],B[0]+A[0],B[1]+A[1])
    assert all(t>0 for row in X for t in row)
    assert all(dot(row,row)==1 for row in X)
    cols=list(zip(*X));assert all(dot(col,col)==1 for col in cols)
    E=(a,b,-a,-b);K=(1,1,-1,-1)
    assert all(sum(K[k]*cols[i][k]*cols[j][k] for k in range(4))==(E[i] if i==j else 0) for i in range(4) for j in range(4))
    assert sum(E)==0 and sum(1/v for v in E)==0
    assert all(A[0][j]*A[1][j]==B[0][j]*B[1][j] for j in range(2))
    assert A[0][0]*B[1][0]+B[0][0]*A[1][0]==A[0][1]*B[1][1]+B[0][1]*A[1][1]
    signs=((1,1,1,1),(1,1,-1,-1),(1,-1,-1,1),(1,-1,1,-1))
    U=tuple(tuple(signs[i][j]*X[i][j] for j in range(4)) for i in range(4))
    assert all(dot(U[i],U[j])==(i==j) for i in range(4) for j in range(4))
    return a!=b
K=[(F(3,4),F(5,4)),(F(5,12),F(13,12)),(F(4,3),F(5,3))]
R=[(F(31,25),F(17,25)),(F(23,17),F(7,17)),(F(119,101),F(79,101))]
n=neq=0
for (k,v),(x,xc),(y,yc) in product(K,R,R):
    neq+=mk(k,v,x,xc,y,yc);n+=1
print("actual positive common-cut rational lifts",n,"with unequal nonzero E magnitudes",neq)
