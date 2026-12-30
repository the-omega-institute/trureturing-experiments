from fractions import Fraction as F
from itertools import product
cnt=0
for a,b,c,d in product(range(1,7),repeat=4):
    n=a+b+c+d;a,b,c,d=map(lambda z:F(z,n),(a,b,c,d))
    x=(a,b,c,d);f=tuple(t*(1-t) for t in x)
    rows=[]
    for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        delta=(f[i]+f[j]-f[k]-f[l])/2
        v=(1-delta*(1/x[i]+1/x[j]))/sum(1/t for t in x)
        u=v+delta
        assert u==x[i]*x[j] and v==x[k]*x[l]
        r=[0]*4;r[i]=u/x[i];r[j]=u/x[j];r[k]=v/x[k];r[l]=v/x[l]
        assert sum(r)==1;rows.append(r)
    B=[x,*rows]
    assert all(sum(row[j] for row in B)==1 for j in range(4))
    assert B==[x,[b,a,d,c],[c,d,a,b],[d,c,b,a]]
    cnt+=1
print("exact positive star reconstruction",cnt)
