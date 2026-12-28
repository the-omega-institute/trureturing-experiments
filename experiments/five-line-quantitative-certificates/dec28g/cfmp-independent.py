from fractions import Fraction as F
from random import Random
from itertools import combinations
r=Random(12620261228)
edges=[(0,1),(0,2),(0,3),(2,3),(1,3),(1,2)]
def det(M):
    A=[list(map(F,row)) for row in M];n=len(A);d=F(1)
    for k in range(n):
        p=next((j for j in range(k,n) if A[j][k]),None)
        if p is None:return F(0)
        if p!=k:A[k],A[p]=A[p],A[k];d=-d
        a=A[k][k];d*=a
        for i in range(k+1,n):
            q=A[i][k]/a
            for j in range(k+1,n): A[i][j]-=q*A[k][j]
    return d
def inv(A):
    n=len(A);d=det(A);return [[(-1)**(i+j)*det([[A[x][y] for y in range(n) if y!=i] for x in range(n) if x!=j])/d for j in range(n)]for i in range(n)]
def gram(x):
    M=[[F(int(i==j)) for j in range(4)]for i in range(4)]
    for (a,b),v in zip(edges,x):M[a][b]=M[b][a]=-v
    return M
def check(x):
    G=gram(x);Delta=-det(G)
    if Delta<=0:return False
    D=[-det([[G[a][b]for b in range(4) if b!=i]for a in range(4) if a!=i])for i in range(4)]
    A=inv(G)
    assert all(A[i][i]==D[i]/Delta and D[i]>=4 for i in range(4))
    Q=[]
    for a,b in edges:
        row=[]
        for i,j in edges:
            dAab=A[a][i]*A[j][b]+A[a][j]*A[i][b]
            dAaa=2*A[a][i]*A[a][j];dAbb=2*A[b][i]*A[b][j]
            row.append(dAab-A[a][b]*(dAaa/A[a][a]+dAbb/A[b][b])/2)
        Q.append(row)
    prodD=F(1)
    for d in D:prodD*=d
    assert det(Q)==-1/(Delta*prodD)
    broad=[3,4,5,0,1,2]
    assert det([Q[i] for i in broad])*Delta**3==Delta**2/prodD
    return True
n=0;zero=0
for _ in range(1100):
    x=[F(r.randint(2,18),2) for i in range(6)]
    if check(x):
        n+=1;zero+=1 in x
assert n>=300
# near-flat disphenoid and irregular cell controls
for k in (2,4,8,12,16,24,32):
    e=F(1,2**k)
    assert check([2,5-e,2,2,5-e,2])
    for a,b in ((2,2),(F(9,4),2),(2,F(9,4)),(F(9,4),F(9,4))):assert check([a,5-e,2,b,5-e,2])
print('exact actual normalized-inverse derivative determinant PASS',n,'genuine panels',zero,'with zero length',35,'near-flat/mixed controls')
