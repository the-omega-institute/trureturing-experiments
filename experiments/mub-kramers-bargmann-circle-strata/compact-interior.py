# Exact finite Fourier-character orthogonality and purity implications.
from itertools import product
W=[(1,0),(0,1),(-1,-1)]
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def sm(L):
    a=(0,0)
    for b in L:a=add(a,b)
    return a
for j,k in product(range(3),repeat=2):
    assert sm([W[((j-k)*i)%3] for i in range(3)])==((3,0) if j==k else (0,0))
for a,b,c in product(range(5),repeat=3):
    if a*b==b*c==c*a:
        assert len({a,b,c})<3
print('PASS exact orthogonal Fourier characters and adjacent equality cases')
