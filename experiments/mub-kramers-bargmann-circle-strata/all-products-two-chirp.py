# Exact cyclotomic integer arithmetic in Z[w]/(w²+w+1).
from itertools import product
W=[(1,0),(0,1),(-1,-1)]
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def sm(a):
    z=(0,0)
    for x in a:z=add(z,x)
    return z
def w(k):return W[k%3]
assert len({tuple((k*i+h)%3 for i in range(3)) for k in [1,2] for h in range(3)})==6
rows=0
for a,b,c in product(range(3),repeat=3):
    assert len([(g,d,e) for g,d,e in product(range(3),repeat=3) if all((g+d*i+e*i*i)%3==j for i,j in enumerate((a,b,c)))])==1
for c,d,k in product(range(3),range(3),[1,2]):
    # Four formal coefficients |A|², |B|², conj(A)B, conj(B)A
    xi=lambda i:w(c*i*i+d*i)
    C=[]
    for shift,offset in [(0,0),(0,k),(k,k),(-k,0)]:
        C.append(sm(mul(mul(w(-c*i*i-d*i),xi(i+1)),w(shift*i+offset)) for i in range(3)))
    if c==0:
        assert C[2:]==[(0,0),(0,0)]
        assert C[0]!=(0,0) and C[1]!=(0,0)
        assert mul(C[1],w(-d))[1]!=0
    else:
        assert C[:2]==[(0,0),(0,0)]
        assert sum(x!=(0,0) for x in C[2:])==1
    rows+=1
assert len({((j-i)%3,(-j-i)%3) for i,j in product(range(3),repeat=2)})==9
print('PASS exact phase permutations, quadratic interpolation and',rows,'two-chirp autocorrelation coefficient patterns')
