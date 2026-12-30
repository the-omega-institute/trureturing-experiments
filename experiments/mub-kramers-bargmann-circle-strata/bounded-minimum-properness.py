from itertools import product
# All coefficients of nonzero-flat normalized chirps over F3.
for a,b,c,d in product([1,2],repeat=4):
    if (c-a)%3 and (d-a)%3:
        assert (a+b-c-d)%3!=0
# In Z[w]/(w²+w+1), cubic-root phase ratio choices other than 1 or theta
# leave only theta²; the coefficient q/p solves a nonzero linear equation.
W=[(1,0),(0,1),(-1,-1)]
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def norm(a):return mul(a,(a[0]-a[1],-a[1]))[0]
for k in [1,2]:
    assert set(range(3))-{0,k}=={2*k%3}
    theta=W[k]; sigma=W[2*k%3]
    assert norm(sub(W[0],sigma))==norm(sub(theta,sigma))==3
print('PASS all finite quadratic and two-phase ratio cases')
