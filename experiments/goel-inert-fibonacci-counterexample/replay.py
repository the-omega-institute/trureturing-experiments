from math import gcd,isqrt
p=2217500712416900346593531651772013170611413
q=5531
k=400922204378394566370191945719040529852
chain=[p,1207047532743000154430278881961,24355277093280874786728791,8735720852249767679,1915601390489,132954011,1899343,2069]
assert all(chain[-1]%d for d in range(2,isqrt(chain[-1])+1))
assert all(q%d for d in range(2,isqrt(q)+1))
for n,r in zip(chain,chain[1:]):
    assert (n-1)%r==0 and r*r>n
    assert pow(2,n-1,n)==1 and gcd(pow(2,(n-1)//r,n)-1,n)==1
# Pocklington inductively proves primality of every member, starting from 2069.
assert p==k*q+1 and k>=4 and k%2==0 and q!=5
assert p%5==3 and q%5==1
assert 2*q+1==13*23*37
def fib_pair(n,m):
    a,b=0,1
    for i in range(n):
        a,b=b,(a+b)%m
    return a,b
assert fib_pair(553,p)[0]==0
assert all(fib_pair(i,p)[0]!=0 for i in range(1,553))
assert fib_pair(1106,q)==(0,1)
assert all(fib_pair(i,q)!=(0,1) for i in range(1,1106))
assert fib_pair(553,q)==(3639,4585)
assert fib_pair(158,q)==(2166,912)
assert fib_pair(14,q)==(377,610)
assert 1106==2*553 and 553==7*79 and (k*k-4)%553==0
print('Pocklington rows',len(chain)-1,'rank 553, period 1106, k',k,'inert p',p%5)
