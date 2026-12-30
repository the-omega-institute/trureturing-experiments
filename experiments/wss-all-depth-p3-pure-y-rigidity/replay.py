from itertools import product
def beta(v):return (v[0],(v[0]+v[1])%3)
def T(v):return (0,v[0])
def B(v,w,J):return J*(v[0]*w[1]-v[1]*w[0])%3
b0=(1,0);b1=T(b0)
checks=0
for J in range(3):
    for v,w in product(product(range(3),repeat=2),repeat=2):
        assert B(beta(v),beta(w),J)==B(v,w,J);checks+=1
    xs=[b0,beta(b0),beta(beta(b0))]
    correction=2*sum(B(xs[i],xs[j],J) for i in range(3) for j in range(i+1,3))%3
    phi=(-correction)%3
    assert phi==J
    d0=B(b0,beta(b0),J);d1=B(b0,beta(b1),J)
    assert d0==d1==J
    assert ((phi-(phi+3*d0+d1))%3==0)==(J==0)
print('PASS',checks,'bilinear invariance and 3 exhaustive central consistency cases')
