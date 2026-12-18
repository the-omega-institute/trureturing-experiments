from fractions import Fraction as F
from itertools import combinations
# Complex entries are rational pairs, with z=(3+4i)/5 and Re z=3/5.
# Sample SPD target C from a real positive definite congruence.
from flint import fmpq,fmpq_mat,acb,acb_mat,arb,ctx
ctx.prec=208
points=[(0,1,4),(1,0,4),(3,2,2),(2,2,3),(2,3,2)]
def build(C,x):
    z=acb(x,(1-x*x).sqrt())
    h=[acb(1),z,z.conjugate()]
    target=acb_mat([[h[i]*C[i][j]*h[j].conjugate() for j in range(3)]for i in range(3)])
    a=C[0][1];b=C[1][2];c=C[0][2]
    d=2*(1+abs(a));t=a/d
    e=(b/d+t*c)/(1-t*t);f=-c-t*e
    P=acb_mat([[1,t],[t,1]]);S=P.inv()
    X=acb_mat([[0,z],[d,0],[e,f]])
    induced=X*P*X.conjugate().transpose()
    B=acb_mat([[0,2*x*a,0],[2*x*a,0,2*x*b*z],[0,2*x*b*z.conjugate(),0]])
    for i in range(3):B[i,i]=target[i,i]+induced[i,i]
    residual=B-induced-target
    assert all(residual[i,j].contains(0) for i in range(3) for j in range(3))
    for i,j in combinations(range(5),2):
        val=B[i,j] if j<3 else X[i,j-3] if i<3 else S[i-3,j-3]
        ds=sum((a-b)**2 for a,b in zip(points[i],points[j]))
        if ds>12:assert val.contains(0);continue
        phase=z if ds==12 and sum(points[i])<sum(points[j]) else z.conjugate() if ds==12 else acb(1)
        assert (val/phase).imag.contains(0)
for a,b,c in [(1,2,-1),(0,2,3),(-1,0,2),(2,-1,0),(0,0,0)]:
    C=[[arb(10),arb(a),arb(c)],[arb(a),arb(10),arb(b)],[arb(c),arb(b),arb(10)]]
    for x in ['-.5745','-.54198','.6']:build(C,arb(x))
print('All 15 Schur lifts preserve the prescribed masses, support and edge-phase lines.')
