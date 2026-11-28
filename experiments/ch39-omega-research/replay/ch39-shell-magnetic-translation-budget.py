"""固定双高度壳传播在普通及有理磁平移下的精确重数条件。"""
from itertools import product
from math import gcd

from flint import arb


def verify_torus(q,k):
    s = q//gcd(q,k)
    sites = tuple(product(range(q),repeat=2))
    def act(which,state):
        x,y,phase = state
        if which=="U":
            return (x+1)%q,y,phase
        if which=="V":
            return x,(y+1)%q,(phase+k*x)%q
        if which=="R":
            return (x+1)%q,y,(phase+k*y)%q
        return x,(y+1)%q,phase
    def word(ops,x,y):
        state = x,y,0
        for op in reversed(ops):
            state = act(op,state)
        return state
    central_orbits = {}
    for x,y in sites:
        u,v = word("UV",x,y),word("VU",x,y)
        assert u[:2]==v[:2] and (u[2]-v[2]+k)%q==0
        for left in "UV":
            for right in "RS":
                assert word(left+right,x,y)==word(right+left,x,y)
        assert word("U"*s,x,y)==((x+s)%q,y,0)
        assert word("V"*s,x,y)==(x,(y+s)%q,0)
        central_orbits[x%s,y%s] = central_orbits.get((x%s,y%s),0)+1
    assert len(central_orbits)==s*s and set(central_orbits.values())=={(q//s)**2}
    return s


def verify():
    for q in range(1,13):
        for k in range(q):
            s = verify_torus(q,k)
            assert s==1 if k==0 else s>1
    assert min(q for q in range(1,5) if any(3*(q//gcd(q,k))>=7 for k in range(q)))==3
    gap = arb("0.00082545908")
    bound = (4*gap/14).sqrt()
    assert bound>arb(".01535726") and 4*gap/14>arb(".00023584545")
    for q in (3,4,5,6):
        mean = sum(min(x,q-x) for x in range(q))
        assert mean==q*q//4
        print("普通方格边长及精确双高度嵌入强制的单位平移交换子下界",
              q,(bound*q/(2*mean)).str(10),flush=True)


if __name__=="__main__":
    verify()
