"""Dual certificate for the 49 ordered addresses avoiding one cube vertex."""
from functools import cache
from math import comb

import sympy as sp
from sympy.physics.wigner import clebsch_gordan
from flint import arb, arb_mat, ctx

from verify import RECIPROCAL_SUCCESS

ctx.prec = 384

def identity(d):
    return arb_mat([[int(i==j) for j in range(d)] for i in range(d)])

@cache
def coupling(spin,k,t):
    value = clebsch_gordan(sp.Rational(7,2), sp.Rational(7,2), spin,
                           sp.Rational(7,2)-k, sp.Rational(7,2)-t, 7-k-t)
    sq = value**2
    assert sq.is_Rational
    return int(sp.sign(value))*(arb(int(sq.p))/int(sq.q)).sqrt()

def endpoint_frame():
    # Gram operator of the eight seven-copy signal columns. Both threefold
    # rings have real phase average, and the south ring is shifted by pi.
    frame=arb_mat(8,8)
    sqrt2=arb(2).sqrt()
    sqrt3=arb(3).sqrt()
    for k in range(8):
        for t in range(8):
            if (k-t)%3:
                continue
            m=k+t
            rings=sqrt2**(14-m) + (-1)**m*sqrt2**m
            frame[k,t]=int(k==t and k in (0,7))+3*arb(comb(7,k)*comb(7,t)).sqrt()*rings/sqrt3**14
    inverse=frame.inv()
    # The omitted signal is the north pole, whose column is e_0.
    north=arb_mat([[inverse[k,0]] for k in range(8)])
    g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
    remaining = (inverse - north * north.transpose()) * g
    assert remaining.trace().contains(7)
    return remaining

def certificate(parity, frame):
    spins=range(parity,8,2)
    coordinates=[(spin,m) for spin in spins for m in range(-spin,spin+1)]
    n=len(coordinates)
    transform=arb_mat(n,64)
    for i,(spin,m) in enumerate(coordinates):
        for k in range(8):
            t=7-m-k
            if 0 <= t < 8:
                transform[i,8*k+t]=coupling(spin,k,t)
    pair=arb_mat([[frame[i//8,j//8]*frame[i%8,j%8] for j in range(64)] for i in range(64)])
    H=transform*pair*transform.transpose()
    B=arb_mat(n,n)
    for i,(spin,_) in enumerate(coordinates):
        B[i,i] = arb(2*spin+1).sqrt()
    V=H*B
    blocks=[]
    start=0
    for spin in spins:
        d=2*spin+1
        rows=arb_mat([[V[i,j] for j in range(n)] for i in range(start,start+d)])
        gram=rows*rows.transpose()
        I=identity(d)
        # With 0 <= gram <= 15 * 49^2 I, the scalar iteration stays below
        # the inverse square root on every strictly positive eigenspace.
        p=I/256
        for _ in range(23):
            p=p*(3*I-gram*p*p)/2
        block=(p*rows)*arb(d).sqrt()
        blocks.extend(block.tolist())
        start+=d
    Y=arb_mat(blocks)
    return ((Y.transpose()*H)*Y).trace()

if __name__ == "__main__":
    frame = endpoint_frame()
    even = certificate(0, frame)
    odd = certificate(1, frame)
    assert 30222 < 100 * even and 100 * even < 30223
    assert 61096 < 100 * odd and 100 * odd < 61097
    print("even and odd dual scores", even, odd)
    print("singlet-only minimum over 49 cells is strictly below (280/369)^2/912")
