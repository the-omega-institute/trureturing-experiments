"""Replay the anisotropic endpoint symbol algebra for the actual two-mode model."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

import mpmath as mp

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
CHANNEL_SHA = "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"


def add_phase(table, powers, magnitude, phase):
    """Accumulate exact Gaussian rational coefficients."""
    phase %= 4
    if magnitude:
        table[powers+(phase % 2,)] += magnitude*(1 if phase<2 else -1)


def falling(n,k):
    value = 1
    for j in range(k):
        value *= n-j
    return value


def check_quadratic_commutator():
    count = 0
    for a,b in product(range(5),repeat=2):
        if a+b>4:
            continue
        left,right = defaultdict(Q),defaultdict(Q)
        # Weyl monomial normal expansion, then commute each normal term
        # with x². The factor i[D^n,x²] is
        # 2n x D^(n-1) - 2i binom(n,2)D^(n-2).
        for j in range(min(a,b)+1):
            magnitude = Q(comb(b,j)*falling(a,j),2**j)
            m,n = a-j,b-j
            if n:
                add_phase(left,(m+1,n-1),2*n*magnitude,3*j)
            if n>=2:
                add_phase(left,(m,n-2),2*comb(n,2)*magnitude,3*j+3)
        if b:
            for j in range(min(a+1,b-1)+1):
                magnitude = Q(2*b*comb(b-1,j)*falling(a+1,j),2**j)
                add_phase(right,(a+1-j,b-1-j),magnitude,3*j)
        assert {k:v for k,v in left.items() if v} == {k:v for k,v in right.items() if v}
        count += 1
    print("Exact Weyl commutator monomials",count)


def laplacian(poly):
    result = defaultdict(Q)
    for powers,value in poly.items():
        for axis,e in enumerate(powers):
            if e>=2:
                p = list(powers)
                p[axis] -= 2
                result[tuple(p)] += value*e*(e-1)
    return {k:v for k,v in result.items() if v}


def heat(poly,sign):
    result = defaultdict(Q,poly)
    term = dict(poly)
    j = 1
    while term:
        term = laplacian(term)
        for powers,value in term.items():
            result[powers] += Q(sign**j,4**j*factorial(j))*value
        j += 1
    return {k:v for k,v in result.items() if v}


def check_anti_wick():
    count = 0
    for powers in product(range(9),repeat=4):
        if sum(powers)>8:
            continue
        mono = {powers:Q(1)}
        assert heat(heat(mono,-1),1) == mono
        count += 1
    assert heat({(0,0,2,0):Q(1)},-1)=={(0,0,2,0):Q(1),(0,0,0,0):-Q(1,2)}
    print("Exact finite inverse heat round trips",count)
    count = 0
    for n1,n2,m in product(range(6),range(6),range(5)):
        moment = sum(comb(m,k)*Q(factorial(n1+k),factorial(n1))
                    *Q(factorial(n2+m-k),factorial(n2)) for k in range(m+1))
        assert moment == Q(factorial(n1+n2+m+1),factorial(n1+n2+1))
        count += 1
    print("Exact two-oscillator radial Gamma moments",count)


def physical_polynomial(channel,two,X):
    canon = channel["frozen_symbol"](two,X)
    time = mp.sqrt(channel["real"](X))
    sound_speed = 1/mp.sqrt(3)
    volume = (2*mp.pi)**3
    alpha = mp.sqrt(2/volume)/(3*sound_speed)
    gamma = 3*alpha**2/time
    forward = [[mp.mpf(0) for _ in range(4)] for _ in range(4)]
    for mode in range(2):
        omega = sound_speed*(mode+1)
        d = alpha*mp.sqrt(omega)/mp.sqrt(gamma)
        b = 1/(omega*time)
        axis = 2*mode
        forward[axis][axis] = -2*d*b
        forward[axis][axis+1] = d
        forward[axis+1][axis] = 3*d*b
        forward[axis+1][axis+1] = -3*d
        assert abs(3*d*d*b-1)<mp.mpf("1e-65")
    return channel["substitute"](canon,forward)


def stationary_rotation(channel,poly):
    pure = {powers:value for powers,value in poly.items()
            if sum(powers)==4 and powers[0]==powers[1]==0}
    def angular(theta):
        c,s = mp.cos(theta),mp.sin(theta)
        return sum(value*c**powers[2]*s**powers[3] for powers,value in pure.items())
    def slope(theta):
        c,s = mp.cos(theta),mp.sin(theta)
        total = mp.mpf(0)
        for powers,value in pure.items():
            a,b = powers[2:]
            if a:
                total -= a*value*c**(a-1)*s**(b+1)
            if b:
                total += b*value*c**(a+1)*s**(b-1)
        return total
    theta = mp.findroot(slope,(mp.mpf("1.42"),mp.mpf("1.44")))
    c,s = mp.cos(theta),mp.sin(theta)
    rows = channel["identity_rows"]()
    rows[2][2],rows[2][3] = c,-s
    rows[3][2],rows[3][3] = s,c
    rot = channel["substitute"](poly,rows)
    epsilon = -rot[(0,0,4,0)]
    assert epsilon>0
    assert abs(rot.get((0,0,3,1),0))<mp.mpf("1e-62")
    # Form the transverse Hessian coefficient matrix in (ξ2,q1,ξ1).
    matrix = mp.matrix(3,3)
    variables = (3,0,1)
    for i,j in product(range(3),repeat=2):
        powers = [0,0,2,0]
        powers[variables[i]] += 1
        powers[variables[j]] += 1
        matrix[i,j] = rot.get(tuple(powers),0)/(1 if i==j else 2)
    eigenvalues = mp.eigsy(matrix,eigvals_only=True)
    assert max(eigenvalues)<0
    print("epsilon",mp.nstr(epsilon,12),"stationary angle",mp.nstr(theta,12),
          "largest transverse coefficient",mp.nstr(max(eigenvalues),12))
    # The exact selection pattern survives any block-diagonal rotation.
    # Coefficient roundoff can introduce tiny forbidden monomials.
    for powers,value in rot.items():
        if sum(powers)==4 and powers[2]==3:
            assert abs(value)<mp.mpf("1e-62")
        if sum(powers)==3:
            assert powers[0]+powers[1]==2 and powers[2]+powers[3]==1
    return epsilon


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--two",type=Path,default=sibling/
        "radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--channels",type=Path,default=sibling/
        "radiation-two-standing-quantum-channels/ch39-radiation-two-standing-quantum-channels.py")
    args = parser.parse_args()
    for path,digest in ((args.two,TWO_SHA),(args.channels,CHANNEL_SHA)):
        assert sha256(path.read_bytes()).hexdigest()==digest
    check_quadratic_commutator()
    check_anti_wick()
    mp.mp.dps=85
    two,channel = run_path(str(args.two)),run_path(str(args.channels))
    values = []
    for X in map(Q,("0.02745","0.027455","0.02745537")):
        values.append(stationary_rotation(channel,physical_polynomial(channel,two,X)))
    assert values[0]>values[1]>values[2]>0
    print("Actual stationary rotation and subcritical degeneration diagnostics passed.")


if __name__=="__main__":
    main()
