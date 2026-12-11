#!/usr/bin/env python3
"""Replay the fixed-degree variational exponent and strict recovery fixture."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import cos, exp, log, pi, sqrt
from pathlib import Path

PINS = {
    "radiation-areal-reciprocal-quantization": "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
    "radiation-one-pair-phase-volume": "a9db6e6b49a30ec262283a016161d09aa6c6b3c0bf9881095f2cde228c49c0a4",
}


def check_fixture():
    beta = F(3,10)
    q = lambda z: F(1,6) + z/2-z*z/3
    assert q(F(-1)) == F(-2,3)
    assert q(F(3,4)) == F(17,48)
    assert q(F(1)) == F(1,3)
    assert beta-q(F(-1)) < 1
    # 5(sqrt(3)-1)/12 > 3/10 iff sqrt(3) > 43/25.
    assert 3 > F(43,25)**2
    count = 0
    for i in range(-1000, 1001):
        z = F(i,1000)
        momentum = z+z*z-F(1,2)
        if momentum > 0:
            assert q(z) > beta
        assert F(-2,3) <= q(z) <= F(17,48)
        count += 1
    return count


def check_grid():
    count=0
    for m in range(1,33):
        for k in range(-m,m+1):
            assert (k%(m+1)==0)==(k==0)
            count+=1
        assert F(m,m+1) >= F(3,10)
    return count


def recovery():
    size=16384
    xs=[2*pi*i/size for i in range(size)]
    beta=0.29
    for scale in (6,12,24,48):
        q=[scale*(cos(x)/2-cos(2*x)/6) for x in xs]
        p=[exp(beta*scale)*(cos(x)+cos(2*x)/2) for x in xs]
        u=[p0*exp(-q0) for p0,q0 in zip(p,q)]
        f=[u0-2*q0/3 for u0,q0 in zip(u,q)]
        g=[u0-q0 for u0,q0 in zip(u,q)]
        qint=2*pi*sum(exp(v) for v in q)/size
        maximum=max(g)
        rest_log=maximum+log(2*pi*sum(exp(v-maximum) for v in g)/size)
        tv=sum(abs(f[i]-f[i-1]) for i in range(size))
        derivative_log=log(tv)
        print("log E =",scale,"exponents",
              *(f"{v/scale:.6f}" for v in (log(qint),rest_log,derivative_log)))
        if scale==48:
            assert log(qint)/scale<1
            assert rest_log/scale<1
            assert derivative_log/scale<1.1
    return 4


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    for slug,digest in PINS.items():
        assert sha256((args.source_directory/slug/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources:",len(PINS))
    print("Exact coefficient/sign checks:", check_fixture())
    print("Exact discrete grid checks:",check_grid())
    print("Recovery rows:",recovery())


if __name__=="__main__":
    main()
