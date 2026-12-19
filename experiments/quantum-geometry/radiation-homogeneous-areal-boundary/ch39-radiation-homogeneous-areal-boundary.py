#!/usr/bin/env python3
"""Replay the homogeneous positive-trace flow and its singular limits."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path


PINS = {
    "radiation-areal-reciprocal-quantization": "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
    "radiation-material-areal-gauge": "638e560f4e3a5b277b7d948f143219550ec039e4392d9a697f05e0bfe954f8d7",
    "radiation-areal-semiclassical-propagation": "3a7e8f32181f295b2d2d5460a6f70478c1b4c3ed0730bfe2c92df3ec94d2f782",
}


def check_flow():
    count = 0
    for coefficient in (F(1, 3), F(2), F(5, 2)):
        for conserved in (F(1, 5), F(1), F(3, 2)):
            for offset in (F(-1), F(0), F(2)):
                for a in (F(1, 4), F(2), F(12)):
                    r = offset + coefficient * conserved * a
                    if r <= 0:
                        continue
                    a, r, c, lam = map(float, (a, r, coefficient, conserved))
                    u = log(lam * r / a)
                    rprime = c * a * exp(u) / r
                    uprime = -1/a + rprime/r
                    assert abs(rprime-c*lam) < 1e-12
                    assert abs(uprime-rprime/r+1/a) < 1e-12
                    assert abs(exp(u-log(r)+log(a))-lam) < 1e-12
                    # H/a' after subtracting the time-dependent one-form term.
                    assert abs((r+c*a*a*exp(u)/r)/a-r/a-c*lam) < 1e-12
                    count += 1
    return count


def geometry(a, offset):
    # M^2 = lambda = C = 1 in these scale checks.
    r = offset+a
    lapse_per_area = 3*sqrt(a*r)
    b = r**1.5/sqrt(a)
    rho = 1/(3*a*a*r*r)
    return lapse_per_area, b, a, rho


def elapsed(offset, epsilon):
    endpoint = max(0, -offset)
    # Integrate using a quadratic substitution to regularize the square root.
    n = 4096
    volume = 0.0
    for j in range(n):
        x = (j+0.5)/n
        a = endpoint+epsilon*x*x
        volume += 3*sqrt(a*(a+offset))*2*epsilon*x/n
    return volume


def check_boundaries():
    # Proper-time power laws for longitudinal, transverse (or its deviation),
    # and radiation density. Ratios from two successive small area offsets.
    for offset, expected in ((-1,(1,2/3,-4/3)),(0,(1/2,1/2,-2)),
                             (1,(-1/3,2/3,-4/3))):
        endpoint = max(0,-offset)
        e1,e2 = 1e-5, 1e-6
        tau1,tau2 = elapsed(offset,e1),elapsed(offset,e2)
        _, b1, a1, rho1 = geometry(endpoint+e1,offset)
        _, b2, a2, rho2 = geometry(endpoint+e2,offset)
        measured = [log(ratio)/log(tau2/tau1)
                    for ratio in (b2/b1,(a2-endpoint)/(a1-endpoint),rho2/rho1)]
        assert max(abs(x-y) for x,y in zip(measured,expected)) < 1e-4
        print("D =",offset,"proper-time exponents",*(f"{v:.7f}" for v in measured))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    for slug,digest in PINS.items():
        assert sha256((root/slug/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources:",len(PINS))
    print("Canonical flow fixtures:",check_flow())
    check_boundaries()


if __name__=="__main__":
    main()
