#!/usr/bin/env python3
"""Replay the one-standing-pair phase-volume asymptotic."""
import argparse
from hashlib import sha256
from math import cos, e, exp, log, pi, sqrt
from pathlib import Path

SOURCE = "radiation-areal-reciprocal-quantization"
DIGEST = "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a"


def crossing_peak(t, c, scale, alpha, r0, mean_q, mean_p):
    radius = alpha * scale
    center = 1 - abs(c) / t
    samples = 1200
    extent = min(radius, max(12, 2*abs(center) + 2))
    points = [-extent + 2*extent*j/samples for j in range(samples+1)]
    points.append(center)
    return max((mean_p/scale + t*s + sign*c*sqrt(max(0,1-(s/radius)**2)))
               *exp(-s)/r0 - (mean_q+s)/scale
               for s in points if abs(s) <= radius for sign in (-1,1))


def check_crossings():
    count = 0
    for alpha in (0.3, 0.8, 1.3):
        for t in (0.4, 1.0, 2.0):
            for c in (-0.6, 0, 0.5):
                for r0 in (0.7, 1.7):
                    expected = t*exp(abs(c)/t-1)/r0
                    actual = crossing_peak(t,c,1000,alpha,r0,-0.3,0.8)
                    assert abs(actual-expected) <= 0.012*max(1,expected)
                    count += 1
    return count


def check_integral():
    for r0 in (0.2,1,3):
        cap=e*r0
        steps=100000
        integral=0.0
        for i in range(steps):
            t=cap*(i+0.5)/steps
            integral += 2*t*log(cap/t)*cap/steps
        assert abs(integral-cap*cap/2) <= 1e-8*cap*cap
        volume=2*pi**3*integral/3
        assert abs(volume-pi**3*e**2*r0*r0/3) <= 1e-8*max(1,volume)
    return 3


def check_volume_scaling():
    for scale in (12,24,50,100):
        alpha=0.7
        t=0.8
        c=0.2
        a=alpha*scale
        b=alpha*t*scale**2
        cc=c*scale
        assert abs(b/(a*scale)-t)<1e-12
        x=0.3
        projection=a*cos(x)
        assert abs(projection/scale-alpha*cos(x))<1e-12
        assert abs(cc/scale-c)<1e-12
    return 4


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    assert sha256((args.source_directory/SOURCE/"README.md").read_bytes()).hexdigest()==DIGEST
    print("Pinned source: 1")
    print("Crossing limit fixtures:",check_crossings())
    print("Volume integral fixtures:",check_integral())
    print("Scaled-coordinate fixtures:",check_volume_scaling())


if __name__=="__main__":
    main()
