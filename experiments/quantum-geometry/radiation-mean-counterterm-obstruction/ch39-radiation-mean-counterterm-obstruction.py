#!/usr/bin/env python3
"""Replay quantitative estimates on finite Fourier examples."""
import argparse
from hashlib import sha256
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path

PINS = {
    "radiation-areal-reciprocal-quantization": "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
    "radiation-reciprocal-continuum-obstruction": "8b52c41252744add2437ecda787be795d030718a637c2b847b719d3428343ffb",
}


def check_sources(root):
    for stem, digest in PINS.items():
        assert sha256((root / stem / "README.md").read_bytes()).hexdigest() == digest


def check_profiles():
    count = 0
    samples = 8192
    grid = [2*pi*i/samples for i in range(samples)]
    for n in (1, 3, 6):
        for mean in (-10, -2, 0, 3, 10):
            for a in (-2, 0.2, 1.5):
                q = [mean+a*cos(n*x)+0.2*sin(x) for x in grid]
                p = [0.4*cos(n*x)-0.1*sin(x) for x in grid]
                u = [v*exp(-w) for v, w in zip(p, q)]
                d = max(q)-min(q)
                derivative = max(abs(-n*a*sin(n*x)+0.2*cos(x)) for x in grid)
                assert derivative <= n*(n+1)*d + 1e-10
                f = [v-2*w/3 for v,w in zip(u,q)]
                variation = sum(abs(f[i]-f[i-1]) for i in range(samples))
                energy = 2*pi*sum(exp(w) for w in q)/samples
                # Use log of the second integral to avoid overflow for negative mean.
                g = [v-w for v,w in zip(u,q)]
                largest = max(g)
                log_rest = largest+log(2*pi*sum(exp(w-largest) for w in g)/samples)
                log_h = max(log(energy), log_rest, log(max(variation, 1e-300)))
                if log_h < 40:
                    h = exp(log_h)
                    bound = 4*log(10*(1+h)*n*n*(1+d))+3*h
                    assert d <= bound + 1e-8
                assert all(v-w >= -w/3-2*max(q)/3-variation-1e-8
                           for v,w in zip(u[::256],q[::256]))
                count += 1
    return count


def check_negative_p():
    checks = 0
    samples = 4096
    grid = [2*pi*i/samples for i in range(samples)]
    for mean in (-0.1, -2, -10):
        for n in (1, 7, 9):
            for amplitude in (0.1, 0.9):
                p = [mean*(1+amplitude*cos(n*x)) for x in grid]
                assert max(p) < 0
                for k in range(1,n+1):
                    value = 2*pi/samples*sum(v*cos(k*x)/sqrt(pi) for v,x in zip(p,grid))
                    assert abs(value) <= 2*sqrt(pi)*abs(mean)+1e-12
                    checks += 1
    return checks


def check_covariances():
    checks=0
    for h,w,hbar in ((1,-3,1),(0.5,-2,0.2),(2,-0.3,3)):
        scale=-w
        c2=-h*w
        def variances(k):
            x=k*k/(6*h*h)
            a=-h*(1+x)/w
            frozen=h*sqrt(1+5*x)
            omega=k/sqrt(3)
            return hbar*scale*scale*(omega+4*h*h/omega)/(2*c2), hbar*scale*scale*a/frozen
        for j in range(2):
            low=variances(10**6)[j]
            high=variances(2*10**6)[j]
            assert low>0 and abs(high/low-2)<1e-7
            checks+=1
    return checks


def check_block():
    for n in (32,128,512,2048):
        m=n//2+1
        # Illustrative constants after reducing the high-frequency cutoff energy.
        epsilon=0.01
        q_radius=epsilon*n
        q_prob=(2*q_radius/n)**m
        p_radius=sqrt(m)
        p_prob=min(1, (2*p_radius/n)**m)
        bound=min(1, q_prob+p_prob+1/(1+epsilon*n))
        assert q_prob <= 2**(-m)
        print("N =", n, "bound =", f"{bound:.7g}")


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    check_sources(args.source_directory)
    print("Pinned sources:",len(PINS))
    print("Oscillation fixtures:",check_profiles())
    print("Negative momentum checks:",check_negative_p())
    print("Momentum variance growth checks:",check_covariances())
    check_block()


if __name__=="__main__":
    main()
