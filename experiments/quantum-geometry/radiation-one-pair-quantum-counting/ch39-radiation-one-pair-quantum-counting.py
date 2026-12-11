"""Checks for the one-pair reciprocal quantum counting exponent."""

import argparse
import hashlib
import math
import runpy
from pathlib import Path

import numpy as np


def verify_source(source):
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "a9db6e6b49a30ec262283a016161d09aa6c6b3c0bf9881095f2cde228c49c0a4"
    )


def geometry(scale, angles):
    a0, a1 = 0.4, 0.6
    d0, d1 = 0.08, 0.10
    c = 0.01
    vertices = np.array([[a*scale, b*c] for a in (a0,a1) for b in (-1,1)])
    momenta = np.array([[d*scale**2, c*b*scale] for d in (d0,d1) for b in (-1,1)])
    bound = 0
    for q in vertices:
        for p in momenta:
            A = np.linalg.norm(q) / np.sqrt(np.pi)
            B = np.dot(p,q) / np.linalg.norm(q) / np.sqrt(np.pi)
            C = np.linalg.det(np.stack((q,p))) / np.linalg.norm(q) / np.sqrt(np.pi)
            t = B/(A*scale)
            exponent = max(A/scale, t*np.exp(abs(C/scale)/t-1))
            assert exponent < 0.4
            bound = max(bound,exponent)
    # Angular intervals lie in sectors about each selected direction.
    sector_half = np.arctan(c/(d0*scale))
    angular_gap = 2*np.pi/angles - 2*sector_half
    assert angular_gap > 0
    separation = 2*d0*scale**2*np.sin(angular_gap/2)
    assert separation >= 0.1*scale
    return bound, separation


def trace_ratio(position_width, momentum_width, hbar=1):
    # Exact one-dimensional interval formula after normalizing the difference:
    # Tr T² / Tr T = (2/pi) integral_0^B (1-y/B) sinc(y)^2 dy,
    # where B = width_x*width_p/(2*hbar).
    B = position_width*momentum_width/(2*hbar)
    # A rigorous lower certificate can use only y in [0,1/2].
    assert B > 1
    lower = (2/math.pi)*(1-0.5/B)*0.5*(1-0.5**2/6)**2
    # Diagnostic integrate a bounded range of the oscillatory kernel;
    # the omitted contribution is positive.
    end = min(B,100)
    grid = (np.arange(20000)+0.5)*end/20000
    numerical = 2/np.pi*np.mean((1-grid/B)*np.sinc(grid/np.pi)**2)*end
    assert numerical > lower
    return lower, numerical


def check_dimension_and_leakage():
    for scale in (512,1024,2048,4096):
        angles = scale//4
        exponent, separation = geometry(scale,angles)
        # Interior position interval and enlarged transverse width.
        position = np.array([0.1*scale,0.05*np.sqrt(scale)])
        momentum = np.array([0.01*scale**2,0.01*scale])
        traces = [trace_ratio(x,p) for x,p in zip(position,momentum)]
        lower_ratio = traces[0][0]*traces[1][0]
        diagnostic_ratio = traces[0][1]*traces[1][1]
        trace = np.prod(position)*np.prod(momentum)/(2*np.pi)**2
        lower_dim = angles * lower_ratio*trace/2
        # Compare exponential coherent position suppression with
        # Gaussian momentum leakage between angular boxes.
        position_log_lower = -(0.025*np.sqrt(scale)+1)**2
        cross_log_upper = np.log(angles)-0.25*separation**2
        assert cross_log_upper < position_log_lower
        print(
            f"L={scale:4d}: corner exponent={exponent:.6f}, "
            f"angular gap/L={separation/scale:.6f}, "
            f"trace ratio lower={lower_ratio:.6f}, "
            f"trace ratio diagnostic={diagnostic_ratio:.6f}, "
            f"dimension bound/L^5.5={lower_dim/scale**5.5:.8e}"
        )


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classical",type=Path,
        default=Path(__file__).resolve().parent.parent /
                "radiation-one-pair-phase-volume/README.md")
    args=parser.parse_args()
    verify_source(args.classical)
    baseline_script=args.classical.parent/"ch39-radiation-one-pair-phase-volume.py"
    assert hashlib.sha256(baseline_script.read_bytes()).hexdigest()==(
        "411786792d5a2f7f9185d46da488ffd7aac2c9e49c64bd1b4b79ce5cc8c87166"
    )
    source=runpy.run_path(str(baseline_script))
    print(f"Pinned classical cross-section checks: {source['check_crossings']()}")
    check_dimension_and_leakage()
    print("All angular separation and time-band trace diagnostics passed.")


if __name__=="__main__":
    main()
