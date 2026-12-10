"""Check the cancellation in the manufactured lower-shift outgoing tail."""
from argparse import ArgumentParser
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from numpy.polynomial.polynomial import polyroots

DYNAMIC_SHA = "25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2"
C = 600
SCALAR = 10**7


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("dynamic", nargs="?", type=Path,
                        default=sibling/"radiation-dynamic-boundary-distribution"/"ch39-radiation-dynamic-boundary-distribution.py")
    args = parser.parse_args()
    assert sha256(args.dynamic.read_bytes()).hexdigest() == DYNAMIC_SHA
    original = run_path(str(args.dynamic))
    mp.mp.dps = 65
    omega = 1/mp.sqrt(3)
    tc = mp.sqrt(mp.mpf(".109821497"))
    eta = mp.mpf(".3317")
    t = mp.expm1(C*(eta-tc))/C

    def coefficients(z):
        original_time = tc+mp.log1p(C*z)/C
        b = 1/(omega*original_time)
        a = (-2*b-1j)/mp.sqrt(2)
        aa = (-2*b+1j)/mp.sqrt(2)
        w = 3*(b+1j)/mp.sqrt(2)
        ww = 3*(b-1j)/mp.sqrt(2)
        raw = [-sum(row[k]*original_time**(2*k) for k in range(4))/(16*93312)
               for row in original["ROWS"]]
        values = [mp.mpc(0) for _ in range(5)]
        for m, factor in enumerate(raw):
            for l in range(5-m):
                for j in range(m+1):
                    values[l+j] += (factor*comb(4-m,l)*comb(m,j)
                                    *a**(4-m-l)*aa**l*w**(m-j)*ww**j)
        return [v/(1+C*z) for v in values]

    def angular(z, theta):
        return sum(4*c*mp.exp(1j*(2-l)*theta)
                   for l,c in enumerate(coefficients(z)))

    angles = [mp.findroot(lambda th: mp.re(angular(t,th)), float(np.angle(r)))
              for r in polyroots(np.array([complex(c) for c in coefficients(t)])[::-1])
              if abs(abs(r)-1)<1e-7]
    assert len(angles)==2 and abs(angles[0]-angles[1])>mp.mpf("1e-6")

    def row(z, k, parity):
        n = 2*k+parity
        values = []
        for l,c in enumerate(coefficients(z)):
            shift = 2-l
            source = n+2*shift
            intermediate = source-4+l
            factors = [source-j for j in range(4-l)] + [intermediate+j for j in range(1,l+1)]
            values.append(c*mp.sqrt(mp.fprod(factors)))
        values[2] += omega*(n+mp.mpf(".5"))/(1+C*z)+SCALAR*z
        return values

    theta = next(th for th in angles if mp.re(mp.diff(lambda angle: angular(t,angle),th))>0)

    def damping(z, angle):
        return mp.re(mp.diff(lambda time: angular(time,angle),z)
                     /mp.diff(lambda a: angular(z,a),angle))

    vartheta = damping(t,theta)
    assert vartheta>0
    vartheta_dot = (mp.diff(lambda z: damping(z,theta),t)
                      -vartheta*mp.diff(lambda th: damping(t,th),theta))

    for parity in (0,1):
        nu = original["dynamic_exponent"](eta,theta,parity)
        for radial_phase in (mp.mpf(".5"),mp.mpf("1.5")):
            errors = []
            x = radial_phase/vartheta
            for delta in (mp.mpf("1e-9"),mp.mpf("1e-11"),mp.mpf("1e-13")):
                k = int(x/delta)
                unshifted = row(t,k,parity)
                shifted = row(t-1j*delta,k,parity)
                chi = mp.exp(-vartheta*delta*k)
                missing = mp.mpc(0)
                bare = mp.mpc(0)
                for l,(a0,a1) in enumerate(zip(unshifted,shifted)):
                    j = 2-l
                    phase_ratio = mp.exp(1j*j*theta)*(1+mp.mpf(j)/k)**(1j*nu)
                    tail_ratio = phase_ratio/(k+j)
                    missing += (a1*mp.exp(-vartheta*delta*(k+j))-a0*chi)*tail_ratio
                    bare += (a1-a0)*tail_ratio
                # The exact time derivative of the manufactured damping factor.
                missing += 1j*vartheta_dot*delta*chi
                # At this radial scale the bare lower-shift residual remains nonzero.
                assert abs(bare)>mp.mpf("1e-5")
                errors.append(abs(missing)/abs(bare))
            assert errors[-1]<errors[0]/100
            assert errors[-1]<mp.mpf("1e-5")
            print(f"parity={parity}, damping exponent={float(radial_phase):g}: "
                  f"relative residual={float(errors[0]):.4g} -> {float(errors[-1]):.4g}")
    print("manufactured outgoing tail cancellation checked")


if __name__=="__main__":
    main()
