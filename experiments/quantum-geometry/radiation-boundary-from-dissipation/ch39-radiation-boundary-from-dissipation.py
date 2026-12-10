"""Check the complex-scale normalized residual on the actual moving radiation tails."""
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

    # Smooth compact radial taper, evaluated away from its join points.
    def cutoff(x):
        if x<=1:
            return mp.mpf(1)
        if x>=2:
            return mp.mpf(0)
        y=x-1
        return 1-10*y**3+15*y**4-6*y**5

    for theta in angles:
        p_theta = mp.re(mp.diff(lambda th: angular(t,th),theta))
        p_time = mp.re(mp.diff(lambda z: angular(z,theta),t))
        velocity = -p_time/p_theta
        assert p_time>0
        for parity in (0,1):
            beta = []
            for l,c in enumerate(coefficients(t)):
                offsets = [4-2*l-j for j in range(4-l)] + [-l+j for j in range(1,l+1)]
                beta.append(c*(sum(offsets)+4*parity))
            beta[2] += 2*omega/(1+C*t)
            Q = sum(c*mp.exp(1j*(2-l)*theta) for l,c in enumerate(beta))
            nu = -(mp.re(Q)+velocity)/p_theta
            original_nu = original["dynamic_exponent"](eta,theta,parity)
            assert abs(nu-original_nu)<mp.mpf("1e-45")
            for x in (mp.mpf(".5"),mp.mpf("1.5")):
                errors = []
                expected = 1j*(p_time*cutoff(x)-p_theta*mp.diff(cutoff,x))/2
                for delta in (mp.mpf("1e-7"),mp.mpf("1e-9"),mp.mpf("1e-11")):
                    k = int(x/delta)
                    # Divide the exact missing action by sqrt(delta)W and
                    # then by the leading sqrt(delta)e_k phase factor.
                    unshifted = row(t,k,parity)
                    shifted = row(t+1j*delta,k,parity)
                    missing = mp.mpc(0)
                    for l, (a0,a1) in enumerate(zip(unshifted,shifted)):
                        j = 2-l
                        phase_ratio = mp.exp(1j*j*theta)*(1+mp.mpf(j)/k)**(1j*nu)
                        missing += (a1*cutoff(delta*(k+j))-a0*cutoff(delta*k))*phase_ratio/(k+j)
                    normalized = missing/(delta*(1+2*k+parity))
                    errors.append(abs(normalized-expected)/max(1,abs(expected)))
                assert errors[-1]<errors[0]/100
                assert errors[-1]<mp.mpf("1e-5")
                print(f"angle={float(theta):.9f}, parity={parity}, x={float(x):g}: "
                      f"normalized error={float(errors[0]):.4g} -> {float(errors[-1]):.4g}")
    print("reparameterized log phase and complex-scale residual checks passed")


if __name__=="__main__":
    main()
