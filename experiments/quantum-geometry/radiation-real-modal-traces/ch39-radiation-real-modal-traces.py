"""Check the local modal reconstruction and sharp Green pairing of the radiation recurrence."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from numpy.polynomial.polynomial import polyroots

DYNAMIC_SHA = "25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2"


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("dynamic", nargs="?", type=Path,
                        default=sibling/"radiation-dynamic-boundary-distribution"/"ch39-radiation-dynamic-boundary-distribution.py")
    args = parser.parse_args()
    assert sha256(args.dynamic.read_bytes()).hexdigest() == DYNAMIC_SHA
    core = run_path(str(args.dynamic))
    mp.mp.dps = 65
    time = mp.mpf(".3335")
    coefficients = core["wick_coefficients"](time)
    alpha = {2-l:4*c for l,c in enumerate(coefficients)}
    m = 2

    def principal(rho):
        return sum(a*rho**l for l,a in alpha.items())

    approximate = polyroots(np.array([complex(c) for c in coefficients])[::-1])
    roots = [mp.findroot(principal, mp.mpc(complex(r))) for r in approximate]
    for root in roots:
        assert abs(principal(root))<mp.mpf("1e-50")
    unit = [r for r in roots if abs(abs(r)-1)<mp.mpf("1e-40")]
    assert len(unit)==2
    assert len([r for r in roots if abs(r)>1+mp.mpf(".00001")])==1
    assert len([r for r in roots if abs(r)<1-mp.mpf(".00001")])==1
    block = mp.matrix([[root**r for root in roots] for r in range(1-m,m+1)])
    shifted_block = mp.matrix([[root**r for root in roots] for r in range(2-m,m+2)])
    companion = mp.zeros(2*m)
    for j in range(2*m-1):
        companion[j,j+1]=1
    for j,l in enumerate(range(-m,m)):
        companion[2*m-1,j]=-alpha[l]/alpha[m]
    assert mp.norm(companion*block-shifted_block)<mp.mpf("1e-50")

    def green(rho,lam):
        return sum((lam/rho)**r*(alpha[l]*lam**l-mp.conj(alpha[l])*rho**(-l))
                   for l in range(1,m+1) for r in range(1-l,1))

    for rho in unit:
        theta = mp.arg(rho)
        velocity = core["angular_derivative"](time,theta)
        for lam in roots:
            expected = -1j*velocity if lam==rho else 0
            assert abs(green(rho,lam)-expected)<mp.mpf("1e-45")

    amplitudes = mp.matrix([mp.mpc(".9",".1"),mp.mpc(".3","-.2"),mp.mpc("-.2",".4"),mp.mpc(".1",".2")])
    z = {r:sum(amplitudes[j]*roots[j]**r for j in range(2*m))
         for r in range(1-m,m+2)}
    recovered = mp.lu_solve(block, mp.matrix([z[r] for r in range(1-m,m+1)]))
    assert mp.norm(recovered-amplitudes)<mp.mpf("1e-50")

    def entry(k,l,parity):
        creators=2-l
        n=2*k+parity
        source=n+2*l
        intermediate=source-4+creators
        factors=[source-j for j in range(4-creators)]+[intermediate+j for j in range(1,creators+1)]
        return coefficients[creators]*mp.sqrt(mp.fprod(factors))

    for parity in (0,1):
        for rho in unit:
            theta=mp.arg(rho)
            nu=core["dynamic_exponent"](time,theta,parity)
            expected=green(rho,rho)*amplitudes[roots.index(rho)]
            errors=[]
            for K in (10**5,10**7,10**9):
                exact=mp.mpc(0)
                for l in range(1,m+1):
                    for r in range(1-l,1):
                        k=K+r
                        a=entry(k,l,parity)
                        tail0=rho**r*(mp.mpf(k)/K)**(1j*nu)/k
                        tail1=rho**(r+l)*(mp.mpf(k+l)/K)**(1j*nu)/(k+l)
                        exact += (-mp.conj(a*tail1)*z[r]/k
                                  +a*mp.conj(tail0)*z[r+l]/(k+l))
                errors.append(abs(exact-expected))
            assert errors[-1]<errors[0]/100
            assert errors[-1]<mp.mpf("1e-3")
            print(f"parity={parity}, angle={float(theta):.9f}: local pairing error "
                  f"{float(errors[0]):.4g} -> {float(errors[-1]):.4g}")
    print("all four transfer modes and exact sharp Green pairing checks passed")


if __name__=="__main__":
    main()
