"""Replay the high-transverse mixing on the exact positive-area radiation metric."""
import argparse
import hashlib
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw


def occupation(q, p, omega):
    return (abs(p)**2 + omega**2*abs(q)**2)/(2*omega)-0.5


def coefficients(eta, a_c, nu, D, mass):
    # s exp(s/a_c)=exp(2 nu eta/3).
    s = a_c*lambertw(np.exp(2*nu*eta/3)/a_c).real
    a = a_c+s
    ds = 2*nu*a_c*s/(3*a)
    dds = 2*nu*a_c*a_c*ds/(3*a*a)
    bx = D*s**1.5/a**0.5
    return bx/a, mass*mass*bx*bx-dds/a


def bessel_check():
    mp.mp.dps = 50
    for k in (0.25, 0.5, 1.):
        nu = 1
        kappa = mp.mpf(k)/nu
        scale = mp.power(2,-1j*kappa)*mp.gamma(1-1j*kappa)/mp.sqrt(2*k)
        x = mp.mpf(2000000)
        q = scale*mp.besselj(-1j*kappa,x)
        p = scale*nu*x*(mp.besselj(-1j*kappa-1,x)-mp.besselj(-1j*kappa+1,x))/2
        omega = mp.sqrt(k*k+nu*nu*x*x)
        expected = 1/mp.expm1(2*mp.pi*kappa)
        actual = occupation(q,p,omega)
        assert abs(actual-expected)<mp.mpf('1e-6')
        assert abs(q*mp.conj(p)-p*mp.conj(q)-1j)<mp.mpf('1e-45')
        print(f"Bessel k={k:.2f}: occupation={float(actual):.8f}, limit={float(expected):.8f}")


def solve_mode(K, k, eta0, tolerance):
    a_c,nu,D,mass=1.,1.,1.,0.4
    shift = np.log(nu/(K*D*a_c**-1.5))/nu
    start = -24.
    end = eta0-shift
    assert end > start
    def rhs(t,state):
        F,U=coefficients(t+shift,a_c,nu,D,mass)
        omega2=k*k+(K*F)**2+U
        q,p=state
        return [p,-omega2*q]
    initial=np.exp(-1j*abs(k)*start)/np.sqrt(2*abs(k))
    result=solve_ivp(rhs,(start,end),[initial,-1j*abs(k)*initial],
                     method='DOP853',rtol=tolerance,atol=tolerance/100)
    assert result.success,result.message
    q,p=result.y[:,-1]
    F,U=coefficients(eta0,a_c,nu,D,mass)
    omega=np.sqrt(k*k+(K*F)**2+U)
    assert abs(q*p.conjugate()-p*q.conjugate()-1j)<3e-5
    return occupation(q,p,omega)


def verify_exact_modes():
    eta0=-2.
    for k in (0.25,0.5):
        expected=1/np.expm1(2*np.pi*abs(k))
        for K in (32,128,512,2048):
            actual=solve_mode(K,k,eta0,2e-10)
            print(f"k={k:.2f}, K={K:4d}, occupation={actual:.8f}, "
                  f"limit={expected:.8f}, error={abs(actual-expected):.5e}")
            if K==2048:
                refined=solve_mode(K,k,eta0,2e-12)
                assert abs(refined-actual)<2e-6
                assert abs(refined-expected)<0.05*expected


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,
        default=Path(__file__).resolve().parent.parent/
            "radiation-positive-area-null-extension/README.md")
    args=parser.parse_args()
    assert hashlib.sha256(args.source.read_bytes()).hexdigest()==(
        "a64e5efef961f80eac3d6a97e393045985652d279e78af84d15252c0e979ecdd")
    print("Pinned exact null geometry verified.")
    bessel_check()
    verify_exact_modes()
    print("All Bessel and exact-mode numerical diagnostics passed.")


if __name__=="__main__":
    main()
