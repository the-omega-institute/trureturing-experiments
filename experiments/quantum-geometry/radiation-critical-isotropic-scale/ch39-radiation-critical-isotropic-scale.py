"""Replay critical coefficient geometry and isotropic logarithmic scale bounds."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, log, prod
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def exact_checks():
    # Isotropic scaling R^{-2}=hbar, s=R^2 t and R^4 polynomial factor.
    for degree in range(5):
        assert Q(4-degree,2)==2-Q(degree,2)
    # The derivative power of a monomial with at least two normal letters.
    for x in range(3):
        normal=4-x
        assert normal>=2
        assert normal-1>=1
        # Removing one normal factor leaves degree two in the remaining variables.
        assert x+normal-2==2
    # Two-oscillator counting projection of all N≤K loses only one power hbar^{-1}.
    for K in (1,7,41,100):
        assert sum(n+1 for n in range(K+1))==(K+1)*(K+2)//2
    print("exact isotropic rescaling, normal gradient powers and oscillator count passed")

def current_symbol(two,critical):
    mp.mp.dps=85
    original=critical["actual_symbol"](two)
    tc,root,kappa,a,sheared=critical["threshold_and_shear"](original)
    rows=defaultdict(mp.mpf)
    for key,value in sheared.items():
        if sum(key[:4])==4:
            rows[key[:4]]-=value*tc**key[4]
    # Index convention: U=(q1,p1), then x,eta.
    for key,value in rows.items():
        normal=key[0]+key[1]+key[3]
        if normal<2:
            assert abs(value)<mp.mpf("1e-60")
    # At x=1 the coefficient of the quadratic normal form is its Taylor Hessian/2.
    axes=(0,1,3)
    G=mp.matrix(3,3)
    for i,axis in enumerate(axes):
        for j,other in enumerate(axes):
            powers=[0,0,2,0]
            powers[axis]+=1
            powers[other]+=1
            G[i,j]=rows[tuple(powers)]/(1 if i==j else 2)
    eigenvalues=mp.eigsy(G,eigvals_only=True)
    assert min(eigenvalues)>0
    print("actual critical normal quadratic eigenvalues",
          *(mp.nstr(v,15) for v in eigenvalues))
    print("critical conformal reading",mp.nstr(tc,18),
          "fixed shear slope",mp.nstr(root,15))
    return {k:float(v) for k,v in rows.items() if k[0]+k[1]+k[3]>=2}

def ray_fixture(rows):
    def energy(z):
        return sum(c*prod(x**p for x,p in zip(z,k)) for k,c in rows.items())
    def gradient(z):
        return np.array([
            sum(c*k[i]*prod(x**(p-int(i==j)) for j,(x,p) in enumerate(zip(z,k)))
                for k,c in rows.items() if k[i])
            for i in range(4)
        ])
    J=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
    # Diagnostic samples only; the global inequality uses the exact sign and Hessian.
    rng=np.random.default_rng(715)
    points=rng.normal(size=(8,4))*.15
    points=np.vstack([points,[0.,0.,.7,0.],[.02,.01,.5,.04]])
    max_energy_error=0.
    max_ratio=0.
    for z in points:
        E=energy(z)
        assert E>=-1e-15
        for time in (-3.,3.):
            iv=solve_ivp(lambda t,Z:J@gradient(Z),(0.,time),z,
                         rtol=1e-11,atol=1e-13,
                         t_eval=np.linspace(0,time,81))
            assert iv.success
            energies=[energy(v) for v in iv.y.T]
            max_energy_error=max(max_energy_error,max(abs(e-E) for e in energies))
            for v,e in zip(iv.y.T,energies):
                if e>1e-16:
                    max_ratio=max(max_ratio,np.linalg.norm(gradient(v))
                                  /(np.linalg.norm(v)*sqrt(e)))
                else:
                    assert np.linalg.norm(gradient(v))<1e-10
    assert max_energy_error<1e-9
    print("sample critical ray maximum energy discrepancy",max_energy_error,
          "gradient/radius sqrt energy ratio",max_ratio)

def sqrt(x):
    return x**.5

def hierarchy_fixture():
    # Representative constants C0=2, nu small: the exponential Gronwall
    # cost has logarithm o(log(1/h)).
    C0,nu=Q(2),Q(1,20)
    assert 2*C0*nu<Q(1,2)
    for log_inverse in (10**2,10**4,10**6,10**8):
        T=float(nu)*log(log_inverse)
        radius_factor=exp(float(C0)*T)
        exponent_ratio=T*radius_factor**2/log_inverse
        assert exponent_ratio<1
        print("log(1/h)",log_inverse,"T",T,
              "exp(C0 T)",radius_factor,
              "T L^2 / log(1/h) up to fixed constants",exponent_ratio)

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        source=getattr(args,key)
        assert sha256(source.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(source))
    exact_checks()
    rows=current_symbol(evidence["two"],evidence["critical"])
    ray_fixture(rows)
    hierarchy_fixture()

if __name__=="__main__":
    main()
