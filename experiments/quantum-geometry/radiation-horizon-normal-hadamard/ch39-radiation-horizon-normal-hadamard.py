"""Finite-pair and annular diagnostics for the normal-state horizon obstruction."""

import argparse
import hashlib
import math
from pathlib import Path
import runpy

import numpy as np


def test_squeezed_projection():
    for b in (0.01, 0.25, 1., 4.):
        r = b/(1+b)
        # Truncate enough of the geometric expansion to resolve its tail.
        n = math.ceil(math.log(1e-14)/math.log(r))+1
        weights = (1-r)*r**np.arange(n)
        assert abs(np.sum(weights)-1) < 1e-13
        assert abs(weights[0]-1/(1+b)) < 1e-15
        assert abs(np.dot(2*np.arange(n),weights)-2*b) < 1e-10

    # Explicit two-mode trace-class approximation test in finite cutoff.
    b = 0.25
    r = b/(1+b)
    dim = 24
    squeezed = np.zeros((dim,dim))
    np.fill_diagonal(squeezed, np.sqrt(1-r)*r**(np.arange(dim)/2))
    vec = squeezed.flatten()
    vec /= np.linalg.norm(vec)
    vacuum = np.zeros((dim,dim))
    vacuum[0,0] = 1.
    vacuum = vacuum.flatten()
    excited = np.zeros((dim,dim))
    excited[1,1] = 1.
    excited = excited.flatten()
    for eps in (0.1,0.01,0.001):
        psi = np.sqrt(1-eps)*vacuum + np.sqrt(eps)*excited
        observed = abs(np.vdot(vec,psi))**2
        baseline = abs(np.vdot(vec,vacuum))**2
        # Trace norm of the difference of two pure density matrices.
        assert abs(observed-baseline) <= 2*np.sqrt(eps)


def verify_annular_readouts(solve_mode, coefficients):
    k = 0.25
    eta0 = -2.
    target = 1/np.expm1(2*np.pi*abs(k))
    expected_excited = target/(1+target)
    # One exact-mode solve is shared across labels with the same squared norm.
    # The transverse periods are chosen to give integral wave numbers.
    # Use three disjoint annuli with increasingly large lattice scales.
    for radius in (8,16,32):
        labels = np.arange(-2*radius,2*radius+1)
        rr = labels[:,None]**2+labels[None,:]**2
        mask = (rr>=radius**2)&(rr<=4*radius**2)
        unique,multiplicities = np.unique(rr[mask],return_counts=True)

        # The geometric asymptotic is diagnosed at large transverse scale.
        transverse = 16*np.sqrt(unique)
        occupation = np.array([solve_mode(float(K),k,eta0,2e-9) for K in transverse])
        prob = occupation/(1+occupation)
        total = int(np.sum(multiplicities))
        mean = np.dot(multiplicities,prob)/total
        variance = np.dot(multiplicities,prob*(1-prob))/total**2
        F,U = coefficients(eta0,1.,1.,1.,0.4)
        omega = np.sqrt(k*k+transverse**2*F*F+U)
        energy_lower = np.dot(multiplicities,omega*prob)
        print(f"radius={radius:2d}, pairs={total:5d}, "
              f"mean hit={mean:.6f}, variance of hit fraction={variance:.3e}, "
              f"energy/(16*radius^3)={energy_lower/(16*radius**3):.6f}")
        assert total>=radius**2
        assert variance<=1/(4*total)
        assert abs(mean-expected_excited)<0.03
        assert energy_lower>0.05*16*radius**3


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mixing",type=Path,
        default=Path(__file__).resolve().parent.parent/
            "radiation-null-horizon-transverse-mixing/ch39-radiation-null-horizon-transverse-mixing.py")
    args=parser.parse_args()
    assert hashlib.sha256(args.mixing.read_bytes()).hexdigest()==(
        "53328c3f1a21fab2d2ff097be9ee79ace0389dd24f51e1c2f2403a49ced0ef5a")
    source=runpy.run_path(str(args.mixing))
    source["bessel_check"]()
    test_squeezed_projection()
    verify_annular_readouts(source["solve_mode"],source["coefficients"])
    print("All pinned finite-pair and annular diagnostics passed.")


if __name__=="__main__":
    main()
