"""Finite stable shift-equation and Poisson-average fixtures."""
import numpy as np
from scipy.integrate import quad


def shift_fixture():
    energies = np.array([-.7, -.03, 0., .02, .8])
    # Explicit solution of u'=-H u+f over a growing horizon, with
    # stable positive modes and bounded negative modes determined from the right.
    base = np.array([.2, .3, .4, .5, .6])
    for cutoff in (100, 1000, 10000):
        length = cutoff**.75
        lam = cutoff**.5
        a = (lam*length)**-.5
        forcing = (1+length)/cutoff**2
        integrated = forcing*length

        def state(t):
            result = base.copy()
            pos = energies>0
            neg = energies<0
            result[pos] = (base[pos]*np.exp(-energies[pos]*t)
                           +forcing*(-np.expm1(-energies[pos]*t))/energies[pos])
            result[neg] = (base[neg]*np.exp(energies[neg]*(length-t))
                           +forcing*(-np.expm1(energies[neg]*(length-t)))/energies[neg])
            result[energies==0] += forcing*t
            return result

        at_lam = state(lam)
        at_right = state(length)
        negative = energies < -a
        positive = energies > .01
        mid = ~(negative|positive)
        assert np.linalg.norm(at_lam[negative]) <= (
            np.exp(-a*(length-lam))*np.linalg.norm(at_right[negative])+integrated+1e-12)
        assert np.linalg.norm(at_lam[positive]) <= (
            np.exp(-.01*lam)*np.linalg.norm(state(0)[positive])+integrated+1e-12)
        assert np.linalg.norm(at_lam[mid]) <= (
            np.exp(a*lam)*(np.linalg.norm(state(0)[mid])+integrated)+1e-12)
        print("cutoff",cutoff,"horizon",length,"lambda",lam,
              "negative",np.linalg.norm(at_lam[negative]),
              "positive",np.linalg.norm(at_lam[positive]),
              "zero component",at_lam[2])


def poisson_fixture():
    # Bounded analytic complex exponentials on the lower half-plane.
    def squared(v,d):
        return abs(.4+.3*np.exp(-1j*(v-1j*d)))**2

    for d in (.1,.01,.001):
        v0 = .2
        def kernel(v):
            return d/(np.pi*((v-v0)**2+d*d))
        interior = quad(lambda v: squared(v,0)*kernel(v), -1,1,
                        epsabs=1e-10,points=[v0])[0]
        exterior = 1-quad(kernel,-1,1,epsabs=1e-10,points=[v0])[0]
        assert squared(v0,d)<=interior+2*.7**2*exterior+1e-10
        print("Poisson depth",d,"interior average",interior,
              "boundary excess",2*.7**2*exterior)


if __name__ == "__main__":
    shift_fixture()
    poisson_fixture()
