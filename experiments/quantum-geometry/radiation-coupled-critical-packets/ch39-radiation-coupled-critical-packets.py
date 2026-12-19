"""Finite replay of the actual scaled effective escaping characteristics."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from math import comb, log
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

TWO_SHA = "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"
CHANNEL_SHA = "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"
MOVING_SHA = "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"


def add(*tables):
    result = defaultdict(mp.mpf)
    for table, factor in tables:
        for key, value in table.items():
            result[key] += factor * value
    return result


def laplacian(table):
    result = defaultdict(mp.mpf)
    for powers, coefficient in table.items():
        for j in range(4):
            if powers[j] >= 2:
                updated = list(powers)
                updated[j] -= 2
                result[tuple(updated)] += coefficient * powers[j] * (powers[j]-1)
    return result


def real(q):
    q = Q(q)
    return mp.mpf(q.numerator) / q.denominator


def actual_symbol(two):
    """Build the original canonical Weyl symbol as a Laurent polynomial in t."""
    with redirect_stdout(StringIO()):
        quartic = two["tables"]()
        cubic_values = [two["trace_coefficients"](Q(j))[0] for j in range(5)]
    cubic = {}
    for monomial in sorted(set().union(*(v.keys() for v in cubic_values))):
        row = two["interpolate"]([v.get(monomial, Q(0)) for v in cubic_values[:4]])
        assert sum(value * 4**j for j, value in enumerate(row)) == cubic_values[4].get(monomial, Q(0))
        for j, coefficient in enumerate(row):
            if coefficient:
                cubic[monomial + (j,)] = coefficient

    volume = (2 * mp.pi)**3
    cs = 1/mp.sqrt(3)
    alpha = mp.sqrt(2/volume)/(3*cs)
    zero = (0,0,0,0,0)
    rows = []
    for mode in (1,2):
        omega = mode * cs
        d = alpha * mp.sqrt(omega)
        for qc, pc in ((-2*d/omega,d), (3*d/omega,-3*d)):
            qkey, pkey = list(zero), list(zero)
            qkey[2*(mode-1)], qkey[4] = 1,-1
            pkey[2*(mode-1)+1] = 1
            rows.append({tuple(qkey):qc, tuple(pkey):pc})

    def convert(raw):
        result = defaultdict(mp.mpf)
        for powers, coefficient in raw.items():
            term = {(0,0,0,0,2*powers[4]):real(coefficient)*volume}
            for j in range(4):
                for _ in range(powers[j]):
                    multiplied = defaultdict(mp.mpf)
                    for left, a in term.items():
                        for right, b in rows[j].items():
                            multiplied[tuple(x+y for x,y in zip(left,right))] += a*b
                    term = multiplied
            for key, value in term.items():
                result[key] += value
        return result

    old4, old3 = convert(quartic), convert(cubic)
    low4, low3 = laplacian(old4), laplacian(old3)
    full = add((old4,1), (old3,1),
               (low4,-mp.mpf(1)/4), (low3,-mp.mpf(1)/4),
               (laplacian(low4),mp.mpf(1)/32))
    for mode in (1,2):
        for j in range(2):
            key = list(zero)
            key[2*(mode-1)+j] = 2
            full[tuple(key)] += mode*cs/2
    return full


def threshold_and_shear(symbol):
    pure = [(key[3], key[4], value) for key, value in symbol.items()
            if key[0]+key[1] == 0 and key[2]+key[3] == 4]

    def f(t,y):
        return sum(value*t**k*y**j for j,k,value in pure)

    def fy(t,y):
        return sum(j*value*t**k*y**(j-1) for j,k,value in pure if j)

    t, y = mp.findroot((f,fy), (mp.mpf("0.16569664"),mp.mpf("6.854")))
    kappa = mp.diff(lambda time: f(time,y), t)
    a = -mp.diff(lambda slope: f(t,slope), y, 2)/2
    assert abs(f(t,y))+abs(fy(t,y)) < mp.mpf("1e-60")
    assert kappa > 0 and a > 0
    result = defaultdict(mp.mpf)
    for key, coefficient in symbol.items():
        for j in range(key[3]+1):
            powers = (key[0],key[1],key[2]+key[3]-j,j,key[4])
            result[powers] += coefficient*comb(key[3],j)*y**(key[3]-j)
    return t, y, kappa, a, result


class EffectiveHamiltonian:
    """F(tau,Y,ell) from the precise pure quartic and transverse eigenvalue."""
    def __init__(self, symbol, tc, epsilon, n):
        self.tc = tc
        self.epsilon = mp.mpf(epsilon)
        self.n = n
        self.groups = defaultdict(list)
        for key, value in symbol.items():
            first_degree, longitudinal_degree = key[0]+key[1], key[2]+key[3]
            if (first_degree,longitudinal_degree) in ((0,4),(2,2),(2,1),(0,2),(0,1)):
                self.groups[first_degree,longitudinal_degree,key[0],key[3]].append((key[4],value))

    def coefficients(self,tau):
        eps, tc = self.epsilon, self.tc
        t = tc*(1+201*eps**2*mp.mpf(tau)/tc)**(mp.mpf(1)/201)
        discount = (t/tc)**(-200)
        coefficients = {}
        for key, entries in self.groups.items():
            coefficients[key] = discount*sum(value*t**k for k,value in entries)
        return coefficients

    def values(self,tau,Y,ell):
        eps = self.epsilon
        Y, ell = mp.mpf(Y), mp.mpf(ell)
        c = self.coefficients(tau)
        y = eps*Y

        def evaluate(first,degree,power):
            value, derivative = mp.mpf(0), mp.mpf(0)
            for j in range(degree+1):
                coefficient = c.get((first,degree,power,j),mp.mpf(0))
                value += coefficient*y**j
                if j:
                    derivative += eps*j*coefficient*y**(j-1)
            return value, derivative

        f, fY = evaluate(0,4,0)
        f, fY = f/eps**2, fY/eps**2

        root_l = mp.sqrt(ell)
        factor = eps**mp.mpf("1.5")*root_l
        def entry(first,power):
            quad, quad_y = evaluate(first,2,power)
            cubic, cubic_y = evaluate(first,1,power)
            return quad+factor*cubic, quad_y+factor*cubic_y, factor*cubic/2

        qa, qaY, qal = entry(2,2)
        qb, qbY, qbl = (v/2 for v in entry(2,1))
        qd, qdY, qdl = entry(2,0)
        scalar, scalarY, scalarl = entry(0,0)
        determinant = qa*qd-qb**2
        assert qa < 0 and determinant > 0
        freq = mp.sqrt(determinant)
        freqY = (qaY*qd+qa*qdY-2*qb*qbY)/(2*freq)
        freql = (qal*qd+qa*qdl-2*qb*qbl)/(2*freq)
        lam = scalar-(2*self.n+1)*freq
        lamY = scalarY-(2*self.n+1)*freqY
        laml = scalarl-(2*self.n+1)*freql
        # laml is ell * partial_ell lambda
        F = f+eps*ell*lam
        FY = fY+eps*ell*lamY
        numerator = 2*f+eps*ell*(lam-laml)
        return float(F), float(FY), float(numerator)

    def root(self,tau,guess):
        coefficients = self.coefficients(tau)
        eps = self.epsilon
        return float(mp.findroot(lambda Y: sum(coefficients[(0,4,0,j)]*(eps*Y)**j
                                              for j in range(5)), mp.mpf(guess)))


def integrate(values,label,u0,ell_final):
    ell0 = label**-2

    def equation(s,state):
        tau, Y = state
        ell = ell0*np.exp(-s)
        F,FY,numerator = values(tau,Y,ell)
        assert FY > 0
        return ell/(2*FY), -numerator/FY

    solution = solve_ivp(equation,(0,log(ell0/ell_final)),
                         (0,-4*u0*label**(-2/3)/3),
                         rtol=2e-10,atol=2e-12,dense_output=True)
    assert solution.success
    return solution


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument("--two",type=Path,default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--channels",type=Path,default=sibling/"radiation-two-standing-quantum-channels/ch39-radiation-two-standing-quantum-channels.py")
    parser.add_argument("--moving",type=Path,default=sibling/"radiation-two-standing-moving-loss/ch39-radiation-two-standing-moving-loss.py")
    args = parser.parse_args()
    assert sha256(args.two.read_bytes()).hexdigest() == TWO_SHA
    assert sha256(args.channels.read_bytes()).hexdigest() == CHANNEL_SHA
    assert sha256(args.moving.read_bytes()).hexdigest() == MOVING_SHA
    mp.mp.dps = 85
    two, channels = run_path(str(args.two)), run_path(str(args.channels))
    original = actual_symbol(two)

    # Compare all terms before the fixed shear against the independently
    # replayed Weyl producer at a positive rational background reading.
    reading = Q("0.02746")
    old_time = mp.sqrt(real(reading))
    physical = defaultdict(mp.mpf)
    for key,value in original.items():
        physical[key[:4]] += value*old_time**key[4]
    prior = run_path(str(args.moving))
    independent = prior["fixed_chart"](channels,two,reading)
    assert max(abs(physical[k]-independent.get(k,0)) for k in physical) < mp.mpf("1e-55")
    assert max(abs(independent[k]-physical.get(k,0)) for k in independent) < mp.mpf("1e-55")

    tc,yc,kappa,a,symbol = threshold_and_shear(original)
    print("critical conformal reading",mp.nstr(tc,18),"physical slope",mp.nstr(yc,15))
    print("critical kappa",mp.nstr(kappa,15),"a",mp.nstr(a,15))
    kappa_f,a_f = float(kappa),float(a)
    u0 = 1.0
    ell_final = 1e-6
    labels = np.array([0.75,1.0,1.5,2.0,2.25])
    radii = (0.1,0.01,0.001,ell_final)

    def comparison(tau,Y,ell):
        F=kappa_f*tau-a_f*Y**2
        return F,-2*a_f*Y,2*F

    reference = [integrate(comparison,A,u0,ell_final) for A in labels]
    trajectories = lambda solutions,ell: np.array(
        [solution.sol(log(A**-2/ell)) for A,solution in zip(labels,solutions)])
    ref_end = trajectories(reference,ell_final)
    assert np.all(np.diff(ref_end[:,0])<0)
    print("comparison escape-time samples",ref_end[:,0])

    for n in (0,1):
        previous_error = None
        for epsilon in ("0.00025","0.000125","0.0000625"):
            model = EffectiveHamiltonian(symbol,tc,epsilon,n)
            solutions = [integrate(model.values,A,u0,ell_final) for A in labels]
            end = trajectories(solutions,ell_final)
            error = float(max(abs(end[:,0]-ref_end[:,0])))
            assert error < 200*float(epsilon)
            assert previous_error is None or error < previous_error*0.8
            previous_error = error
            minimum_negative_slope = min(
                -min(0,np.max(np.diff(trajectories(solutions,ell)[:,0])/np.diff(labels)))
                for ell in radii)
            assert minimum_negative_slope > 0
            J = [(Y-model.root(tau,Y))/ell_final for tau,Y in end]
            assert max(abs(np.asarray(J))) < 1e5
            print("n",n,"epsilon",epsilon,"escape-time error",error,
                  "sample label-time derivative margin",minimum_negative_slope,
                  "max |Y-rho|/ell",max(abs(np.asarray(J))))
    print("Actual effective characteristic compactification checks passed.")


if __name__ == "__main__":
    main()
