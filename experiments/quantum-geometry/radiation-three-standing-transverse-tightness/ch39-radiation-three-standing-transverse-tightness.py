"""Replay actual affine scattering action in the real moving three-mode chart."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

FLOW_SHA = "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"


def exact_cutoff_identities():
    for x, g, action, energy in product((Fraction(3, 2), Fraction(-7, 3)),
                                        (Fraction(4, 7), Fraction(9, 5)),
                                        (Fraction(0), Fraction(7, 4)),
                                        (Fraction(-1, 13), Fraction(1, 17))):
        dx = x**3 * g
        de = -4 * x**2 * g * energy
        d_local = -2 * action**2 * dx / x**3 + 2*x*dx*energy**2 + 2*x*x*energy*de
        d_cutoff = -2*(1+action)*dx/x**3 + 2*energy*de
        assert d_local == -2*g*action**2-6*g*x**4*energy**2 <= 0
        assert d_cutoff == -2*g*(1+action)-8*g*x*x*energy**2 < 0
    print("exact local action and patch cutoff derivatives passed")


def real_chart(flow, evidence, seed):
    Xc, fixed, a, cubic, quartic, rotated = flow["physical_chart"](evidence, seed)
    endpoint = evidence["endpoint"]
    J = flow["symplectic"](3)
    tstar = mp.sqrt(Xc)
    X = Xc + mp.mpf("1e-7")
    t = mp.sqrt(X)
    discount = (t/tstar)**(-200)

    def coordinates(parameter):
        p4 = rotated(quartic, parameter, fixed)
        poles, radius, _, _ = flow["pole_chart"](p4, J, a, parameter-Xc)
        chirp = mp.eye(6)
        chirp[1, 0] = -radius
        return fixed*poles*chirp

    chart = coordinates(X)
    step = mp.mpf("1e-28")
    chart_dot = 2*t*discount*(coordinates(X+step)-coordinates(X-step))/(2*step)
    # For M* Op(p) M = Op(p o S), the connection -i M*M' has
    # Hessian J S^-1 S'. Check the Hamilton relation and symmetry.
    generator = chart**-1*chart_dot
    connection = J*generator
    assert mp.norm(connection-connection.T)<mp.mpf("1e-34")
    assert mp.norm(-J*connection-generator)<mp.mpf("1e-75")

    # Reconstruct Weyl ordering in the original physical variables first.
    def accumulating(target, source, factor):
        for powers, coefficient in source.items():
            target[powers] = target.get(powers, mp.mpf(0))+factor*coefficient

    def laplacian(polynomial):
        out = {}
        for axis in range(6):
            accumulating(out, flow["derivative"](flow["derivative"](polynomial,axis),axis), 1)
        return out

    p4 = rotated(quartic, X, mp.eye(6))
    p3 = rotated(cubic, X, mp.eye(6))
    physical = dict(p4)
    accumulating(physical,p3,1)
    accumulating(physical,laplacian(p4),-mp.mpf(1)/4)
    accumulating(physical,laplacian(p3),-mp.mpf(1)/4)
    accumulating(physical,laplacian(laplacian(p4)),mp.mpf(1)/32)
    for i in range(6):
        powers = [0]*6
        powers[i] = 2
        physical[tuple(powers)] = (physical.get(tuple(powers),mp.mpf(0))
                                   +(1+i//2)/(2*mp.sqrt(3)))
    full = endpoint["substitute"](physical,chart.tolist())
    full = {powers:discount*coefficient for powers,coefficient in full.items()}
    for i in range(6):
        for j in range(i,6):
            powers = [0]*6
            powers[i] += 1
            powers[j] += 1
            full[tuple(powers)] = (full.get(tuple(powers),mp.mpf(0))
                                   +(connection[i,j]+connection[j,i])/(4 if i==j else 2))

    pure_ray = (4,0,0,0,0,0)
    # The analytic pole identities remove these exact zeros before the
    # floating ODE so that root-finding roundoff cannot cause a false source.
    exact_zeros = [pure_ray,(3,0,0,0,0,0)]
    for i in range(2,6):
        powers = [3,0,0,0,0,0]
        powers[i] = 1
        exact_zeros.append(tuple(powers))
    for powers in exact_zeros:
        assert abs(full.get(powers,0)) < mp.mpf("1e-57")
        full.pop(powers,None)

    d = float(full[(2,0,0,0,0,0)])
    g = float(full[(3,1,0,0,0,0)])
    B = np.zeros((4,4))
    L = np.zeros(4)
    for i in range(4):
        for j in range(4):
            powers = [2,0,0,0,0,0]
            powers[2+i] += 1
            powers[2+j] += 1
            B[i,j] = float(full.get(tuple(powers),0))/(1 if i==j else 2)
        powers = [2,0,0,0,0,0]
        powers[2+i] = 1
        L[i] = float(full.get(tuple(powers),0))
    assert g > 0 and np.max(np.linalg.eigvalsh(B)) < 0
    center = -np.linalg.solve(B,L)/2
    assert np.linalg.norm(center[2:]) > .1
    print("actual g",g,"connection x² coefficient",float(connection[0,0]/2),
          "full x² coefficient",d,"affine center",center)
    return full, g, B, L, center


def prepare_polynomial(full):
    # Normalized coordinates are (y,z_1,...,z_4,rho) after dividing by x^4.
    monomials = []
    coefficients = []
    for powers, coefficient in full.items():
        monomials.append(powers[1:]+(4-sum(powers),))
        coefficients.append(float(coefficient))
    monomials = np.array(monomials,dtype=int)
    coefficients = np.array(coefficients)
    differentiated = []
    for axis in range(5):
        mask = monomials[:,axis] > 0
        new = monomials[mask].copy()
        scaled = coefficients[mask]*new[:,axis]
        new[:,axis] -= 1
        differentiated.append((new,scaled))

    def evaluate(powers, coefs, point):
        return np.dot(coefs,np.prod(point**powers,axis=1))

    def normalized(y,z,rho):
        point = np.array([y,*z,rho])
        return evaluate(monomials,coefficients,point), np.array([
            evaluate(powers,coefs,point) for powers,coefs in differentiated
        ])

    return normalized


def scattering_replay(flow, full, g, B, L, center):
    normalized = prepare_polynomial(full)
    J = np.array(flow["symplectic"](2).tolist(),dtype=float)
    L0 = 2*J@B/g
    eigval, eigvec = np.linalg.eig(L0)
    eigvec_inv = np.linalg.inv(eigvec)
    assert np.max(np.abs(eigval.real)) < 1e-9

    def rot(time,v):
        return np.real(eigvec@(np.exp(1j*eigval.imag*time)*(eigvec_inv@v)))

    def scattering(x0,U0,E,start,finish):
        def rhs(s,b):
            x = x0*np.exp(s-start)
            rho = 1/x
            U = center + rot(s-start,b)
            z = U/x
            e = E/x**4
            y = e/g
            for _ in range(4):
                value,grad = normalized(y,z,rho)
                assert grad[0] > g/2
                y -= (value-e)/grad[0]
            assert abs(normalized(y,z,rho)[0]-e)<1e-22
            # Evaluate the exact equation, subtract its affine rotation
            # in the original four coordinates, then co-rotate the residual.
            exact = x*(J@grad[1:])/grad[0]
            residual = exact-L0@(U-center)
            return rot(start-s,residual)

        ivp = solve_ivp(rhs,(start,finish),U0-center,rtol=3e-10,atol=2e-11,
                        method="DOP853",dense_output=True,max_step=.03)
        assert ivp.success
        return ivp

    largest_restart = 0.
    largest_remaining = 0.
    for sign, energy in product((-1,1),(-1e22,1e22)):
        x0 = sign*1e12
        initial = np.array([2.,-1.,3.,1.])
        start, split, finish = 0., .4, 5.
        ivp = scattering(x0,initial,energy,start,finish)
        b_final = ivp.y[:,-1]
        action = float(-b_final@B@b_final)
        assert action > 0
        intermediate = center + rot(split,ivp.sol(split))
        restarted = scattering(x0*np.exp(split),intermediate,energy,split,finish)
        b_restarted = restarted.y[:,-1]
        comparison = float(-b_restarted@B@b_restarted)
        relative = abs(action-comparison)/action
        assert relative < 1e-7
        previous = ivp.sol(4.)
        remaining = np.linalg.norm(previous-b_final)
        assert remaining < 1e-4
        largest_restart = max(largest_restart,relative)
        largest_remaining = max(largest_remaining,remaining)
    print("four actual finite-energy scattering samples")
    print("max relative action restart error",largest_restart)
    print("max co-rotating displacement from s=4 to s=5",largest_remaining)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for argument, slug in (
        ("flow", "radiation-three-standing-projective-flow"),
        ("two", "radiation-two-standing-drift"),
        ("three", "radiation-three-standing-threshold-obstruction"),
        ("endpoint", "radiation-three-standing-incoming-endpoint"),
    ):
        parser.add_argument("--"+argument,type=Path,
                            default=sibling/slug/("ch39-"+slug+".py"))
    parser.add_argument("--critical-seeds",type=Path,
                        default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.flow.read_bytes()).hexdigest() == FLOW_SHA
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    seed = json.loads(args.critical_seeds.read_text())
    exact_cutoff_identities()
    mp.mp.dps = 85
    full, g, B, L, center = real_chart(flow,evidence,seed)
    scattering_replay(flow,full,g,B,L,center)


if __name__ == "__main__":
    main()
