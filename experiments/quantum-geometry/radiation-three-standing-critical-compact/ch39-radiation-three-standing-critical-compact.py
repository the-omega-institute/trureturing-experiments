"""Replay the actual three-mode critical angular transport and fast-bracket cancellation."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

FLOW_SHA = "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"


def scaled_polynomial(flow, evidence, seed):
    """Return the actual reverse Weyl polynomial in a fixed critical frame."""
    Xc, fixed, a, cubic, quartic, rotate = flow["physical_chart"](evidence, seed)
    derivative = flow["derivative"]
    value = flow["value"]
    origin = [1, 0, 0, 0, 0, 0]
    p4c = rotate(quartic, Xc, fixed)
    p3c = rotate(cubic, Xc, fixed)
    normal = range(2, 6)
    B = -mp.matrix([[value(derivative(derivative(p4c, i), j), origin) / 2
                    for j in normal] for i in normal])
    linear = -mp.matrix([value(derivative(p3c, i), origin) for i in normal])
    shift = -mp.lu_solve(B, linear) / 2

    def translate(polynomial):
        powers_with_shift = defaultdict(mp.mpf)
        for powers, coefficient in polynomial.items():
            block = {powers: coefficient}
            for index, delta in zip(normal, shift):
                next_block = defaultdict(mp.mpf)
                for source_powers, weight in block.items():
                    degree = source_powers[index]
                    for keep in range(degree + 1):
                        target = list(source_powers)
                        target[index] = keep
                        next_block[tuple(target)] += weight * mp.binomial(degree, keep) * delta**(degree-keep)
                block = next_block
            for key, value_ in block.items():
                powers_with_shift[key] += value_
        return powers_with_shift

    def laplacian(poly, inverse_metric):
        terms = defaultdict(mp.mpf)
        for i in range(6):
            for j in range(6):
                for key, weight in derivative(derivative(poly, i), j).items():
                    terms[key] += inverse_metric[i, j] * weight
        return terms

    inverse_metric = (fixed.T * fixed)**-1
    sound = 1 / mp.sqrt(3)
    free = {}
    for i in range(6):
        powers = [0] * 6
        powers[i] = 2
        free[tuple(powers)] = (i // 2 + 1) * sound / 2
    free = evidence["endpoint"]["substitute"](free, fixed.tolist())
    physical_tc = mp.sqrt(Xc)

    def exact(clock_offset):
        # d clock/dt = (t/tc)^200, with clock offset zero at the critical time.
        t = physical_tc * (1 + 201 * clock_offset / physical_tc)**(mp.mpf(1)/201)
        p3 = rotate(cubic, t*t, fixed)
        p4 = rotate(quartic, t*t, fixed)
        L4 = laplacian(p4, inverse_metric)
        rows = (p3, p4, free, laplacian(p3, inverse_metric), L4, laplacian(L4, inverse_metric))
        combined = defaultdict(mp.mpf)
        for row, factor in zip(rows, (-1, -1, -1, mp.mpf(1)/4, mp.mpf(1)/4, -mp.mpf(1)/32)):
            for powers, weight in row.items():
                combined[powers] += factor * weight * (physical_tc/t)**200
        return translate(combined)

    kappa = -mp.diff(lambda h: exact(h)[(4, 0, 0, 0, 0, 0)], 0)
    assert a > 0 and kappa > 0
    assert max(abs(v) for v in exact(0).values()) > 0
    assert abs(exact(0)[(3, 0, 0, 0, 0, 0)]) < mp.mpf("1e-55")
    assert max(abs(v) for m, v in exact(0).items() if m[0] == 2 and sum(m) == 3) < mp.mpf("1e-55")
    return exact, a, B, kappa


def angular_samples(flow, exact, a, B, kappa):
    value = flow["value"]
    derivative = flow["derivative"]
    J = flow["symplectic"](2)
    c0 = mp.sqrt(a*kappa)
    rho = mp.sqrt(kappa/a)
    directions = [mp.matrix([1, 1, -1, 2]), mp.matrix([-1, 2, 1, -1])]
    angles = [("-1.2", ".25"), ("-.5", "1.5"), (".1", ".5"), ("1.1", ".25")]
    previous = None
    for h in map(mp.mpf, ("1e-12", "1e-14", "1e-16")):
        epsilon = mp.sqrt(h)
        physical = exact(h)
        E = {powers: weight * epsilon**(4 - (3*powers[0] + sum(powers[1:])) / mp.mpf(2))
             for powers, weight in physical.items()}
        largest_error = mp.mpf(0)
        for X in (mp.mpf(10), mp.mpf(-15)):
            for direction in directions:
                for y_text, j_text in angles:
                    y0, j0 = mp.mpf(y_text), mp.mpf(j_text)
                    Z = direction * mp.sqrt(j0 * kappa / (direction.T * B * direction)[0])
                    Y = rho * y0
                    point = [X, X*Y, *[X*z for z in Z]]
                    longitudinal = [X, X*Y, 0, 0, 0, 0]
                    E_z = [value(derivative(E, i), point) for i in range(6)]
                    zero_z = [value(derivative(E, i), longitudinal) for i in range(6)]
                    F = value(E, point)/X**4
                    F0 = value(E, longitudinal)/X**4
                    F_Y = E_z[1]/X**3
                    j = (F-F0)/kappa
                    j_Y = (E_z[1]-zero_z[1])/(kappa*X**3)
                    j_Z = mp.matrix(E_z[2:])/(kappa*X**3)
                    F_Z = mp.matrix(E_z[2:])/X**3

                    # Logarithmic-radius derivative of the complete angular polynomial.
                    DX_F = sum((sum(powers)-4)*weight*mp.fprod(z**n for z,n in zip(point,powers))
                               for powers,weight in E.items())/X**4
                    DX_F0 = sum((sum(powers)-4)*weight*mp.fprod(z**n for z,n in zip(longitudinal,powers))
                                for powers,weight in E.items())/X**4
                    angular_y = (-4*F + (Z.T*F_Z)[0] - DX_F)/rho/c0
                    angular_z = J*F_Z/epsilon-F_Y*Z
                    angular_j = (j_Y*rho*c0*angular_y+(j_Z.T*angular_z)[0]
                                 +(DX_F-DX_F0)*F_Y/kappa)/c0
                    assert abs((j_Z.T * J * F_Z)[0]) < mp.mpf("1e-62")
                    largest_error = max(largest_error, abs(angular_y-(4*(1-y0*y0)-2*j0)),
                                        abs(angular_j+4*y0*j0), abs(j-j0))
        if previous is not None:
            assert largest_error < previous / 5
        previous = largest_error
        print("clock offset", mp.nstr(h), "max angular residual", mp.nstr(largest_error, 8))
    assert previous < mp.mpf("1e-4")


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    flow_name = "radiation-three-standing-projective-flow"
    parser.add_argument("--flow", type=Path, default=sibling/flow_name/("ch39-"+flow_name+".py"))
    names = {
        "two": "radiation-two-standing-drift",
        "three": "radiation-three-standing-threshold-obstruction",
        "endpoint": "radiation-three-standing-incoming-endpoint",
    }
    for key, name in names.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.flow.read_bytes()).hexdigest() == FLOW_SHA
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    mp.mp.dps = 85
    exact, a, B, kappa = scaled_polynomial(flow, evidence, loads(args.critical_seeds.read_text()))
    angular_samples(flow, exact, a, B, kappa)


if __name__ == "__main__":
    main()
