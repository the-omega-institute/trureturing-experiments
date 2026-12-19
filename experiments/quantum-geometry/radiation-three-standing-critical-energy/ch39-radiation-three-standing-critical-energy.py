"""Replay signs of the three-mode adapted energy with the full actual Weyl polynomial."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

COMPACT_SHA = "040b2d50ca8406399bc4d305b001c6f9f8b963cb71af8164dc5422063d9ad71c"


def derivative_costs():
    """Check the mixed-scale derivative upper bounds for all retained degree blocks."""
    quartic = [(4, 0, 0), (3, 1, 1), (2, 2, 0), (1, 3, 1), (0, 4, 2)]
    lower = [(3, 0, Fraction(3, 2)), (2, 1, Fraction(5, 2)),
             (1, 2, Fraction(3, 2)), (0, 3, Fraction(5, 2)),
             (2, 0, 1), (1, 1, 2), (0, 2, 3),
             (1, 0, Fraction(5, 2)), (0, 1, Fraction(7, 2)), (0, 0, 4)]
    for position, normal, epsilon_exponent in quartic + lower:
        for position_derivatives in range(position + 1):
            for normal_derivatives in range(normal + 1):
                # Each remaining paired XW costs M^(1/2) and no epsilon loss.
                paired = min(position-position_derivatives, normal-normal_derivatives)
                unpaired_normal = normal-normal_derivatives-paired
                exponent = epsilon_exponent-Fraction(unpaired_normal, 2)
                assert exponent >= Fraction(-position_derivatives, 2)
                remaining_degree = position+normal-position_derivatives-normal_derivatives
                assert Fraction(remaining_degree, 4) <= 1-Fraction(position_derivatives+normal_derivatives, 4)
    for l in range(4):
        # l longitudinal third-Moyal contractions contribute l total X derivatives.
        assert -1+l-Fraction(l, 2) >= -1


def adapted_energy_samples(compact, flow, evidence, seed):
    exact, a, B, kappa = compact["scaled_polynomial"](flow, evidence, seed)
    value, derivative = flow["value"], flow["derivative"]
    threshold_low = mp.mpf(3)/5
    threshold_high = mp.mpf(3)/4
    correction = 2*kappa
    angles = [("-.35","-.8"), ("-.9","-.1"), ("-.75",".4"),
              ("-.5",".65"), ("-.8",".69"), ("-.7",".85"),
              ("-.3","1.1"), ("-.3","2.0")]
    directions = [mp.matrix([1, 1, -1, 2]), mp.matrix([-1, 2, 1, -1])]
    minimum = mp.inf
    count = 0
    for h in map(mp.mpf, ("1e-12", "1e-14", "1e-16")):
        epsilon = mp.sqrt(h)
        actual = exact(h)
        step = h*mp.mpf("1e-16")
        plus, minus = exact(h+step), exact(h-step)
        E, D = {}, {}
        for powers, coefficient in actual.items():
            scale = epsilon**(4-(3*powers[0]+sum(powers[1:]))/mp.mpf(2))
            E[powers] = coefficient*scale
            D[powers] = -h*(plus[powers]-minus[powers])/(2*step)*scale
        E_gradient = [derivative(E, i) for i in range(6)]
        for X in (mp.mpf(14), mp.mpf(-25)):
            for direction in directions:
                for y_raw, e_raw in angles:
                    y0, e0 = mp.mpf(y_raw), mp.mpf(e_raw)
                    j0 = e0+1-y0*y0
                    assert j0 > 0
                    Z = direction*mp.sqrt(j0*kappa/(direction.T*B*direction)[0])
                    P = X*y0*mp.sqrt(kappa/a)
                    point = [X, P, *[X*z for z in Z]]
                    pure = [X, P, 0, 0, 0, 0]
                    energy = value(E, point)
                    excess = energy-value(E, pure)
                    drift = value(D, point)
                    e = y0*y0-1+excess/(kappa*X**4)
                    gradient = [value(component, point) for component in E_gradient]
                    gradient_pure = [value(component, pure) for component in E_gradient[:2]]
                    e_X = -2*a*P*P/(kappa*X**3) - 4*excess/(kappa*X**5)
                    e_X += (gradient[0]-gradient_pure[0])/(kappa*X**4)
                    e_P = 2*a*P/(kappa*X**2)+(gradient[1]-gradient_pure[1])/(kappa*X**4)
                    hD_e = e+1+(drift-value(D, pure))/(kappa*X**4)
                    hD_e += e_X*gradient[1]-e_P*gradient[0]
                    theta = mp.mpf(1)
                    theta_prime = mp.mpf(0)
                    if e >= threshold_high:
                        theta = mp.mpf(0)
                    elif e > threshold_low:
                        u = (e-threshold_low)/(threshold_high-threshold_low)
                        theta = 1-3*u*u+2*u**3
                        theta_prime = (-6*u+6*u*u)/(threshold_high-threshold_low)
                        assert hD_e > 0
                    hD_X4 = -3*X**4+4*X**3*gradient[1]
                    hD_adapted = -2*energy+drift+correction*(hD_X4*theta+X**4*theta_prime*hD_e)
                    assert hD_adapted < 0 and energy+correction*X**4*theta > 0
                    minimum = min(minimum, -hD_adapted/(kappa*X**4))
                    count += 1
    print(count, "actual inward/high-energy checks, smallest normalized derivative margin", mp.nstr(minimum,10))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    names = {"compact": "radiation-three-standing-critical-compact",
             "flow": "radiation-three-standing-projective-flow",
             "two": "radiation-two-standing-drift",
             "three": "radiation-three-standing-threshold-obstruction",
             "endpoint": "radiation-three-standing-incoming-endpoint"}
    for key, name in names.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=sibling/"radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.compact.read_bytes()).hexdigest() == COMPACT_SHA
    compact = run_path(str(args.compact))
    assert sha256(args.flow.read_bytes()).hexdigest() == compact["FLOW_SHA"]
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    mp.mp.dps = 85
    derivative_costs()
    adapted_energy_samples(compact, flow, evidence, loads(args.critical_seeds.read_text()))


if __name__ == "__main__":
    main()
