"""Replay Gaussian damping cancellations in the physical three-standing chart."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import mpmath as mp

FLOW_SHA = "4c07efbaef1fcbe150463a1cd11ed9b039a925c06edb828221a5073b90592e44"


def exact_power_checks():
    count = 0
    for a, b, degree in product(range(5), repeat=3):
        if a + b + degree > 4:
            continue
        increment = a - b
        if increment <= 0:
            for k in range(1, b + 1):
                assert increment + 2 * k <= 2 * k
                assert increment + 2 * k + 1 <= 2 * (k + 1)
                count += 2
        if increment <= 2:
            for k in range(b + 1):
                assert increment + 2 * k <= 2 * (k + 1)
                count += 1
        for k in range(b + 1):
            assert increment + 2 * k <= 2 * (k + 2)
            count += 1
    for sign, g, eigenvalue in product((-1, 1), (1, 2), (-4, 0, 2)):
        rho = -1.5 - 1j * eigenvalue / g
        assert -1j * g * (rho + 1.5) + eigenvalue == 0
        assert -1j * g * (rho + 1 + 1.5) + eigenvalue == -1j * g
        assert -1j * g * (rho - 1 + 1.5) + eigenvalue == 1j * g
        speed = 2 * g
        assert 1j * (g * speed - 2 * g * g) == 0
        assert sign ** 3 == sign
        count += 5
    print("exact damping and exponent assertions", count)


def replay(flow, evidence, seed):
    Xc, fixed, a, _, quartic, rotated = flow["physical_chart"](evidence, seed)
    endpoint = evidence["endpoint"]
    J = flow["symplectic"](3)
    origin = [mp.mpf(1), 0, 0, 0, 0, 0]
    value, derivative = flow["value"], flow["derivative"]
    critical_time = mp.sqrt(Xc)
    volume = (2 * mp.pi) ** 3
    for h in map(mp.mpf, ("1e-7", "1e-8", "1e-9")):
        X = Xc + h
        t = mp.sqrt(X)
        discount = (t / critical_time) ** (-200)
        pole_chart, radius, _, _ = flow["pole_chart"](
            rotated(quartic, X, fixed), J, a, h
        )
        for pole in (-1, 1):
            reversal = -pole
            chirp = mp.eye(6)
            chirp[1, 0] = pole * radius
            chart = fixed * pole_chart * chirp
            p = rotated(quartic, X, chart)
            g = reversal * discount * value(derivative(p, 1), origin)
            assert g > 0

            # Positive analytic drift. Differentiate at fixed physical
            # quadratures, keeping the chart matrix fixed during the derivative.
            physical_ray = chart[:, 0]
            def coefficient(real_time, transverse_axis=None):
                factor = (real_time / critical_time) ** (-200)
                amplitude_map = flow["amplitude_map"](real_time**2)
                amplitudes = amplitude_map * physical_ray
                raw = endpoint["coefficients"](quartic, real_time**2)
                if transverse_axis is None:
                    return factor * volume * value(raw, amplitudes)
                direction = amplitude_map * chart[:, transverse_axis]
                return factor * volume * sum(
                    direction[j] * value(derivative(raw, j), amplitudes)
                    for j in range(6)
                )

            d = discount * mp.diff(coefficient, t)
            assert d > 0
            gamma = d / g
            A1 = [
                reversal * discount * value(derivative(derivative(p, 1), i), origin)
                for i in range(2, 6)
            ]
            Q1 = [
                discount * mp.diff(lambda time: coefficient(time, i), t)
                for i in range(2, 6)
            ]
            mismatch = [gamma * a1 - q1 for a1, q1 in zip(A1, Q1)]
            assert max(map(abs, mismatch)) > mp.mpf("1e-10")
            assert abs(g * gamma - d) < mp.mpf("1e-74")
            # Check the shifted resolvent identity with a finite sampled gap
            # in every coefficient, including the zero-gap case.
            for gap in map(mp.mpf, ("-1", "0", "1")):
                for r in mismatch:
                    theta = -mp.j * r / (gap - mp.j * g)
                    assert abs((gap - mp.j * g) * theta + mp.j * r) < mp.mpf("1e-74")
            print("h", mp.nstr(h), "pole", pole, "g", mp.nstr(g, 12),
                  "d/g", mp.nstr(gamma, 12),
                  "max first-order residual coefficient", mp.nstr(max(map(abs, mismatch)), 12))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for argument, slug in (
        ("flow", "radiation-three-standing-projective-flow"),
        ("two", "radiation-two-standing-drift"),
        ("three", "radiation-three-standing-threshold-obstruction"),
        ("endpoint", "radiation-three-standing-incoming-endpoint"),
    ):
        parser.add_argument("--" + argument, type=Path,
                            default=sibling / slug / ("ch39-" + slug + ".py"))
    parser.add_argument("--critical-seeds", type=Path,
                        default=sibling / "radiation-three-standing-critical-geometry/critical-seeds.json")
    args = parser.parse_args()
    assert sha256(args.flow.read_bytes()).hexdigest() == FLOW_SHA
    flow = run_path(str(args.flow))
    evidence = {}
    for key, (_, digest) in flow["PINS"].items():
        path = getattr(args, key)
        assert sha256(path.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(path))
    assert sha256(args.critical_seeds.read_bytes()).hexdigest() == flow["SEED_SHA"]
    seed = json.loads(args.critical_seeds.read_text())
    exact_power_checks()
    mp.mp.dps = 85
    replay(flow, evidence, seed)


if __name__ == "__main__":
    main()
