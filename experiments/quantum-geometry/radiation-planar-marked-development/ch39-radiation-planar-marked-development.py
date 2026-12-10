"""Replay the conformal sources, constraint transport and material shock algebra."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "areal": (
        "radiation-planar-areal-development",
        "75bdd688f916e7c3a6eeaa576f3ca0af53fc24046831ef04302f3a053006b2f1",
    ),
}


def fluid_row(rho, velocity, k):
    gamma_squared = 1 / (1 - velocity**2)
    pressure = k * rho
    boosted_enthalpy = (rho + pressure) * gamma_squared
    return (
        boosted_enthalpy - pressure,
        boosted_enthalpy * velocity,
        boosted_enthalpy * velocity**2 + pressure,
        pressure,
    )


def source_row(energy, momentum, stress, pressure, a, b, p, q):
    return (
        -energy * (a + 2 * p) - momentum * (2 * b + 2 * q) - stress * a - 2 * pressure * p,
        -energy * b - momentum * (2 * a + 2 * p) - stress * (b + 2 * q) + 2 * pressure * q,
    )


def fluid_checks():
    checks = 0
    for k in (Q(1, 3), Q(1, 5), Q(2, 3)):
        for rho in (Q(1, 9), Q(1), Q(11)):
            for velocity in (Q(-99, 100), Q(-2, 3), Q(0), Q(3, 5), Q(99, 100)):
                energy, momentum, stress, pressure = fluid_row(rho, velocity, k)
                for a, b, p, q in ((Q(2), Q(-1), Q(1, 5), Q(7, 9)), (Q(-4), Q(13), Q(-3), Q(1, 7))):
                    source1, source2 = source_row(energy, momentum, stress, pressure, a, b, p, q)
                    assert (source1 - velocity * source2) / rho == -(1 + k) * (
                        a + 2 * p + velocity * (b + 2 * q)
                    )
                    checks += 1
                    for sign in (-1, 1):
                        null_energy = rho * (1 + sign * k * velocity) / (1 - sign * velocity)
                        assert energy + sign * momentum == null_energy
                        assert source1 + sign * source2 == (
                            -(a + sign * b) * (energy + stress + 2 * sign * momentum)
                            - 2 * p * (null_energy + pressure)
                            - 2 * sign * q * (stress + sign * momentum - pressure)
                        )
                        checks += 2
    return checks


def constraint_case(data, arbitrary_derivatives, kappa, lapse_squared, area, residuals):
    a, b, p, q, r, l, rho, velocity = map(Q, data)
    bx, px, qx, rx, lx, pxx, qxx, energy_x, momentum_x, stress_x, pressure_x = map(Q, arbitrary_derivatives)
    ea, eb, ec, e1, e2, ebx = map(Q, residuals)
    energy, momentum, stress, pressure = fluid_row(rho, velocity, Q(1, 3))
    source1, source2 = source_row(energy, momentum, stress, pressure, a, b, p, q)
    at, pt, rt = (
        bx + p**2 - q**2 - r**2 + l**2 + kappa * lapse_squared * (-energy + stress - 2 * pressure) / 2 + ea,
        qx - 2 * p**2 + 2 * q**2 + kappa * lapse_squared * (energy - stress) / 2 + eb,
        lx - 2 * p * r + 2 * q * l + ec,
    )
    ax = Q(43, 7)
    bt, qt, lt = ax, px, rx
    energy_t, momentum_t = source1 - momentum_x + e1, source2 - stress_x + e2
    ptx = qxx - 4 * p * px + 4 * q * qx + kappa * lapse_squared * (
        2 * b * (energy - stress) + energy_x - stress_x
    ) / 2 + ebx

    h = 2 * a * p + 2 * b * q + p**2 - 2 * qx - 3 * q**2 - r**2 - l**2 - kappa * lapse_squared * energy
    m = -2 * a * q - 2 * b * p + 2 * px + 2 * p * q + 2 * r * l - kappa * lapse_squared * momentum
    ht = 2 * (at * p + a * pt + bt * q + b * qt + p * pt - pxx - 3 * q * qt - r * rt - l * lt)
    ht -= kappa * lapse_squared * (2 * a * energy + energy_t)
    hx = 2 * (ax * p + a * px + bx * q + b * qx + p * px - qxx - 3 * q * qx - r * rx - l * lx)
    hx -= kappa * lapse_squared * (2 * b * energy + energy_x)
    mt = 2 * (-at * q - a * qt - bt * p - b * pt + ptx + pt * q + p * qt + rt * l + r * lt)
    mt -= kappa * lapse_squared * (2 * a * momentum + momentum_t)
    mx = 2 * (-ax * q - a * qx - bx * p - b * px + pxx + px * q + p * qx + rx * l + r * lx)
    mx -= kappa * lapse_squared * (2 * b * momentum + momentum_x)

    assert area * (ht + mx + 2 * p * h + 2 * q * m) == area * (
        2 * p * ea + 2 * (a + p) * eb - 2 * r * ec - kappa * lapse_squared * e1
    )
    assert area * (mt + hx + 2 * p * m + 2 * q * h) == area * (
        -2 * q * ea + 2 * (q - b) * eb + 2 * l * ec + 2 * ebx - kappa * lapse_squared * e2
    )


def constraint_checks():
    checks = 0
    for offset in range(-12, 13):
        data = [Q((offset * n + 13) % 29 - 13, n) for n in range(1, 9)]
        data[-2] = 1 + abs(data[-2])
        data[-1] = Q(offset, 13)
        derivatives = [Q((7 * j + 5 * offset) % 49 - 24, j + 2) for j in range(11)]
        for errors in ([0] * 6, [Q(offset + j, j + 1) for j in range(6)]):
            constraint_case(data, derivatives, Q(13, 9), Q(2, 3), Q(17, 6), errors)
            checks += 2
    return checks


def shock_checks():
    checks = 0
    for k in (Q(1, 3), Q(1, 11), Q(7, 8)):
        for ratio in (Q(1), Q(5, 4), Q(3), Q(17, 5), Q(53)):
            # Squared velocities in the shock frame from the two stress balances.
            ahead = k * (ratio + k) / (1 + k * ratio)
            behind = k * (1 + k * ratio) / (ratio + k)
            assert ahead * behind == k**2
            baryon_ratio_squared = (ahead / (1 - ahead)) / (behind / (1 - behind))
            assert baryon_ratio_squared == ratio * (ratio + k) / (1 + k * ratio)
            log_derivative = 1 - (1 + k) * (1 + ratio / (ratio + k) - k * ratio / (1 + k * ratio)) / 2
            assert log_derivative == k * (1 - k) * (ratio - 1)**2 / (
                2 * (ratio + k) * (1 + k * ratio)
            )
            assert log_derivative >= 0
            checks += 4
    return checks


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    for name, (slug, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=directory.parent / slug / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name
    print(f"PASS {fluid_checks()} exact fluid source and null energy checks")
    print(f"PASS {constraint_checks()} exact constraint-transport checks")
    print(f"PASS {shock_checks()} exact shock and material-current checks")


if __name__ == "__main__":
    main()
