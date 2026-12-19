"""Replay the algebra and the two robust volume-obstruction cases."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path


K = Q(1, 3)
A_EXPONENT = 1 / (1 + K)
SOURCES = {
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-planar-volume-clock-fan":
        "5b979efcf94cbab7c909c2a6cf49ea656ed394641995f9b2fb3ab5585729368f",
}


def check_sources():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in SOURCES.items():
        path = root / name / "README.md"
        actual = sha256(path.read_bytes()).hexdigest()
        assert actual == digest, f"{path} has SHA-256 {actual}, expected {digest}"


def check_entropy_and_flux():
    checked = 0
    for density, speed in product((Q(1, 7), Q(1), Q(11)), (Q(i, 13) for i in range(-12, 13))):
        gamma_sq = 1 / (1 - speed**2)
        enthalpy = (1 + K) * density * gamma_sq
        energy = enthalpy - K * density
        momentum = enthalpy * speed
        pressure = enthalpy * speed**2 + K * density
        radical = (5 * energy - 3 * pressure) / 2
        assert energy > abs(momentum)
        assert radical > 0 and radical**2 == 4 * energy**2 - 3 * momentum**2
        for sign in (-1, 1):
            null_energy = energy + sign * momentum
            null_momentum = momentum + sign * pressure
            ratio = (speed + sign * K) / (1 + sign * K * speed)
            assert null_energy == density * (1 + sign * K * speed) / (1 - sign * speed)
            assert null_energy > abs(null_momentum)
            assert null_momentum / null_energy == ratio
            assert (ratio - sign * K) / (1 - sign * K * ratio) == speed
            assert 1 > K * speed**2
            checked += 1
        for r, u in product((Q(-3), Q(-1, 7), Q(0), Q(2)), repeat=2):
            delta_enthalpy = enthalpy * (r + 2 * speed * u)
            delta_speed = (1 - speed**2) * u
            delta_energy = delta_enthalpy - K * density * r
            delta_momentum = delta_enthalpy * speed + enthalpy * delta_speed
            delta_a_over_a = (A_EXPONENT - 1) * r + speed * u
            delta_av_over_a = delta_a_over_a * speed + delta_speed
            hessian_pullback = (-delta_a_over_a * delta_energy
                                + delta_av_over_a * delta_momentum) / density
            assert delta_energy - speed * delta_momentum == density * (r + (1 + K) * speed * u)
            assert hessian_pullback == K / (1 + K) * r**2 + 2 * K * speed * r * u + (1 + K) * u**2
            assert (hessian_pullback > 0) == (r != 0 or u != 0)
            second_radical = ((4 * delta_energy**2 - 3 * delta_momentum**2) * radical**2
                              - (4 * energy * delta_energy - 3 * momentum * delta_momentum)**2)
            assert -2 * second_radical / 3 == 8 * (momentum * delta_energy - energy * delta_momentum)**2
            checked += 1
    return checked


def check_volume_bound():
    speed, gamma = Q(3, 5), Q(5, 4)
    switch_density = Q(9, 8)
    clearance = min(gamma**2 - switch_density**2, switch_density**2 - 1) / 2
    midpoint = speed / (1 - speed**2)
    slope_min = (switch_density**2 - 1) / (4 * speed)
    assert 0 < slope_min < midpoint
    checked = 0
    for derivative in (Q(i, 32) for i in range(-120, 121)):
        for sign in (-1, 1):
            polynomial = 1 + 2 * sign * speed * derivative - (1 - speed**2) * derivative**2
            assert gamma**2 - polynomial == (1 - speed**2) * (derivative - sign * midpoint)**2
            if derivative == sign * midpoint:
                assert polynomial - clearance > switch_density**2
            if sign == 1 and polynomial + clearance > switch_density**2:
                assert derivative > slope_min
            checked += 1
    assert 0 < Q(15, 26)**2 < K < Q(11, 19)**2 < 1
    edge_upper = Q(11, 19) * (1 - speed**2) / (1 + Q(11, 19) * speed)
    assert 0 < edge_upper < Q(1, 3)
    assert slope_min / (1 + edge_upper * slope_min) > Q(1, 10)
    return checked


def main():
    check_sources()
    algebra_cases = check_entropy_and_flux()
    obstruction_cases = check_volume_bound()
    print(f"{algebra_cases} exact entropy and flux cases, {obstruction_cases} exterior volume cases passed")


if __name__ == "__main__":
    main()
