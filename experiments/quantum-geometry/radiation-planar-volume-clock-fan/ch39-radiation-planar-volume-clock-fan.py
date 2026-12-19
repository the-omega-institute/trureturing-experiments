"""Check rational bounds for the material-volume graph at v₀ = 3/5."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCE_DIGEST = "7566f034102ec0411c0c8ea70f975a4ac8950511bb8f8a0040feb153f4d10364"


def check_source():
    parser = argparse.ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent / "radiation-planar-reflection-rarefaction"
    parser.add_argument("--source", type=Path, default=sibling / "README.md")
    source = parser.parse_args().source
    actual = sha256(source.read_bytes()).hexdigest()
    assert actual == SOURCE_DIGEST, f"{source} has SHA-256 {actual}, expected {SOURCE_DIGEST}"


def check_exterior():
    speed = Q(3, 5)
    gamma = Q(5, 4)
    assert gamma**2 * (1 - speed**2) == 1
    sound_lower, sound_upper = Q(15, 26), Q(11, 19)
    assert sound_lower**2 < Q(1, 3) < sound_upper**2

    def edge(sound):
        eulerian_edge = (speed + sound) / (1 + speed * sound)
        material_edge = sound * (1 - speed**2) / (1 + speed * sound)
        assert material_edge == eulerian_edge - speed
        return material_edge

    assert Q(1, 4) < edge(sound_lower) < edge(sound_upper) < Q(1, 3)
    for signed_speed in (-speed, speed):
        slope_plus = (signed_speed + speed) / (1 - speed**2)
        slope_minus = (signed_speed - speed) / (1 - speed**2)
        expected = (Q(0), Q(-15, 8)) if signed_speed < 0 else (Q(15, 8), Q(0))
        assert (slope_plus, slope_minus) == expected
        for slope in (slope_plus, slope_minus):
            assert 1 + 2 * signed_speed * slope - (1 - speed**2) * slope**2 == 1
    return speed, gamma, sound_lower, (edge(sound_lower), edge(sound_upper))


def check_height_bounds(speed, gamma, edge_bounds):
    slope_bound = gamma**2 * speed
    edge_lower, edge_upper = edge_bounds
    original_height = slope_bound / 2
    assert original_height == Q(15, 32) < 1 / (2 * edge_upper)
    improved_lower = slope_bound / (1 + slope_bound * edge_upper)
    improved_upper = slope_bound / (1 + slope_bound * edge_lower)
    assert (improved_lower, improved_upper) == (Q(120, 161), Q(525, 704))
    assert original_height < improved_lower < improved_upper
    for edge in (edge_lower, edge_upper):
        for radius in (Q(1, 3), Q(1), Q(5, 2)):
            height = radius * slope_bound / (1 + slope_bound * edge)
            assert height == slope_bound * (radius - edge * height)
            assert height >= min(radius / (2 * edge), radius * slope_bound / 2)


def check_center(speed, gamma, sound_lower):
    # At v₀ = 3/5, the initial rapidity is log 2, so m_c = γ₀ * 2^sqrt(3).
    assert ((1 + speed) / (1 - speed)) == 4
    assert Q(19, 11)**2 < 3 < Q(26, 15)**2
    assert Q(33, 10)**11 < 2**19
    assert 2**26 < Q(10, 3)**15
    mass_lower, mass_upper = gamma * Q(33, 10), gamma * Q(10, 3)
    assert (mass_lower, mass_upper) == (Q(33, 8), Q(25, 6))
    slope_lower, slope_upper = Q(4), Q(49, 12)
    assert slope_lower**2 < mass_lower**2 - 1
    assert mass_upper**2 - 1 < slope_upper**2

    switch = Q(1, 24)
    assert switch < sound_lower / mass_upper
    # Every branch satisfies |F| ≤ m/(1−|v|) ≤ m_c/(1−v₀).
    assert switch * mass_upper / (1 - speed) < Q(1, 2)
    ratio_lower = (1 + switch * slope_lower) / (1 - switch * slope_lower)
    ratio_upper = (1 + switch * slope_upper) / (1 - switch * slope_upper)
    assert ratio_lower == Q(7, 5) < ratio_upper == Q(337, 239)
    return switch, slope_lower, slope_upper


def check_matching(switch, slope_lower, slope_upper):
    # Rational probes of the exact graph identities within the certified
    # central slope interval.
    count = 0
    for slope in (slope_lower, (slope_lower + slope_upper) / 2, slope_upper):
        for leaf in (Q(1, 5), Q(2, 7), Q(3)):
            switch_time = leaf / (1 - switch * slope)
            position = switch * switch_time
            ratio = (1 + switch * slope) / (1 - switch * slope)
            assert leaf + slope * position == switch_time
            assert leaf * ratio - slope * position == switch_time
            assert switch_time / leaf * (1 - switch * slope) == 1
            assert switch_time / leaf * (1 + switch * slope) == ratio
            assert 1 < ratio
            assert (1 + slope**2) - slope**2 == 1
            count += 1
    return count


def main():
    check_source()
    speed, gamma, sound_lower, edge_bounds = check_exterior()
    check_height_bounds(speed, gamma, edge_bounds)
    switch, slope_lower, slope_upper = check_center(speed, gamma, sound_lower)
    cases = check_matching(switch, slope_lower, slope_upper)
    print("Signed double-rarefaction source digest verified")
    print("Exterior slopes and height bound 15/32 verified for v₀ = 3/5 and L = 1")
    print("Improved height bound lies in (120/161, 525/704) at the same parameters")
    print("Central switch 1/24 and lapse ratio in (7/5, 337/239) verified")
    print(f"{cases} exact affine matching and lapse checks passed")


if __name__ == "__main__":
    main()
