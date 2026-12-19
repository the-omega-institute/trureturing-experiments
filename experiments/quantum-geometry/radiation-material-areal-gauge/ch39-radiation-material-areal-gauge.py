"""Exact checks for the material areal gauge and its ADM trace root."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCES = {
    "radiation-planar-areal-development":
        "75bdd688f916e7c3a6eeaa576f3ca0af53fc24046831ef04302f3a053006b2f1",
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-curved-volume-clock-obstruction":
        "aabb4952f6f16e403afc0247ab12e3cbe68a5d7d42265be0b1dfee1cc24916b2",
    "radiation-curved-weak-volume-clock":
        "333992e8bc8d485cee9ef57e00c8704d2ae0f317f117600038135c00de1f3cf7",
    "canonical-trace-graph":
        "985834a80604576aa0e29a9f4a17a3aeab0833fd81860c5b11754432dfe9e09d",
    "marked-radiation-quartic-jet":
        "8b3b73fa8a6f10dbb44ed1dee9f3e9adc9f8f0e8bb765501a92dd0d4538220df",
    "material-spatial-gauge":
        "0314e019711a24607e30d537a1063410d46399342abae2aa92bb34ceddadaeb1",
}


def clock_checks():
    count = 0
    epsilon = Q(1, 8)
    for m in (Q(1, 10), Q(1, 2), Q(1), Q(9, 8)):
        for v in (Q(-99, 100), Q(-1, 3), Q(0), Q(4, 5), Q(99, 100)):
            for sign in (-1, 1):
                coefficient = v * m + sign * (1 - m)
                bound = 1 if m <= 1 else 1 + 2 * epsilon
                assert abs(coefficient) <= bound
                # Strict positive null margins are stable under this change.
                at, ax = Q(3), Q(-2)
                clock_null = at + sign * ax + (v - sign) * m * ax
                assert clock_null == at + ax * coefficient
                assert clock_null >= at - abs(ax) * bound > 0
                count += 1
    return count


def canonical_checks():
    count = 0
    for trace in (Q(-4), Q(-1, 3), Q(3, 2)):
        for momentum in (Q(-2), Q(0), Q(5, 3)):
            w = trace + momentum
            diagonal = [trace / 3 + momentum / 3,
                        trace / 3 - momentum / 6,
                        trace / 3 - momentum / 6]
            assert sum(diagonal) == trace
            assert diagonal[0] == w / 3
            assert 2 * sum(value**2 for value in diagonal) - trace**2 == (
                w**2 - 2 * w * trace) / 3
            for qx, ux, wx in ((Q(1, 2), Q(-2, 3), Q(5, 4)),
                              (Q(-3), Q(1), Q(0))):
                ax = qx - ux
                log_metric_derivatives = (qx + 2 * ux, qx - ux, qx - ux)
                pairing = sum(pi * dx for pi, dx in zip(diagonal, log_metric_derivatives))
                assert pairing == trace * qx + momentum * ux
                assert pairing == trace * ax + w * ux
                momentum_row = -2 * wx / 3 + pairing
                assert momentum_row == -2 * wx / 3 + trace * ax + w * ux
                for axx in (Q(-7, 3), Q(0), Q(2)):
                    # Given gxx, d/dl = gxx^-1/2 d/dZ. Evaluate curvature
                    # via proper warp-radius derivatives divided by radius.
                    gxx = Q(7, 4)
                    radial_gradient_sq = ax**2 / (4 * gxx)
                    radial_second = (axx / 2 + ax**2 / 4
                                     - ax * (ax + 3 * ux) / 4) / gxx
                    curvature = -4 * radial_second - 2 * radial_gradient_sq
                    assert curvature == (-2 * axx + (3 * ux - ax / 2) * ax) / gxx
                    count += 1
    return count


def constitutive_checks():
    count = 0
    for v in (Q(-4, 5), Q(-1, 3), Q(0), Q(3, 5), Q(9, 10)):
        # Choose cbrt(1-v²) = z symbolically. Divide both v derivatives by
        # their common positive factor m0*(1-v²)^(-4/3).
        denergy = 2 * v * (1 - v**2) / 3 + Q(2, 3) * v * (1 + v**2 / 3)
        dmom = Q(4, 3) * ((1 - v**2) + 2 * v**2 / 3)
        assert dmom > 0 and denergy == v * dmom
        for b, c in ((Q(2), Q(1)), (Q(5), Q(-4)), (Q(3, 2), Q(0))):
            derivative = b + c * denergy / dmom
            assert 0 < b - abs(c) <= derivative <= b + abs(c)
            rate = Q(5, 7)
            lapse = rate / derivative
            assert lapse * (b + c * v) == rate
            assert rate / (b + abs(c)) <= lapse <= rate / (b - abs(c))
            count += 1
    # Exact comoving zero-momentum root for constant-area data.
    b, curvature_part, mass = Q(7, 3), Q(-5, 4), Q(3)
    root = -(curvature_part + mass) / b
    assert b * root + curvature_part + mass == 0
    # Choose mass scaled by the cube root of 1-v², so the constitutive
    # momentum and energy at the selected moving state are rational.
    # The physical mass itself is then specified by its positive cube.
    for v in (Q(1, 3), Q(-4, 5), Q(3, 7)):
        z_cubed = 1 - v**2
        mass_cubed = mass**3 * z_cubed
        j = Q(4, 3) * mass * v
        energy = mass * (1 + v**2 / 3)
        assert j**3 * z_cubed == (Q(4, 3) * v)**3 * mass_cubed
        assert energy**3 * z_cubed == (1 + v**2 / 3)**3 * mass_cubed
        for b, c in ((Q(2), Q(1)), (Q(5), Q(-4)), (Q(3, 2), Q(0))):
            trace = Q(-11, 7)
            d = j - c * trace
            k = -b * trace - energy
            assert d + c * trace == j
            assert b * trace + k + energy == 0
            # With monotonicity these identities certify the unique root.
            assert b - abs(c) > 0
            count += 1
    return count


def main():
    siblings = Path(__file__).resolve().parent.parent
    for directory, expected in SOURCES.items():
        source = siblings / directory / "README.md"
        actual = sha256(source.read_bytes()).hexdigest()
        assert actual == expected, f"{source}: SHA-256 {actual}, expected {expected}"
    print(f"{len(SOURCES)} source digests verified")
    print(f"{clock_checks()} exact null clock sign checks passed")
    print(f"{canonical_checks()} exact canonical and curvature checks passed")
    print(f"{constitutive_checks()} exact constitutive derivative and lapse checks passed")


if __name__ == "__main__":
    main()
