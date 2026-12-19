"""Replay the certified corner and opposite-contact growth bounds."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path


SOURCES = {
    "radiation-corner-lapse/README.md":
        "b76cd3736b8c0c4d4f66d208b02f1d42720e890dd49fc4d6e269b0e5812b1bff",
    "radiation-planar-areal-development/README.md":
        "75bdd688f916e7c3a6eeaa576f3ca0af53fc24046831ef04302f3a053006b2f1",
    "radiation-planar-marked-development/README.md":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-nonlocal-corner/ch39-radiation-nonlocal-corner.py":
        "ee508080609a61c59ed08b2a138d8a99fd825157b06f4294c49b83b511c16e7b",
}
CORNER_REPLAY = "radiation-nonlocal-corner/ch39-radiation-nonlocal-corner.py"


def certify_growth(x_parameter, amplitude):
    y_lower, y_upper = Q(27, 5), Q(11, 2)
    assert y_lower**2 < 9 + amplitude**2 < y_upper**2
    t_lower, t_upper = amplitude / y_upper, amplitude / y_lower
    assert (t_lower, t_upper) == (Q(9, 11), Q(5, 6))
    threshold_lower = x_parameter * t_lower * (1 + t_lower)
    threshold_upper = x_parameter * t_upper * (1 + t_upper)
    assert threshold_lower == Q(1800, 121) > 12
    assert threshold_upper == Q(275, 18)

    # Bound the positive-root expression for X μ/6 − y_*.
    radical_lower, radical_upper = Q(33, 10), Q(67, 20)
    assert radical_lower**2 < 1 + Q(2, 3) * threshold_lower
    assert 1 + Q(2, 3) * threshold_upper < radical_upper**2
    assert y_lower * (radical_lower - 3) / 2 == Q(81, 100)
    assert y_upper * (radical_upper - 3) / 2 == Q(77, 80)


def certify_volume():
    count = 0
    # m=x_Z, height_slope=dτ/dZ. The remainder is the exact square in (4).
    for velocity in (Q(-4, 5), Q(-1, 3), Q(0), Q(2, 5), Q(9, 10)):
        for m in (Q(1, 3), Q(1), Q(7, 4)):
            cap_squared = m**2 / (1 - velocity**2)
            maximizing_slope = m * velocity / (1 - velocity**2)
            for slope_offset in (Q(-2, 5), Q(0), Q(1, 9)):
                height_slope = maximizing_slope + slope_offset
                density_squared = (
                    m**2 + 2 * m * velocity * height_slope
                    - (1 - velocity**2) * height_slope**2
                )
                assert cap_squared - density_squared == (1 - velocity**2) * slope_offset**2
                count += 1
    return count


def main():
    siblings = Path(__file__).resolve().parent.parent
    for relative, expected in SOURCES.items():
        source = siblings / relative
        actual = sha256(source.read_bytes()).hexdigest()
        assert actual == expected, f"{source}: SHA-256 {actual}, expected {expected}"
    print(f"{len(SOURCES)} source digests verified")

    original = run_path(str(siblings / CORNER_REPLAY))
    x_parameter, amplitude = original["X"], original["DELTA"]
    assert (x_parameter, amplitude) == (10, Q(9, 2))
    viscosity = siblings / "radiation-exact-viscosity-trace" / "ch39-radiation-exact-viscosity-trace.py"
    original["certify"](viscosity)
    certify_growth(x_parameter, amplitude)
    print("81/100 < normalized initial contact density rate < 77/80")
    print(f"{certify_volume()} exact volume-cap square identities verified")


if __name__ == "__main__":
    main()
