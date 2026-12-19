"""Exact fixtures for curvature collars and a widened radiation cone."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
WICK_DIGEST = "d270ccab6fa0ce5f7535e219b500af8afdb0a887fb5087a7ba42591e6ad3e7c9"


def check_source(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned general-cone Wick README.")
    path = Path(arguments[0]) if arguments else HERE / "pinned" / "wick.md"
    actual = sha256(path.read_bytes()).hexdigest()
    if actual != WICK_DIGEST:
        raise SystemExit(f"{path} had digest {actual}; expected {WICK_DIGEST}")


def main(arguments):
    check_source(arguments)
    coupling, collar_trace = Q(1, 6), Q(9, 2)

    # At v=0 for u=v²b, both u_tt and the radial Laplacian equal 2b.
    # Scalar curvature uses ∂_t²u + □u = ∆u in this convention.
    time_second, spatial_laplacian = 2 * collar_trace, 2 * collar_trace
    flat_box = -time_second + spatial_laplacian
    curvature = time_second + flat_box
    assert curvature == 9
    born = -coupling * curvature
    assert born == -Q(3, 2)

    other_trace, cross_covariance = Q(3), Q(5, 7)
    second_born = -2 * coupling * other_trace
    wick_cross = 2 * born * second_born * cross_covariance
    assert wick_cross == Q(15, 7)

    time, onset, radius = Q(5), Q(2), Q(7, 2)
    first_center, second_center = Q(3), Q(11, 3)
    amplitude = Q(1, 4)
    pulse_integral = second_center - first_center
    pulse_first_moment = second_center * first_center - first_center * second_center
    assert pulse_first_moment == 0
    background_clock = (time**2 - onset**2) / 2
    trial_clock = background_clock + amplitude * pulse_first_moment
    assert trial_clock == background_clock == Q(21, 2)
    shifted_time = time + amplitude * pulse_integral
    assert shifted_time == Q(31, 6)
    assert time - onset < shifted_time - onset < radius

    # An algebraic one-sided sample H=(q-T)_+^4 verifies the exact
    # finite reading. The smooth continuum proof gives the flat jet.
    def radial_wave(event_time, radial_coordinate):
        if radial_coordinate == 0:
            return 8 * max(event_time - time, Q(0))**3
        positive = max(event_time + radial_coordinate - time, Q(0))**4
        negative = max(event_time - radial_coordinate - time, Q(0))**4
        return (positive - negative) / radial_coordinate

    assert radial_wave(Q(3), Q(2)) == radial_wave(time, Q(0)) == 0
    assert radial_wave(Q(3), Q(7, 4)) == 0
    assert radial_wave(shifted_time, Q(0))**2 == Q(1, 729)

    print(f"linearized curvature={curvature}, mixed Wick sample={wick_cross}")
    print(f"background cone radius={time-onset}, widened radius={shifted_time-onset}")
    print(f"finite normalized Wick sample={radial_wave(shifted_time, Q(0))**2}")
    print("pinned source, lapse curvature, and widened-cone fixtures passed")


if __name__ == "__main__":
    main(sys.argv[1:])
