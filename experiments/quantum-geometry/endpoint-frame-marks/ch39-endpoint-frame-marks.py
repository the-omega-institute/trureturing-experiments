"""Exact endpoint-mark and supplied-transition checks on the Brinkmann rectangle."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


GEOMETRY = Path(__file__).resolve().parent.parent
marks = run_path(str(
    GEOMETRY / "world-operator-holonomy-markings" / "ch39-world-operator-holonomy-markings.py"
))
wave = run_path(str(
    GEOMETRY / "world-operator-loop-holonomy" / "ch39-world-operator-curvature-holonomy.py"
))
I4, METRIC, CLOCK, NULL_LEG, SCREEN_X, SCREEN_Y = (
    marks[name] for name in ("IDENTITY", "METRIC", "CLOCK", "NULL_LEG", "SCREEN_X", "SCREEN_Y")
)
apply, boost, is_lorentz, marked_readings, multiply, null_rotation = (
    marks[name] for name in (
        "apply", "boost", "is_lorentz", "marked_readings", "multiply", "null_rotation"
    )
)
AMPLITUDE = Q(3, 7)
CORNERS = ((0, 0), (0, Q(5, 6)), (Q(2, 5), Q(5, 6)), (Q(2, 5), 0))
CLOCK_AND_AXES = (CLOCK, SCREEN_X, SCREEN_Y)


def inverse_lorentz(frame):
    return multiply(METRIC, multiply(tuple(zip(*frame)), METRIC))


def change_end_frames(target, edge, source):
    return multiply(target, multiply(edge, inverse_lorentz(source)))


def closed_product(links):
    product = I4
    for edge in links:
        product = multiply(edge, product)
    return product


def coordinate_frame(x, sign=1):
    # The v component changes by H(x)u/2; its columns trivialize the endpoint metric.
    half_profile = sign * AMPLITUDE * x**2 / 2
    return ((1, 0, 0, 0), (half_profile, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def verify_incomplete_marks():
    # A spatial half-turn around screen X fixes the clock and screen X.
    around_x = ((0, 2, 0, 0), (Q(1, 2), 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, -1))
    assert is_lorentz(around_x) and multiply(around_x, around_x) == I4
    assert around_x != I4
    assert apply(around_x, CLOCK) == CLOCK
    assert apply(around_x, SCREEN_X) == SCREEN_X
    assert apply(around_x, SCREEN_Y) != SCREEN_Y

    local = null_rotation(Q(1, 7), 0)
    assert change_end_frames(around_x, local, I4) != local
    assert change_end_frames(I4, local, around_x) != local

    # The spin central sign fixes all vector marks and changes any spinor transport.
    spin_link = ((1, Q(1, 7)), (0, 1))
    central_sign = ((-1, 0), (0, -1))
    for vector in CLOCK_AND_AXES:
        hermitian_parts = wave["pauli_matrix_parts"](vector)
        assert tuple(multiply(central_sign, multiply(part, central_sign))
                     for part in hermitian_parts) == hermitian_parts
    assert multiply(central_sign, spin_link) == multiply(spin_link, central_sign) != spin_link
    print("One spatial axis still permits a nontrivial target/source stabilizer; the spin sign fixes all vector marks.")


def verify_rectangle():
    frames = (
        boost(Q(2)), marks["HALF_TURN"], null_rotation(Q(-2, 5), Q(1, 3)), boost(Q(3)),
    )
    assert all(map(is_lorentz, frames))
    numerical_marks = {tuple(apply(frame, mark) for mark in CLOCK_AND_AXES) for frame in frames}
    assert len(numerical_marks) == len(frames)
    # Changing one frame changes its numerical tuple and the links incident to it.
    links = []
    endpoint_only = []
    for i, (start, frame) in enumerate(zip(CORNERS, frames)):
        j = (i + 1) % len(CORNERS)
        end = CORNERS[j]
        receiving_frame = frames[j]
        physical = wave["transport_edge"](AMPLITUDE, start, end)
        incoming = coordinate_frame(start[1])
        outgoing = coordinate_frame(end[1])
        outgoing_inverse = coordinate_frame(end[1], -1)
        assert multiply(outgoing, outgoing_inverse) == I4
        assert multiply(tuple(zip(*incoming)), multiply(wave["brinkmann_metric"](AMPLITUDE, start[1]),
                                                       incoming)) == METRIC
        edge = multiply(outgoing_inverse, multiply(physical, incoming))
        assert is_lorentz(edge)
        reverse = wave["transport_edge"](AMPLITUDE, end, start)
        assert multiply(physical, reverse) == I4
        reverse_marked = multiply(coordinate_frame(start[1], -1),
                                  multiply(reverse, outgoing))
        assert reverse_marked == inverse_lorentz(edge)
        relabeled = change_end_frames(receiving_frame, edge, frame)
        assert change_end_frames(inverse_lorentz(receiving_frame), relabeled,
                                 inverse_lorentz(frame)) == edge
        links.append(relabeled)
        endpoint_only.append(change_end_frames(receiving_frame, I4, frame))

    flat_loop = closed_product(endpoint_only)
    curved_loop = closed_product(links)
    expected = wave["loop_transport"](AMPLITUDE, CORNERS + CORNERS[:1])
    assert expected == null_rotation(Q(1, 7), 0)
    wave["check_spin_lift"](expected, Q(1, 7))
    assert flat_loop == I4 and any(link != I4 for link in endpoint_only)
    assert curved_loop == change_end_frames(frames[0], expected, frames[0]) != I4
    base_marks = tuple(apply(frames[0], mark) for mark in (CLOCK, NULL_LEG, SCREEN_X, SCREEN_Y))
    assert marked_readings(flat_loop, *base_marks) == (0, 0, 0)
    assert marked_readings(curved_loop, *base_marks) == (Q(1, 49), Q(1, 7), 0)
    reversed_loop = closed_product(tuple(inverse_lorentz(edge) for edge in reversed(links)))
    assert multiply(curved_loop, reversed_loop) == I4
    assert marked_readings(reversed_loop, *base_marks) == (Q(1, 49), Q(-1, 7), 0)
    print("The endpoint-only rectangle has identity loop transport in all four frames.")
    print("Supplied Brinkmann edge transitions give signed shear +1/7, or -1/7 when reversed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact replay with Python assertions enabled.")
    verify_incomplete_marks()
    verify_rectangle()
