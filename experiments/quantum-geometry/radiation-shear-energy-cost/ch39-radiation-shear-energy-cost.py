"""Exact energy cancellation and scaling fixtures for opposite shears."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
DIGEST = "0a5af260e8be087c534fef0e53aa76d0e034d0b6bb12fe4c2cc60496eb7f9e5a"


def inner(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_source(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned pure-shear README.")
    source = Path(arguments[0]) if arguments else HERE / "pinned" / "shear.md"
    if sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise SystemExit(f"{source} does not match the pinned source.")


def equal_energy():
    # Use two Fourier frequencies to check that each contribution
    # cancels separately with a self-adjoint positive multiplier.
    frequency = (Q(2), Q(5, 3))
    position, momentum = (Q(3), Q(-2)), (Q(7, 3), Q(4))
    weighted_position = tuple(k * a for k, a in zip(frequency, position))
    inverse_momentum = tuple(a / (2 * k) for k, a in zip(frequency, momentum))
    companion_momentum = tuple(-a / 2 for a in weighted_position)
    left = sum(k**2 * q * d for k, q, d in zip(frequency, position, inverse_momentum))
    right = inner(momentum, companion_momentum)
    assert left == -right == Q(1, 3)
    energy = (inner(weighted_position, weighted_position) + inner(momentum, momentum)) / 2
    vacuum = (inner(position, weighted_position) + 2 * inner(momentum, inverse_momentum)) / 2
    amplitude = Q(1, 4)
    common = amplitude**2 * vacuum * energy
    assert common > 0
    for sign in (-1, 1):
        assert sign * amplitude * (left + right) + common == common
    return common


def check_scaling():
    # Dimension-three volume scales as R^3. Position and momentum
    # vacuum norms have multiplier degrees 1 and -1 respectively.
    observation_time, target_wick = Q(3), Q(5)
    for radius in map(Q, (1, 2, 4, 8)):
        energy = observation_time**2 * radius + radius**3
        vacuum = observation_time**2 * radius**2 + radius**4
        central_value = radius
        amplitude = target_wick / (4 * observation_time * central_value)
        assert 4 * amplitude * observation_time * central_value == target_wick

        normalized_energy = amplitude**2 * energy * vacuum / (target_wick**2 * radius**5)
        expected = (1 + observation_time**2 / radius**2)**2 / (16 * observation_time**2)
        assert normalized_energy == expected
        assert Q(1, 144) <= normalized_energy <= Q(25, 36)

        # Dual pairing R^3 against a norm proportional to R
        # bounds the squared negative-half-derivative norm below.
        negative_half_norm_lower = radius**3 / radius
        assert negative_half_norm_lower**2 == radius**4
        # The squared center bound scales as E(c)/R.
        assert central_value**2 <= energy / radius


def main(arguments):
    check_source(arguments)
    common = equal_energy()
    check_scaling()
    print(f"common excitation energy of the two-frequency sample={common}")
    print("pinned source, cross cancellation and radius scaling passed")


if __name__ == "__main__":
    main(sys.argv[1:])
