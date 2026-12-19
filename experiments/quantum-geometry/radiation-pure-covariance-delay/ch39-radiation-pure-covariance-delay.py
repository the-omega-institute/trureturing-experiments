"""Replay the shifted pure covariance and finite observation inequalities."""

from fractions import Fraction
from hashlib import sha256
from math import cos, isclose, sin, sqrt
from pathlib import Path
import sys


def verify_displacement_and_support():
    eta0, onset, deadline = Fraction(2), Fraction(5), Fraction(47, 4)
    shift = Fraction(15, 8)
    envelope_width = Fraction(61, 16)
    assert 0 < deadline - 2 * onset < shift < eta0
    assert 2 * shift < envelope_width < eta0 + shift
    inward = Fraction(1, 128)
    peaks = (inward, envelope_width - inward)
    mean_distance = sum(abs(x - y) for x in peaks for y in peaks) / 4
    assert mean_distance == (envelope_width - 2 * inward) / 2 > shift
    pairing_width = Fraction(1, 16)
    assert -shift + pairing_width < 2 * onset - deadline
    assert -shift + pairing_width < eta0
    assert 2 * onset - (2 * onset) == 0


def verify_pure_covariance():
    for k, velocity, cross, shift in ((0.41, 7, 0.3, 1.7), (2.1, 0.75, -0.2, 0.73), (4.0, 3.0, 0.5, 0.8)):
        vacuum = k
        half_trace = sqrt(vacuum**2 + velocity**2 / 4 + cross**2)
        position, momentum = half_trace - velocity / 2, half_trace + velocity / 2
        for branch in (-1, 1):
            off_diagonal = branch * cross
            assert isclose(position * momentum - off_diagonal**2, vacuum**2)
            v = sqrt(position)
            w = vacuum / v
            assert isclose((off_diagonal / v)**2 + w**2, momentum)
            assert isclose(v * w, vacuum)

        # Free rotation turns the cross change into the translated odd profile.
        for time in (0.0, 1.7, 4.3):
            cosine, sine = cos(k * (time + shift)), sin(k * (time + shift))
            plus = position * cosine**2 + momentum * sine**2 + 2 * cross * cosine * sine
            minus = position * cosine**2 + momentum * sine**2 - 2 * cross * cosine * sine
            assert isclose(plus - minus, 2 * cross * sin(2 * k * (time + shift)), abs_tol=1e-14)


def verify_fixed_trace_bound():
    vacuum, lower_root, upper_root = Fraction(2), Fraction(1), Fraction(4)
    trace = lower_root + upper_root
    for position in (Fraction(3, 4), lower_root, Fraction(5, 2), upper_root, Fraction(17, 4)):
        allowed_cross_square = position * (trace - position) - vacuum**2
        assert allowed_cross_square == (position - lower_root) * (upper_root - position)
        assert (allowed_cross_square >= 0) == (lower_root <= position <= upper_root)
    assert lower_root * (trace - lower_root) - vacuum**2 == 0
    shift = Fraction(1, 4)
    position, momentum = lower_root + shift, upper_root - shift
    assert position + momentum == trace
    assert position * momentum - vacuum**2 == shift * (upper_root - lower_root - shift) > 0


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = (
        'radiation-pure-infrared-anomaly',
        'radiation-covariance-reconstruction',
        'radiation-infrared-anomaly-cancellation',
    )
    digests = (
        '0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a',
        '3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90',
        '88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62',
    )
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in slugs]
    for path, digest in zip(paths, digests, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_displacement_and_support()
    verify_pure_covariance()
    verify_fixed_trace_bound()
    print('Two-bump shift, pure covariance factor and observation thresholds passed')


if __name__ == '__main__':
    main()
