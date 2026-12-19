"""Check finite identities and estimates in the logarithmic UV threshold proof."""

from fractions import Fraction
from hashlib import sha256
from math import cos, exp, floor, log, prod, sin
from pathlib import Path
import argparse


DEPENDENCIES = (
    ("radiation-infrared-anomaly-cancellation",
     "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"),
    ("radiation-pure-infrared-anomaly",
     "0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a"),
)


def phi(momentum, order):
    return momentum / log(exp(1) + momentum)**order


def psi(momentum, order):
    denominator = log(exp(1) + momentum) * log(log(exp(exp(1)) + momentum))**order
    return momentum / denominator


def sinc(value):
    return sin(value) / value if value else 1.0


def verify_obstruction():
    gamma = Fraction(1, 360)
    for time in (Fraction(2), Fraction(3), Fraction(9, 4)):
        tail = -6 * gamma / time**4
        assert (time**4 * tail + 6 * gamma) / (1 + time**2)**3 == 0
        steady_profile = lambda t: 3 * t - gamma / t**2
        first_derivative = 3 + 2 * gamma / time**3
        energy = (-first_derivative / (2 * time)
                  + steady_profile(time) / (2 * time**2))
        assert energy == -Fraction(1, 240) / time**4
    assert (0**4 + 6 * gamma) / (1 + 0**2)**3 == 6 * gamma
    for order in (Fraction(1, 4), 1, 2, 3):
        for momentum in (1, 2, 32, 256, 10**4):
            assert phi(momentum / 2, order) >= phi(momentum, order) / 2
            assert phi(momentum + 1, order) <= 2 * phi(momentum, order)


def verify_uniform_product():
    scale = 0.15
    for order in (1.25, 1.5, 2.0):
        for frequency in (10**4, 10**5, 10**6):
            count = floor((scale / 2) * phi(frequency, order))
            assert count > 0
            scaled_radii = [
                frequency * scale / (j * log(exp(1) + j)**order)
                for j in range(1, count + 1)
            ]
            assert min(scaled_radii) >= 2
            assert all(abs(sinc(radius)) <= 0.5 for radius in scaled_radii)
            assert prod(abs(sinc(radius)) for radius in scaled_radii) <= 0.5**count
    for frequency in (10**4, 10**5, 10**6):
        order, growth = 1.5, 3
        count = floor(phi(frequency, order) / (2 * growth))
        bracket = growth * count * log(exp(1) + count)**order / (2 * frequency)
        assert 0 < bracket <= 0.5

    for frequency in (10**5, 10**6, 10**7):
        inner_order, envelope_order = 1.5, 2.0
        count = floor(scale * psi(frequency, inner_order) / 2)
        assert count > 0
        assert frequency * scale * psi(count, inner_order) / count**2 >= 2
        assert psi(frequency / 2, envelope_order) >= psi(frequency, envelope_order) / 2
        assert psi(frequency, inner_order) > psi(frequency, envelope_order)


def verify_envelope():
    # Finite version of the autocorrelation argument with a narrow uniform.
    outer_order = 2
    indices = range(-40, 41)
    weights = {j: exp(-phi(abs(j), outer_order)) for j in indices}
    radius = 1 / (8 * max(indices))
    autocorrelation_support = 2 * radius
    assert all(abs(j) * autocorrelation_support <= 0.25 for j in indices)
    assert cos(0.25) > 0

    def envelope(k):
        return sum(weight * sinc(radius * (k - j))**2 for j, weight in weights.items())

    for k in (0.1, 0.7, 1, 3.2, 12.75, 30.9):
        nearest = floor(k + 0.5)
        exact = envelope(k)
        assert exact >= weights[nearest] * cos(radius)**2
        assert exact < envelope(0)
    for k in (10**4, 10**5, 10**6):
        assert phi(k / 2, 1.5) >= phi(k, outer_order) / 2


def verify_covariance():
    for a0 in (Fraction(1, 4), Fraction(1), Fraction(5)):
        for ratio in (Fraction(5, 4), Fraction(2), Fraction(20)):
            # These pure pairs give an exact rational square-root branch.
            position, velocity = a0 / ratio, a0 * ratio
            difference = velocity - position
            momentum = a0
            spectrum = momentum**2 * difference
            energy = momentum**2 * (position + velocity - 2 * a0)
            assert position > 0 and velocity > 0
            assert position * velocity == a0**2
            assert (position + velocity)**2 == difference**2 + 4 * a0**2
            assert 0 <= a0 - position <= min(a0, difference / 2)
            assert 0 <= energy <= spectrum
    # The sine-square primitive has second derivative 2 f cos(2kt).
    k, t = 0.75, 0.3
    eps = 2**-14
    primitive = lambda time: sin(k * time)**2 / k**2
    second_difference = (primitive(t + eps) - 2 * primitive(t) + primitive(t - eps)) / eps**2
    assert abs(second_difference - 2 * cos(2 * k * t)) < 1e-6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parent = Path(__file__).resolve().parent.parent
    for label, (name, _) in zip(("mixed", "pure"), DEPENDENCIES, strict=True):
        parser.add_argument(label, type=Path, nargs="?", default=parent / name / "README.md")
    args = parser.parse_args()
    for path, (_, sha) in zip((args.mixed, args.pure), DEPENDENCIES, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == sha, path
    verify_obstruction()
    verify_uniform_product()
    verify_envelope()
    verify_covariance()
    print("Pinned sources, cutoff identity, finite product decay, envelope and pure covariance checks passed.")


if __name__ == "__main__":
    main()
