"""Replay finite weighted moments and normalization under an affine perturbation."""

from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import sys


def verify_jacobian():
    # A0=k and d=3k/2 make the unrotated half-trace 5k/4 exactly.
    modes = (Fraction(1), Fraction(3, 2), Fraction(2))
    envelope = (Fraction(1, 2), Fraction(2, 3), Fraction(1, 5))
    differences = [3 * k / 2 for k in modes]
    half_traces = [5 * k / 4 for k in modes]
    for k, d, s in zip(modes, differences, half_traces, strict=True):
        assert s**2 == k**2 + d**2 / 4

    weights = [d * f / (4 * s) for d, f, s in zip(differences, envelope, half_traces, strict=True)]
    moments = tuple(sum(w * k**j for k, w in zip(modes, weights, strict=True)) for j in (0, 2, 4))
    m0, m2, m4 = moments
    determinant = m0 * m4 - m2**2
    weighted_variance = sum(
        (k**2 - ell**2)**2 * w * v / 2
        for k, w in zip(modes, weights, strict=True)
        for ell, v in zip(modes, weights, strict=True)
    )
    assert determinant == weighted_variance > 0
    # At a single momentum the two derivatives would be proportional.
    assert weights[0] * (weights[0] * modes[0]**4) == (weights[0] * modes[0]**2)**2
    return moments


def verify_perturbed_target(moments):
    m0, m2, m4 = moments
    slope_derivative = Fraction(3, 4)
    radius = Fraction(1, 16)
    # Use the unperturbed output coordinates centered at the target.
    # This diagonal perturbation is a finite fixture for the small map error.
    perturbation = (Fraction(1, 10), -Fraction(1, 5), Fraction(1, 8))
    offset = (radius / 10, -radius / 5, radius / 8)
    assert max(abs(a) * radius + abs(b) for a, b in zip(perturbation, offset, strict=True)) < radius
    fixed_output = tuple(-b / (1 + a) for a, b in zip(perturbation, offset, strict=True))

    det = m0 * m4 - m2**2
    slope_output, intercept_output, energy_output = fixed_output
    x0 = slope_output / slope_derivative
    x1 = (m4 * intercept_output - m2 * energy_output) / det
    x2 = (-m2 * intercept_output + m0 * energy_output) / det
    restored = (slope_derivative * x0, m0 * x1 + m2 * x2, m2 * x1 + m4 * x2)
    assert restored == fixed_output
    assert all((1 + a) * y + b == 0 for a, y, b in zip(perturbation, restored, offset, strict=True))
    assert prod(1 + a for a in perturbation) > 0


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-pure-arbitrary-horizon", "1b285db1e0d2f769239185c995a1b8eea8aa4a003f865aa790ef3037663de803"),
        ("radiation-pure-infrared-anomaly", "0777df15a493aba458d0dd8c959eef519763e9279d74ea51f1fec9f03ef9232a"),
        ("radiation-infrared-anomaly-cancellation", "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"),
    )
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    moments = verify_jacobian()
    verify_perturbed_target(moments)
    print("Positive moment determinant and simultaneous slope, intercept and energy restoration passed")


if __name__ == "__main__":
    main()
