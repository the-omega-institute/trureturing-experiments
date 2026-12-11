"""Replay derivative estimates and ultraviolet shell bounds for the pure phase."""

from hashlib import sha256
from math import comb, e, factorial, log, log1p
from pathlib import Path
import sys


def denominator(radius):
    return log(e + radius) * log(log(e**e + radius))**2


def decay_scale(radius):
    return radius / denominator(radius)


def verify_derivative_products():
    for order in range(24):
        total_weight = factorial(order) * denominator(order)**order
        for index in range(order + 1):
            factor = factorial(index) * denominator(index)**index
            rest = order - index
            other = factorial(rest) * denominator(rest)**rest
            assert comb(order, index) * factor * other <= total_weight * (1 + 1e-14)


def verify_shell_recovery():
    derivative_radius = 4
    selection = 1 / (8 * derivative_radius)
    tail_coefficient = selection * log(2)
    weight_coefficient = tail_coefficient / 4
    previous_shell = float("inf")
    for exponent in range(12, 43):
        radius = 2**exponent
        rate = decay_scale(radius)
        order = int(selection * rate)
        assert 1 <= order <= radius
        ratio = derivative_radius * order * denominator(order) / radius
        assert ratio <= 0.5
        logarithmic_tail = order * log(ratio)
        assert logarithmic_tail <= log(2) - tail_coefficient * rate

        outer_rate = decay_scale(2 * radius)
        assert rate <= outer_rate <= 2 * rate
        # The full-line shell length is twice the positive shell length.
        shell_bound = 0.5 * log(2 * radius) + log(2) - tail_coefficient * rate
        shell_bound += weight_coefficient * outer_rate
        assert shell_bound < previous_shell
        previous_shell = shell_bound


def verify_polynomial_absorption():
    order = 8
    phase_scale_squared = 0.25
    decay_coefficient = 0.01
    for exponent in (24, 28, 32, 36):
        radius = 2**exponent
        multiplier = order * log1p(phase_scale_squared * radius**2)
        assert multiplier <= decay_coefficient * decay_scale(radius) / 2


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-pure-arbitrary-horizon", "1b285db1e0d2f769239185c995a1b8eea8aa4a003f865aa790ef3037663de803"),
        ("radiation-pure-fixed-normalization", "a4eb9bb009f168b4f4866140da9ce891f1c94bd076f56adb5939d7f0d2c37d7e"),
        ("radiation-log-uv-threshold", "13e0a2e29ed24e2384d93b4a95196b5162d3cb8b9d973ae2b55510f57764e674"),
    )
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_derivative_products()
    verify_shell_recovery()
    verify_polynomial_absorption()
    print("Logarithmic derivative products, weighted shell recovery and polynomial absorption passed")


if __name__ == "__main__":
    main()
