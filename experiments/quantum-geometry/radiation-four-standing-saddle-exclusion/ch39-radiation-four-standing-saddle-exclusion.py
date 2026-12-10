"""Replay the scalar saddle comparison's exact time and error powers."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "arrival": (
        "radiation-four-standing-critical-arrival",
        "bb919407721d4f734d25ea0956d463952dbf526a847dea9bddd845be229f78e1",
    ),
    "outward": (
        "radiation-four-standing-quantum-outward-capture",
        "ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a",
    ),
    "normal": (
        "radiation-four-standing-cubic-normal-form",
        "1748519be96441f105700fcaf50873fddb8aba37630ebf5ca7b7dd7e3081f22f",
    ),
}


def check_momentum_contraction():
    count = 0
    # e^(-(sigma-sigma0)/3) = scale. Both the exact damping
    # and the integrating-factor solution are then rational.
    for scale, momentum, force, current_lambda in product(
        (F(1, 7), F(1, 3), F(4, 5)),
        (F(-3, 4), F(1, 3)),
        (F(-1, 5), F(2, 7)),
        (F(1, 11), F(2, 9)),
    ):
        contraction = scale**6
        initial_lambda = current_lambda / scale
        integrated_source = F(3, 5) * force * current_lambda * (1 - scale**5)
        momentum_now = contraction * momentum + integrated_source
        differentiated = (
            -2 * contraction * momentum
            + F(3, 5) * force * current_lambda * (
                -F(1, 3) * (1 - scale**5) + F(5, 3) * scale**5
            )
        )
        assert differentiated == -2 * momentum_now + force * current_lambda
        assert abs(integrated_source) <= F(3, 5) * abs(force) * current_lambda
        assert current_lambda == scale * initial_lambda
        count += 1
    return count


def check_logarithmic_derivative():
    count = 0
    for q, lower, upper, alpha in product(
        (F(-2, 3), F(0), F(3, 5)),
        (F(1, 97), F(4, 133)),
        (F(1, 2), F(3, 4)),
        (F(13, 12), F(7, 6), F(5, 4)),
    ):
        assert q*q + lower > 0 and lower < upper
        chain_rule = (2*q*q - 2*alpha*lower) / (q*q + lower) - 2*q*q / (q*q + upper)
        resolved = 2*upper / (q*q + upper) - 2*(1+alpha)*lower / (q*q + lower)
        assert chain_rule == resolved
        assert resolved <= 2
        count += 1
    return count


def check_error_powers():
    count = 0
    for alpha in (F(13, 12), F(7, 6), F(5, 4)):
        rates = {
            "logarithmic multiplier": F(1, 3),
            "additive residual": F(4, 3) - alpha,
            "small position": alpha - 1,
            "scalar divided remainder": F(4, 3) - 1,
            "Egorov divided remainder": F(2) - 1,
        }
        assert all(rate > 0 for rate in rates.values())
        if alpha == F(7, 6):
            assert min(rates.values()) == F(1, 6)
        count += len(rates)
    return count


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument(f"--{name}", type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, digest) in SOURCES.items():
        assert sha256(getattr(args, name).read_bytes()).hexdigest() == digest, name

    print(f"PASS {check_momentum_contraction()} momentum contraction identities")
    print(f"PASS {check_logarithmic_derivative()} logarithmic derivative identities")
    print(f"PASS {check_error_powers()} integrable exponents")


if __name__ == "__main__":
    main()
