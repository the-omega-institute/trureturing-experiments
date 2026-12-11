"""Replay curvature response, source conservation and the endpoint estimates."""

from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path
import sys


def verify_curvature_jets():
    # In proper time set a(τ,λ) = a0(τ)(1+λ b(τ)+λ² c(τ)).
    # Evaluate at a point where the background radiation Hubble rate is 1/4.
    h0, h0_dot = Q(1, 4), Q(-1, 8)
    b, b_dot, b_ddot = Q(2, 3), Q(-3, 5), Q(2, 7)
    c_dot, c_ddot = Q(4, 9), Q(3, 11)
    h1, h2 = b_dot, c_dot - b * b_dot
    h1_dot, h2_dot = b_ddot, c_ddot - b_dot**2 - b * b_ddot
    from_riccati = (
        6 * (h0_dot + 2 * h0**2),
        6 * (h1_dot + 4 * h0 * h1),
        6 * (h2_dot + 4 * h0 * h2 + 2 * h1**2),
    )
    # Independent expansion of R=6(ä/a+(ȧ/a)²).
    background_acceleration = h0_dot + h0**2
    first_acceleration = b_ddot + 2 * h0 * b_dot
    second_acceleration = c_ddot + 2 * h0 * c_dot - b * first_acceleration
    from_scale_factor = (
        6 * (background_acceleration + h0**2),
        6 * (first_acceleration + 2 * h0 * b_dot),
        6 * (second_acceleration + b_dot**2 + 2 * h0 * (c_dot - b * b_dot)),
    )
    assert from_riccati == from_scale_factor
    assert from_riccati[0] == 0
    assert from_riccati[1:] != (0, 0)


def verify_conserved_source():
    scale, hubble, amplitude = Q(5, 2), Q(2, 7), Q(3, 100)
    profile, profile_derivative = Q(11, 13), Q(-8, 9)
    density = amplitude * profile / scale**4
    density_derivative = amplitude * profile_derivative / scale**4 - 4 * hubble * density
    pressure = density / 3 - amplitude * profile_derivative / (3 * hubble * scale**4)
    assert density_derivative + 3 * hubble * (density + pressure) == 0
    delta_clock = Q(-3, 4)
    # A quadratic proper-time profile has this exact expansion.
    evaluate = lambda time: time**2 - time + 2
    background_clock = Q(5, 3)
    assert amplitude * evaluate(background_clock + amplitude * delta_clock) == (
        amplitude * evaluate(background_clock)
        + amplitude**2 * (2 * background_clock - 1) * delta_clock
        + amplitude**3 * delta_clock**2
    )


def verify_moving_endpoint():
    # A toy incoming-matched trial makes the proper clock lag after onset.
    onset, deadline, amplitude = Q(3), Q(5), Q(1, 1000)

    def clock(at):
        return (at**2 - onset**2) / 2 - amplitude * (at - onset)**5 / 5

    target = (deadline**2 - onset**2) / 2
    assert clock(deadline) < target < clock(deadline + Q(1, 100))
    assert deadline - onset > 0

    # A negative first Dyson density dominates even at small interior r,
    # since all higher densities carry the same shrinking leading factor.
    elapsed_time = Q(3)
    norm_potential = Q(1, 100)
    weight = elapsed_time**2 * norm_potential
    relative_sum = sum(weight**j / factorial(j) for j in range(1, 12))
    geometric_bound = weight / (1 - weight)
    assert 0 < relative_sum < geometric_bound < Q(1, 2)
    for leading_factor in (Q(1, 100), Q(1, 10**6), Q(1, 10**12)):
        assert -leading_factor + leading_factor * geometric_bound < 0


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-single-probe-reconstruction': 'cfca6ae56647149db0c5dd7d36f58947a38b2cea64ab391d510112b9766100a0',
        'radiation-nonlinear-causal-constraint': '88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641',
        'radiation-covariance-reconstruction': '3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90',
        'radiation-pairing-sector-observability': '3e57070e62f910624fc18414ec6af7734575ad358b8100763b42782eaf2be5c2',
    }
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_curvature_jets()
    verify_conserved_source()
    verify_moving_endpoint()
    print('Proper curvature derivatives, conservation and shifted endpoint passed')


if __name__ == '__main__':
    main()
