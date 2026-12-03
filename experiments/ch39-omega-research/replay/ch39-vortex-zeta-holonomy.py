"""Replay the certified zero sum and the Landau-section form-factor check."""

from hashlib import sha256
import json

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


PRECISION = 160
HEIGHT = 2048
COUNT = 1561
DEGREE = 3
PRIME = 19


def real_ball(value):
    return value.str(40, more=True)


def complex_ball(value):
    return {"real": real_ball(value.real), "imag": real_ball(value.imag)}


def verify_form_factor(slope):
    """Integrate each residue's truncated Gaussian density with tail balls."""
    pi = arb.pi()
    gaussian = (2 * pi * DEGREE).sqrt()
    # All truncated unfolded intervals below contain [-2, 2].
    tail = (2 * gaussian).erfc() * pi.sqrt() / gaussian
    tail_error = arb(0, tail)
    limit = arb(2) ** -100
    largest_error = arb(0)
    shifts = (arb(0), arb(1) / 7, -arb(1) / 7, 1 + arb(1) / 7, arb(1) / 3 + arb(1) / 7)
    for shift in shifts:
        for residue in range(DEGREE):
            centers = [arb(residue) / DEGREE + step for step in range(-4, 5)]
            assert shift - centers[-1] < -2 and shift + 1 - centers[0] > 2
            mass = arb(0)
            mode = acb(0)
            wave_number = 2 * pi * DEGREE
            imaginary_shift = wave_number / (2 * gaussian)
            for center in centers:
                left = gaussian * (shift - center)
                right = left + gaussian
                mass += right.erf() - left.erf()
                integral = acb(right, imaginary_shift).erf() - acb(left, imaginary_shift).erf()
                mode += integral * acb(0, -wave_number * (center - shift)).exp()
            scale = pi.sqrt() / (2 * gaussian)
            mass = scale * mass + tail_error
            mode = scale * slope * mode + acb(tail_error, tail_error)
            expected = slope * acb(0, wave_number * shift).exp()
            error = abs(mode / mass - expected)
            assert error.contains(0) and error < limit
            largest_error = largest_error.max(error.upper())
    return {
        "residues": DEGREE,
        "shifts_in_x_turns": ["0", "1/7", "-1/7", "1+1/7", "1/3+1/7"],
        "tested_modes": [0, DEGREE],
        "absolute_error_upper": real_ball(largest_error),
        "maximum_allowed_absolute_error": "2^-100",
    }


def certify():
    ctx.prec = PRECISION
    count = arb(HEIGHT).zeta_nzeros()
    assert count == COUNT
    zeros = acb.zeta_zeros(1, COUNT + 1)
    assert len(zeros) == COUNT + 1 and all(zero.real == arb(1) / 2 for zero in zeros)
    ordinates = [zero.imag for zero in zeros]
    assert ordinates[0] > 0
    assert all(left < right for left, right in zip(ordinates, ordinates[1:]))
    assert ordinates[-2] < HEIGHT and ordinates[-1] > HEIGHT

    log_prime = arb(PRIME).log()
    frequency = DEGREE * log_prime
    positive = acb(0)
    negative = acb(0)
    digest = sha256()
    for index, ordinate in enumerate(ordinates[:-1], 1):
        phase = frequency * ordinate
        positive += acb(0, phase).exp()
        negative += acb(phase.cos(), -phase.sin())
        digest.update(f"{index}\t{real_ball(ordinate)}\n".encode("ascii"))
    assert positive.conjugate().overlaps(negative)
    assert positive.real < 0 and positive.imag > 0
    assert negative.real < 0 and negative.imag < 0

    slope = (-arb.pi() * DEGREE / 2).exp()
    landau_linear = -log_prime / (2 * arb.pi() * arb(PRIME**DEGREE).sqrt())
    return {
        "engine": {"python_flint": __version__, "flint": __FLINT_VERSION__, "precision_bits": PRECISION},
        "cutoff": HEIGHT,
        "positive_zeros_counted_with_multiplicity": COUNT,
        "first_ordinate": real_ball(ordinates[0]),
        "last_included_ordinate": real_ball(ordinates[-2]),
        "first_excluded_ordinate": real_ball(ordinates[-1]),
        "included_indexed_ordinate_balls_sha256": digest.hexdigest(),
        "prime": PRIME,
        "first_torus_degree": DEGREE,
        "zero_holonomy_bradlow_slope_per_mean_intensity": real_ball(slope),
        "positive_orientation": {
            "sum": complex_ball(positive),
            "mean": complex_ball(positive / COUNT),
            "bradlow_slope_sum": complex_ball(slope * positive),
        },
        "negative_orientation": {
            "sum": complex_ball(negative),
            "mean": complex_ball(negative / COUNT),
            "bradlow_slope_sum": complex_ball(slope * negative),
        },
        "paired_orientation": {"sum": complex_ball(acb(2 * positive.real))},
        "large_T_linear_coefficient": real_ball(landau_linear),
        "linear_term_at_cutoff": real_ball(HEIGHT * landau_linear),
        "landau_section_check": verify_form_factor(slope),
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
