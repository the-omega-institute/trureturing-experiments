#!/usr/bin/env python3
"""Check the spectral logarithmic constant and the two crossover scales."""

import argparse
from hashlib import sha256
from math import exp, isclose, log, sin
from pathlib import Path


def check_log_energy():
    # A unit box for V has |Vhat(2k)|²=(sin k/k)². Its log energy is -3/2
    # since the absolute difference of two uniform samples has density 2(1-r).
    cutoff = 128
    cells = 32768
    step = cutoff / cells

    def density(momentum):
        if momentum == 0:
            return 1.
        return ((sin(momentum) / momentum)**2 - exp(-momentum)) / momentum

    samples = [density(index * step) for index in range(cells + 1)]
    integral = step / 3 * (
        samples[0] + samples[-1]
        + 4 * sum(samples[1:-1:2]) + 2 * sum(samples[2:-1:2])
    )
    expected = 1.5 - log(2)
    assert abs(integral - expected) < 1 / (2 * cutoff**2) + 1e-7
    print(f"Log-energy spectral constant {integral:.9f}, exact {expected:.9f}")


def inverse_time_root(log_amplitude, constant):
    # X=3/(e*eta) for log(eta)+C-3/(e*eta)=0.
    target = log_amplitude + log(3) + constant
    lower, upper = 1., target
    for _ in range(64):
        midpoint = (lower + upper) / 2
        if midpoint + log(midpoint) > target:
            upper = midpoint
        else:
            lower = midpoint
    return (lower + upper) / 2


def check_logarithmic_crossover():
    for constant in (-2., 0., 2.):
        for large_log in (32., 128., 512.):
            root = inverse_time_root(large_log, constant)
            refined = large_log - log(large_log) + log(3) + constant
            error = abs(root - refined)
            assert isclose(root + log(root), large_log + log(3) + constant, abs_tol=1e-12)
            # The derivative of x+log(x) is greater than one.
            residual = abs(log(refined / large_log))
            assert error <= residual + 1e-12
        assert error < .02
        print(f"Outgoing constant {constant:+g}, inverse-time error {error:.6g}")


def check_cancelled_crossover():
    spectral_constant, moment, square_moment = 1.3, -2., .9
    for first_index in (3, 4, 6):
        power = first_index + 1
        coefficient = (first_index + 2) * (first_index + 3) * moment / 4
        zero = (-coefficient / spectral_constant)**(1 / power)
        assert isclose(spectral_constant + coefficient / zero**power, 0., abs_tol=1e-13)
        assert spectral_constant + coefficient / (.9 * zero)**power < 0
        assert spectral_constant + coefficient / (1.1 * zero)**power > 0
        for amplitude in (1e-3, 1e-5):
            log_time = .3 / amplitude**2
            scaled_log_term = 4.5 * amplitude**2 * square_moment**2 * log_time
            assert isclose(scaled_log_term, 4.5 * .3 * square_moment**2)
        print(f"First nonzero moment {first_index}, power-scale zero {zero:.9f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-conformal-pulse-memory" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "33b411d10722268ae91d0cc25b98efa9cae47282e8dc18c9e60920acc5a30820"
    )
    check_log_energy()
    check_logarithmic_crossover()
    check_cancelled_crossover()
    print("Thirteen log-energy and crossover fixtures passed")


if __name__ == "__main__":
    main()
