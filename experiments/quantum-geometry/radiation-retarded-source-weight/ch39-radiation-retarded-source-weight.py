#!/usr/bin/env python3
"""Replay the proper-time column estimate and the pulse weight asymptotics."""

import argparse
from hashlib import sha256
from math import cosh, exp, isclose, log1p, sinh
from pathlib import Path


def integrate(function, end, cells=8192):
    step = end / cells
    values = [function(index * step) for index in range(cells + 1)]
    return step * (
        values[0] + values[-1] + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    ) / 3


def remainder(lag, source_time, coefficient):
    if lag == 0:
        return 0.
    ratio = 1 + lag / source_time
    quarter_log = log1p(lag / source_time) / 4
    cosine_difference = 2 * sinh(quarter_log / 2)**2
    return (
        cosine_difference / lag
        - coefficient * lag * cosine_difference / cosh(quarter_log)
        - ratio**.25 * (1 - ratio**-2) / (120 * source_time)
    )


def check_columns():
    for pole, coefficient in ((1., .1), (1.5, .4), (2., 1.2)):
        target = 7 / (480 * pole**2) - 3 * coefficient / (16 * pole**4)
        errors = []
        for source_time in (64., 256., 1024.):
            scaled = source_time**2 * integrate(
                lambda lag: exp(-pole * lag) * remainder(lag, source_time, coefficient), 48.
            )
            errors.append(abs(scaled - target))
        assert errors[-1] < errors[0] / 8
        assert isclose(scaled, target, rel_tol=.02, abs_tol=5e-5)
        print(f"p={pole:g}, column limit={target:.8f}, replay={scaled:.8f}")


def check_pulse_weights():
    # Use the proved two-term adjoint profile as a fixture. Integrate the
    # full exponential lag and the compact pulse separately. The prediction
    # for the ratio cancels the adjoint correction at first order.
    for pole, adjustment, delay in ((1., -.2, .75), (1.5, .8, 1.2)):
        def pulse_weight(start):
            return integrate(
                lambda lag: exp(-pole * lag) * (1 + lag / start)**.25
                * (1 + adjustment / (start + lag)), 32., 512
            )

        for start in (32., 128., 512.):
            def window(first_time):
                return integrate(
                    lambda offset: exp(-pole * offset) * (offset * (1 - offset))**3
                    * (first_time + offset)**.25 * pulse_weight(first_time + offset),
                    1., 64,
                )

            ratio = window(start) / window(start + delay)
            predictor = 1 - delay / (4 * start)
            assert abs(ratio - predictor) < 4 / start**2
        print(f"p={pole:g}, reduced pulse ratio={ratio:.8f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-retarded-symbol" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "ae5a8fa35ca25b00c56212fdaea61930b70169a81416f04a331d4f9d8df7e899"
    )
    check_columns()
    check_pulse_weights()
    print("Fifteen proper-time column and shifted-pulse fixtures passed")


if __name__ == "__main__":
    main()
