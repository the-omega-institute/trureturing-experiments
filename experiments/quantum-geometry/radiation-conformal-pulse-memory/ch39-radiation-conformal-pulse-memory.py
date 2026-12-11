#!/usr/bin/env python3
"""Replay the retarded Stieltjes response and its oscillator sign."""

import argparse
from hashlib import sha256
from math import cos, isclose, sin, sqrt
from pathlib import Path


def integral(function, lower=1, upper=2):
    cells = 4096
    step = (upper - lower) / cells
    values = [function(lower + index * step) for index in range(cells + 1)]
    return step * (values[0] + values[-1] + 4 * sum(values[1:-1:2])
                   + 2 * sum(values[2:-1:2])) / 3


def pulse(time):
    value = (time - 1) * (2 - time)
    return value**6


def potential(time):
    value = (time - 1) * (2 - time)
    slope = 3 - 2 * time
    return 30 * value**4 * slope**2 + 12 * value**5 * (slope / time - 1)


def check_kernels():
    for time in (2.1, 3.0, 7.0, 20.0):
        moments = []
        for power in (1, 2, 3):
            original = integral(lambda s: potential(s) / (time - s)**power)
            adjoint = integral(lambda s: pulse(s) * ((power / (time - s) - 1 / s)**2
                               + power / (time - s)**2 + 1 / s**2)
                               / (time - s)**power)
            assert original > 0 and isclose(original, adjoint, rel_tol=3e-9)
            moments.append(original)
        base, first, second = moments
        density = first / time**5 + base / time**6
        trace = 2 * second / time**4 + 2 * first / time**5 + 2 * base / time**6
        density_derivative = -2 * second / time**5 - 6 * first / time**6 - 6 * base / time**7
        assert isclose(density_derivative + 4 * density / time, -trace / time,
                       rel_tol=1e-13)
        print(f"eta={time:4.1f}, trace/energy={trace / density:.9f}")



def check_moments():
    for power in (0, 1, 2, 3, 4):
        moment = integral(lambda s: s**power * potential(s))
        expected = (power - 1) * (power - 2) * integral(
            lambda s: s**(power - 2) * pulse(s)
        )
        assert isclose(moment, expected, rel_tol=2e-10, abs_tol=1e-13)
        print(f"moment {power}: {moment:.10g}")

def propagate(momentum, eta, mode_potential):
    cells = 4096
    step = (eta - 1) / cells
    position = complex(cos(momentum), -sin(momentum))
    velocity = -1j * momentum * position

    def acceleration(time, value):
        return (-momentum**2 + mode_potential(time)) * value

    for index in range(cells):
        time = 1 + index * step
        k1 = acceleration(time, position)
        middle_position = position + step * velocity / 2
        middle_velocity = velocity + step * k1 / 2
        k2 = acceleration(time + step / 2, middle_position)
        k3 = acceleration(time + step / 2, position + step * middle_velocity / 2)
        k4 = acceleration(time + step, position + step * (velocity + step * k2 / 2))
        position += step * (velocity + 2 * middle_velocity
                            + 2 * (velocity + step * k2 / 2)
                            + velocity + step * k3) / 6
        velocity += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return position, velocity


def check_born_variation():
    eta = 2.75
    deformation = 1e-5
    for momentum in (0.5, 2., 6.):
        forward, _ = propagate(
            momentum, eta, lambda t: deformation * potential(t) if t <= 2 else 0.
        )
        backward, _ = propagate(
            momentum, eta, lambda t: -deformation * potential(t) if t <= 2 else 0.
        )
        numerical = (abs(forward)**2 - abs(backward)**2) / (4 * momentum * deformation)
        predicted = integral(lambda s: potential(s) * sin(2 * momentum * (eta - s)))
        predicted /= 2 * momentum**2
        assert isclose(numerical, predicted, rel_tol=2e-5, abs_tol=5e-10)
        print(f"k={momentum:3.1f}, varied squared amplitude={numerical:.10g}")


def check_finite_pulse():
    amplitude = 512
    # The exact potential of a(t)=t*(1+amplitude*pulse(t)) is Q.
    def exact_potential(time):
        return amplitude * potential(time) / (1 + amplitude * pulse(time))

    zero_slope = integral(lambda t: (1 - (1 + amplitude * pulse(t))**-2) / t**2)
    zero_mode, zero_velocity = propagate(0, 2., exact_potential)
    assert isclose(zero_velocity.real, zero_slope, rel_tol=1e-9)
    assert isclose(zero_mode.real, 1 + 2 * zero_slope, rel_tol=1e-9)
    for momentum in (1e-4, .5, 2., 6.):
        wave, derivative = propagate(momentum, 2., exact_potential)
        incoming = abs(derivative - 1j * momentum * wave) / (2 * momentum)
        reflected = abs(derivative + 1j * momentum * wave) / (2 * momentum)
        assert isclose(incoming**2 - reflected**2, 1., abs_tol=1e-8)
        assert momentum * reflected**2 > 1e-8
        if momentum < .001:
            assert isclose(2 * momentum * reflected, zero_slope, rel_tol=2e-6)
        print(f"k={momentum:g}, finite pulse particle energy={momentum * reflected**2:.9g}")
        if momentum >= .5:
            # The small-amplitude reflected amplitude agrees with the
            # Born integral evaluated without propagating the wave.
            deformation = .001
            wave, derivative = propagate(
                momentum, 2.,
                lambda t: deformation * potential(t) / (1 + deformation * pulse(t)),
            )
            born_real = integral(lambda t: potential(t) * cos(2 * momentum * t))
            born_imag = integral(lambda t: potential(t) * sin(2 * momentum * t))
            predicted = abs(complex(born_real, born_imag))
            observed = abs(derivative + 1j * momentum * wave) / deformation
            assert isclose(observed, predicted, rel_tol=2e-4, abs_tol=2e-7)


def check_distinct_radii():
    for limit in (16, 64, 256):
        previous = 0.
        count = 0
        for axis in range(1, limit + 1):
            for transverse in range(1, int(sqrt(axis)) + 1):
                radial = sqrt(axis**2 + (transverse / 2)**2)
                assert axis < radial < axis + 1 and radial > previous
                previous = radial
                count += 1
        assert count > limit**1.5 / 2
        print(f"axis limit={limit}, distinct radii={count}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-induced-expansion-window" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "0f53ff743a082165f09a9fd098cd6701143028261aac2fc287a7dfb8ca61155c"
    )
    check_kernels()
    check_moments()
    check_born_variation()
    check_finite_pulse()
    check_distinct_radii()
    print("Twenty-eight response, scattering and lattice fixtures passed")


if __name__ == "__main__":
    main()
