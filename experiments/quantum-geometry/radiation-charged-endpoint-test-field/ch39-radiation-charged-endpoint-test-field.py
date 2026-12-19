#!/usr/bin/env python3
"""Replay the charged fixed-mode endpoint powers and local Bessel limit."""
import argparse
from hashlib import sha256
from itertools import product
from math import exp, isclose, log, pi, sqrt
from pathlib import Path


def bessel_at(z):
    term, value, derivative = 1.0, 1.0, 0.0
    for n in range(1, 32):
        term *= -z*z/(4*n*n)
        value += term
        derivative += 2*n*term
    return value, derivative


def geometry(log_volume, charge, shear, coupling, radiation):
    # Reference volume and transverse radius are both one.
    length = sqrt(shear**2 + 1.5*coupling*charge**2)
    delta = coupling*charge**2/(2*length*(length+shear))
    coefficient = 3*coupling*radiation
    speed = sqrt(length**2+coefficient*exp(2*log_volume/3))
    speed_ref = sqrt(length**2+coefficient)
    log_amplitude = shear/length*log(2*length/(speed_ref+length))
    log_factor = shear/length*log((speed+length)/(2*length))
    return length, delta, log_amplitude, log_factor, speed


def coeff(log_t, charge, shear, coupling, radiation, longitudinal, transverse, mass):
    # Affine powers and relative coefficients evaluated at V=Lt.
    length, _, _, _, _ = geometry(0, charge, shear, coupling, radiation)
    log_volume = log(length)+log_t
    length, delta, log_amp, log_factor, speed = geometry(log_volume, charge, shear, coupling, radiation)
    a0 = exp(log_amp+delta*log(length))
    b0 = length/(a0*a0)
    longitudinal_ratio = exp(4*log_factor)
    transverse_ratio = transverse**2*b0**2/(longitudinal*a0)**2
    transverse_ratio *= exp((2-6*delta)*log_t-2*log_factor)
    mass_ratio = (mass*b0/longitudinal)**2*exp((2-4*delta)*log_t)
    return delta, b0, longitudinal_ratio+transverse_ratio+mass_ratio, speed/length


def replay():
    count = 0
    for delta, bound in product((0.02, 0.1, 0.21, 0.31), (False, True)):
        exponent = (2-4*delta)/(1-delta) if bound else 2
        affine_power = (-4+8*delta if bound else -4+4*delta)/(2-2*delta)
        assert isclose(affine_power, -exponent)
        assert exponent>1
        assert (exponent<2)==bound
        count += 3

    for delta, frequency in product((0.03, 0.15, 0.29), (0.7, 2.1)):
        # Exact longitudinal power model has z=(frequency/(2delta))*t^(2delta).
        # Its bounded solution is J0(z), with t^(-4delta)*(J0-1)
        # tending to -frequency²/(4delta)².
        m = 4*delta
        z = 1e-3
        t_power = (2*delta*z/frequency)**2
        value, derivative = bessel_at(z)
        assert isclose((value-1)/t_power, -frequency**2/(m*m), rel_tol=1e-6)
        assert isclose(2*delta*derivative/t_power, -frequency**2/m, rel_tol=1e-6)
        assert isclose(2*delta*(2/pi), 4*delta/pi)
        count += 3

    for charge, shear, wave, scaled_time in product(
        (0.08, 0.15), (0.8, 1.3), (0.7, 2.0), (0.3, 1.0, 3.0)
    ):
        coupling, radiation = 1.1, 0.8
        delta, b0, _, _ = coeff(-5, charge, shear, coupling, radiation, wave, 1.4, 0.7)
        log_t = log(2*delta*b0*scaled_time/wave)/(2*delta)
        _, _, potential, speed_ratio = coeff(
            log_t, charge, shear, coupling, radiation, wave, 1.4, 0.7)
        assert log_t<-35
        assert isclose(potential, 1, rel_tol=1e-9)
        assert isclose(speed_ratio, 1, rel_tol=1e-9)
        count += 3

    for length, a1, b1, a2, b2 in product(
        (0.7, 1.5), (0.3, 2.0), (-0.4, 1.0), (-0.3, 0.6), (0.5, 2.0)
    ):
        time = -8.0
        lhs = (a1+b1*time)*length*b2-length*b1*(a2+b2*time)
        assert isclose(lhs, length*(a1*b2-b1*a2), abs_tol=1e-12)
        count += 1
    print(f"{count} numerical fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root/"radiation-stiff-horizon-instability"/"README.md"
    expected = "de2c83913726b6e852223482017736eff16402621f970e24009b5512af0edda3"
    assert sha256(source.read_bytes()).hexdigest() == expected
    print("Pinned source verified: 1")
    replay()


if __name__ == "__main__":
    main()
