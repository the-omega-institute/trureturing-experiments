"""Replay the exact Einstein–radiation–scalar homogeneous solution."""
import argparse
from hashlib import sha256
from pathlib import Path
from math import exp, isclose, log, sqrt
from itertools import product


def transverse(log_volume, charge, shear, radiation, coupling, reference_volume=1.0, reference_radius=1.0):
    length = sqrt(shear**2 + 1.5 * coupling * charge**2)
    coefficient = 3 * coupling * radiation
    density = exp(2 * log_volume / 3)
    y = sqrt(length**2 + coefficient * density)
    y_ref = sqrt(length**2 + coefficient * reference_volume**(2 / 3))
    delta = coupling * charge**2 / (2 * length * (length + shear))
    log_radius = (
        log(reference_radius) + delta * (log_volume - log(reference_volume))
        + shear / length * log((y + length) / (y_ref + length))
    )
    return log_radius, y, length, delta


def radius(volume, charge, shear, radiation, coupling):
    return exp(transverse(log(volume), charge, shear, radiation, coupling)[0])


def curvature(volume, charge, shear, radiation, coupling):
    a = radius(volume, charge, shear, radiation, coupling)
    return coupling * a**4 * (4 * radiation / (3 * volume**(10 / 3)) + charge**2 / volume**4)


def affine(volume, charge, shear, radiation, coupling, steps=2048):
    # Substitute v=volume*t^3. The transformed integrand vanishes at t=0.
    total = 0.0
    for index in range(1, steps + 1):
        t = index / steps
        v = volume * t**3
        log_a, y, _, _ = transverse(log(v), charge, shear, radiation, coupling)
        value = 3 * volume**2 * t**5 * exp(-2 * log_a) / y
        weight = 1 if index == steps else 4 if index % 2 else 2
        total += weight * value
    return total / (3 * steps)


def check_close(actual, expected, tolerance=1e-8):
    assert isclose(actual, expected, rel_tol=tolerance, abs_tol=1e-11), (actual, expected)


def replay():
    checks = 0
    # Independent substitution of the constraint and the differential equation.
    for shear, radiation, coupling, charge, volume in product(
        (0.4, 1.7), (0.5, 2.0), (0.8, 1.3), (0.0, 0.2, -1.1), (0.03, 0.7, 2.4)
    ):
        lv = log(volume)
        h = 1e-5
        log_a, y, _, _ = transverse(lv, charge, shear, radiation, coupling)
        derivative = (transverse(lv + h, charge, shear, radiation, coupling)[0]
                      - transverse(lv - h, charge, shear, radiation, coupling)[0]) / (2 * h)
        check_close(derivative, (1 - shear / y) / 3, 2e-7)
        ha = derivative * y / volume
        hx = ha + shear / volume
        check_close(2 * hx * ha + ha**2,
                    coupling * (radiation * volume**(-4 / 3) + charge**2 / (2 * volume**2)), 5e-7)
        check_close(transverse(0, charge, shear, radiation, coupling)[0], 0)
        check_close(log_a, transverse(lv, -charge, shear, radiation, coupling)[0])
        checks += 4

    for shear, radiation, coupling, volume in product(
        (0.4, 1.7), (0.5, 2.0), (0.8, 1.3), (0.03, 0.7, 2.4)
    ):
        ac = 2 * shear / (sqrt(shear**2 + 3 * coupling * radiation) + shear)
        a = radius(volume, 0, shear, radiation, coupling)
        check_close(volume**(2 / 3), 4 * shear**2 * a * (a - ac) / (3 * coupling * radiation * ac**2))
        checks += 1

    # Use logarithms for the exponentially small charge/volume scaling.
    for shear, radiation, coupling, z in product((0.4, 1.7), (0.5, 2.0), (0.8, 1.3), (0.3, 1.0, 4.0)):
        ac = 2 * shear / (sqrt(shear**2 + 3 * coupling * radiation) + shear)
        charge = 1e-5
        _, _, _, delta = transverse(0, charge, shear, radiation, coupling)
        check_close(delta / charge**2, coupling / (4 * shear**2), 2e-7)
        log_a = transverse(-z / delta, charge, shear, radiation, coupling)[0]
        check_close(log_a - log(ac), -z, 2e-7)
        checks += 2

    for shear, radiation, coupling, charge in product((0.5, 1.4), (0.6, 1.5), (0.8, 1.2), (0.4, -1.2)):
        lv = log(1e-11)
        log_a, _, length, delta = transverse(lv, charge, shear, radiation, coupling)
        y_ref = sqrt(length**2 + 3 * coupling * radiation)
        amplitude = (2 * length / (y_ref + length))**(shear / length)
        check_close(exp(log_a - delta * lv), amplitude, 1e-6)
        volume = exp(lv)
        xi = affine(volume, charge, shear, radiation, coupling)
        asymptotic = volume**(2 - 2 * delta) / (amplitude**2 * length * (2 - 2 * delta))
        check_close(xi / asymptotic, 1, 2e-6)
        alpha = delta / (2 - 2 * delta)
        check_close(xi**2 * curvature(volume, charge, shear, radiation, coupling),
                    2 * alpha * (1 - alpha), 3e-5)
        checks += 3

    # Zero-charge exponent and the separate curvature crossover limit.
    for shear, radiation, coupling, z in product((0.5, 1.4), (0.6, 1.5), (0.8, 1.2), (0.4, 1.8)):
        ac = 2 * shear / (sqrt(shear**2 + 3 * coupling * radiation) + shear)
        v = 1e-8
        xi = affine(v, 0, shear, radiation, coupling)
        xi2 = affine(v / 2, 0, shear, radiation, coupling)
        power = log(curvature(v / 2, 0, shear, radiation, coupling)
                    / curvature(v, 0, shear, radiation, coupling)) / log(xi / xi2)
        check_close(power, 5 / 3, 1e-5)
        charge = 1e-4
        v = abs(charge)**3 * z
        check_close(radius(v, charge, shear, radiation, coupling) / ac, 1, 5e-6)
        check_close(affine(v, charge, shear, radiation, coupling) / v**2,
                    1 / (2 * shear * ac**2), 6e-6)
        predicted = coupling * ac**4 * (4 * radiation / (3 * z**(10 / 3)) + z**-4)
        check_close(abs(charge)**10 * curvature(v, charge, shear, radiation, coupling), predicted, 2e-5)
        crossover = (3 * charge**2 / (4 * radiation))**1.5
        check_close(4 * radiation * crossover**(2 / 3) / (3 * charge**2), 1)
        checks += 5
    print(f"{checks} checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    sources = {
        "radiation-homogeneous-areal-boundary":
            "9c98af8135d967bbb9b22c389ceedcc94b6fead5d0ba99863d69719818c10cf2",
        "radiation-positive-area-null-extension":
            "a64e5efef961f80eac3d6a97e393045985652d279e78af84d15252c0e979ecdd",
    }
    root = parser.parse_args().source_directory
    for source, digest in sources.items():
        assert sha256((root / source / "README.md").read_bytes()).hexdigest() == digest
    print("Pinned sources verified:", len(sources))
    replay()
