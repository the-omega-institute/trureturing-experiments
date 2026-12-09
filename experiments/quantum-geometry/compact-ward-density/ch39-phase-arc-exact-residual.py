"""Replay the intersection of the two residual disks on a centered arc."""

from cmath import exp, sqrt as complex_sqrt
from math import cos, fsum, pi, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

PHASE_BAND = run_path(str(Path(__file__).with_name("ch39-half-hold-phase-band.py")))
sum_complex = PHASE_BAND["sum_complex"]
TOL = 4e-13


def moments(weights, phasors):
    first = sum_complex([weight*point for weight, point in zip(weights, phasors)])
    second = sum_complex([weight*point**2 for weight, point in zip(weights, phasors)])
    return first, second-first**2


def covariance_boundary(z, residual):
    variance = 1-abs(z)**2
    assert variance > 0 and abs(abs(residual)-variance) < TOL
    direction = complex_sqrt(residual/abs(residual))
    alignment = (z*direction.conjugate()).real
    radius = sqrt(alignment**2+variance)
    lower = -alignment-radius
    upper = variance/(-lower)
    weights = (upper/(upper-lower), -lower/(upper-lower))
    return weights, (z+lower*direction, z+upper*direction)


def arc_boundary(z, c, residual):
    q = z.real-c
    assert q > 0 and -1 < c < 1
    variance = 1-abs(z)**2
    a = 2*q*z+variance
    interior = (a+residual)/(2*q)
    assert abs(abs(interior)-1) < TOL
    alpha = interior.real-z.real
    beta = interior.imag-z.imag
    assert variance*alpha >= q*(alpha**2+beta**2)-TOL and alpha > 0
    delta = interior.real-c
    edge_sine = sqrt(1-c*c)
    imaginary_numerator = delta*z.imag-q*interior.imag
    assert abs(alpha**2*edge_sine**2-imaginary_numerator**2
               -delta*(variance*alpha-q*(alpha**2+beta**2))) < TOL
    weight = q/delta
    edge_skew = (z.imag-weight*interior.imag)/edge_sine
    return ((weight, (1-weight+edge_skew)/2, (1-weight-edge_skew)/2),
            (interior, complex(c, edge_sine), complex(c, -edge_sine)))


def three_slot_spectrum(z, c, residual):
    variance = 1-abs(z)**2
    q = z.real-c
    assert variance > 0 and q >= -TOL
    assert abs(residual) <= variance+TOL
    assert abs(2*q*z+variance+residual) <= 2*q+TOL
    if abs(abs(residual)-variance) < TOL:
        return covariance_boundary(z, residual)

    # Remove mass at the upper edge until the remaining covariance saturates.
    edge = complex(c, sqrt(1-c*c))
    distance = z-edge
    squared_distance = abs(distance)**2
    step = ((variance-abs(residual))*(variance+abs(residual))
            / (2*(variance*squared_distance-(residual*distance.conjugate()**2).real)))
    assert 0 < step < variance/squared_distance
    remainder_z = z+step*distance
    remainder_residual = (1+step)*(residual-step*distance**2)
    weights, phasors = covariance_boundary(remainder_z, remainder_residual)
    return ((step/(1+step), *(weight/(1+step) for weight in weights)),
            (edge, *phasors))


def check_spectrum(z, c, residual, weights, phasors):
    assert len(weights) == len(phasors) <= 3
    assert all(weight >= -TOL for weight in weights) and abs(fsum(weights)-1) < TOL
    assert all(abs(abs(point)-1) < TOL and point.real >= c-TOL for point in phasors)
    actual_z, actual_residual = moments(weights, phasors)
    assert abs(actual_z-z) < TOL and abs(actual_residual-residual) < TOL


def check_nearest():
    print("z                     c          exact minimum |R|     nearest R")
    for z, c in ((0.4+0j, 0.2), (0.13+0.62j, -0.03), (-0.2+0.33j, -0.4),
                 (0.4+0.0j, -0.6), (-0.1+0.25j, -0.9), (0.4+0.33j, -1.0),
                 (0.13+0.62j, 0.13), (0.0j, 0.0)):
        variance = 1-abs(z)**2
        q = z.real-c
        a = 2*q*z+variance
        minimum = max(0,abs(a)-2*q)
        residual = -minimum*a/abs(a) if minimum else 0j
        check_spectrum(z, c, residual, *three_slot_spectrum(z,c,residual))
        if minimum and q > 0:
            check_spectrum(z, c, residual, *arc_boundary(z,c,residual))
        print(f"{z!s:<21} {c:<10g} {minimum:<21.12g} {residual:.12g}")

    # The earlier zero-residual threshold lies on the arc disk boundary.
    for z in (0.4+0j, 0.3+0.5j, -0.45-0.15j):
        c, weights, phasors = PHASE_BAND["calibrated_spectrum"](z)
        check_spectrum(z, c, 0j, weights, phasors)
        check_spectrum(z, c, 0j, *arc_boundary(z,c,0j))
        check_spectrum(z, c, 0j, *three_slot_spectrum(z,c,0j))
    print("Eight nearest points and three previous phase-threshold cases verified.")


def check_random_spectra():
    rng = Random(3910)
    checked = 0
    for h in (0.2, 0.7, 1.4, 2.0, 2.8, pi):
        c = cos(h)
        for count in (2, 3, 6, 15):
            for _ in range(40):
                original_weights = [rng.random() for _ in range(count)]
                total = fsum(original_weights)
                weights = [weight/total for weight in original_weights]
                phasors = [exp(1j*rng.uniform(-h,h)) for _ in range(count)]
                z, residual = moments(weights, phasors)
                variance = 1-abs(z)**2
                q = z.real-c
                assert abs(residual) <= variance+TOL
                assert abs(2*q*z+variance+residual) <= 2*q+TOL
                check_spectrum(z, c, residual, *three_slot_spectrum(z,c,residual))
                if count == 2:
                    new_weights, new_phasors = covariance_boundary(z,residual)
                    assert all(any(abs(new-old) < 1e-8 for new in new_phasors)
                               for old in phasors)
                checked += 1

    # A single interior phasor and the two edges saturate the local disk.
    for h in (0.3, 0.8, 1.4, 2.3, 2.9):
        c = cos(h)
        for _ in range(40):
            weights = (0.2, 0.27, 0.53)
            phasors = (exp(1j*rng.uniform(-0.99*h,0.99*h)), exp(1j*h), exp(-1j*h))
            z, residual = moments(weights, phasors)
            check_spectrum(z, c, residual, *arc_boundary(z,c,residual))
    print(f"{checked} random spectra and 200 local-disk boundary spectra reconstructed.")


def check_sampled_disk_points():
    rng = Random(3911)
    checked = 0
    for z, c in ((0.6+0.12j, 0.2), (0.2+0.35j, -0.1), (-0.4+0.6j, -0.72),
                 (0.1-0.25j, -0.8), (0.3+0.4j, -1.0)):
        variance = 1-abs(z)**2
        q = z.real-c
        a = 2*q*z+variance
        accepted = 0
        for _ in range(4000):
            residual = variance*sqrt(rng.random())*exp(2j*pi*rng.random())
            if abs(a+residual) > 2*q:
                continue
            check_spectrum(z,c,residual,*three_slot_spectrum(z,c,residual))
            accepted += 1
            if accepted == 40:
                break
        assert accepted == 40
        checked += accepted
    print(f"{checked} points sampled directly from the disk intersection realized.")


if __name__ == "__main__":
    check_nearest()
    check_random_spectra()
    check_sampled_disk_points()
