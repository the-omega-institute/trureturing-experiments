"""Replay the sharp phase-resolved band for two survival moments."""

from cmath import exp
from math import acos, cos, fsum, pi, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

PROBABILITY = run_path(str(Path(__file__).with_name("ch39-half-hold-minimum-band.py")))
survival = PROBABILITY["survival"]
TOLERANCE = 1e-14


def probability_spectrum(r):
    if r >= PROBABILITY["TRANSITION"]:
        return PROBABILITY["two_edge_spectrum"](r)
    return PROBABILITY["three_slot_spectrum"](r)


def sum_complex(terms):
    return complex(fsum(value.real for value in terms),
                   fsum(value.imag for value in terms))


def calibrated_spectrum(z):
    x, y = z.real, z.imag
    c = (x-sqrt(1-y*y))/2
    v = sqrt(1-c*c)
    interior = z-2*c
    interior_weight = (x-c)/(x-3*c)
    edge_weight = 1-interior_weight
    weights = (interior_weight, edge_weight*(1+y/v)/2, edge_weight*(1-y/v)/2)
    phasors = (interior, complex(c, v), complex(c, -v))
    assert c < 0 and v > abs(y)
    assert min(weights) > 0 and abs(fsum(weights)-1) < TOLERANCE
    assert all(abs(abs(phasor)-1) < TOLERANCE and phasor.real >= c for phasor in phasors)
    return c, weights, phasors


def mismatch_bound(z, c):
    q = z.real-c
    # Endpoint spectra have q=0 exactly, with possible floating-point roundoff.
    assert q >= -TOLERANCE
    q = max(0, q)
    deficit = (1-abs(z)**2)/2
    return 2*(abs(q*z+deficit)-q)


def check_minima():
    best = []
    checked = 0
    print("s          phase angle   fixed-phase Bt       narrower-band mismatch")
    for s in (0.05, 0.4, 1/sqrt(3), 0.8, 0.99):
        free_phase_band = 2*acos((s-1)/2)
        probability_band = probability_spectrum(s*s)[0]
        assert free_phase_band > probability_band
        for angle in (0, 0.2, 1.2, pi/2, -2.3, pi):
            z = s*exp(1j*angle)
            c, weights, phasors = calibrated_spectrum(z)
            first = sum_complex([weight*phasor for weight, phasor in zip(weights, phasors)])
            second = sum_complex([weight*phasor**2 for weight, phasor in zip(weights, phasors)])
            assert abs(first-z) < TOLERANCE and abs(second-z*z) < TOLERANCE

            q = z.real-c
            shifted_weights = [(phasor.real-c)*weight for weight,phasor in zip(weights,phasors)]
            moment = sum_complex([weight*phasor for weight,phasor in zip(shifted_weights,phasors)])
            assert abs(fsum(shifted_weights)-q) < TOLERANCE
            assert abs(moment-q*phasors[0]) < TOLERANCE
            assert fsum(weight*abs(phasor-phasors[0])**2
                        for weight,phasor in zip(shifted_weights,phasors)) < TOLERANCE
            assert abs(mismatch_bound(z,c)) < TOLERANCE

            fixed_phase_band = 2*acos(c)
            assert fixed_phase_band >= free_phase_band-TOLERANCE
            narrower = cos((fixed_phase_band-1e-4)/2)
            assert mismatch_bound(z,narrower) > 0
            if angle == 0:
                assert abs(fixed_phase_band-free_phase_band) < TOLERANCE
                assert abs(weights[0]-(1+s)/(3-s)) < TOLERANCE
                assert all(abs(weight-(1-s)/(3-s)) < TOLERANCE for weight in weights[1:])
            if s == 0.4:
                print(f"{s:<10g} {angle:<13.8g} {fixed_phase_band:<20.10g} {mismatch_bound(z,narrower):.9g}")
            checked += 1
        # Include the full phase circle when checking the minimum over phase.
        assert all(2*acos(calibrated_spectrum(s*exp(2j*pi*k/360))[0])
                   >= free_phase_band-TOLERANCE for k in range(360))
        best.append((s, probability_band, free_phase_band))

    print(f"{checked} three-slot realizations and 1,800 phase comparisons verified.")
    print("s          probability-only Bt      phase-resolved Bt")
    for s, probability_band, phase_band in best:
        print(f"{s:<10.8g} {probability_band:<24.10g} {phase_band:.10g}")


def check_probability_overlap():
    print("r          probability-matching |m2-m1²|    certified lower bound")
    for r in (0.04, 0.25, 1/3, 0.4, 0.8, 0.99):
        band, weights, phases = probability_spectrum(r)
        first = survival(weights, phases, 1)
        second = survival(weights, phases, 2)
        assert abs(abs(first)**2-r) < TOLERANCE
        assert abs(abs(second)**2-r*r) < TOLERANCE
        difference = abs(second-first**2)
        certified = mismatch_bound(first,cos(band/2))
        expected = 2*r if r <= 1/3 else 1-r
        assert certified > 0 and abs(certified-expected) < TOLERANCE
        assert abs(difference-certified) < TOLERANCE
        print(f"{r:<10.8g} {difference:<32.10g} {certified:.10g}")


def check_arbitrary_spectra():
    rng = Random(3909)
    checks = 0
    for h in (0.05, 0.3, 0.7, 1.4, 2.3, pi):
        c = cos(h)
        for count in (2, 3, 7, 16):
            for _ in range(20):
                raw = [rng.random() for _ in range(count)]
                total = fsum(raw)
                weights = [weight/total for weight in raw]
                angles = [rng.uniform(-h,h) for _ in range(count)]
                first = survival(weights,angles,1)
                second = survival(weights,angles,2)
                q = first.real-c
                assert q >= 0
                assert abs((1+second)/2-c*first) <= q+TOLERANCE
                assert abs(second-first*first) >= mismatch_bound(first,c)-TOLERANCE
                checks += 1
    print(f"{checks} arbitrary finite spectra obey the robust moment inequality.")


if __name__ == "__main__":
    check_minima()
    check_probability_overlap()
    check_arbitrary_spectra()
