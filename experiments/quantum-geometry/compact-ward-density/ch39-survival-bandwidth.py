"""Replay the sharp scalar two-hold error of finite-band survival amplitudes."""

from cmath import exp as cis_exp
from decimal import Decimal, localcontext
from math import atan, ceil, cos, exp, expm1, fsum, pi, sin
from pathlib import Path
from random import Random
from runpy import run_path


def minimize_error(alpha, b):
    """Both hold times use B=1, alpha=a/B and tau=b/B."""
    full = 2 * sin(b/2)**2
    half = 2 * sin(b/4)**2
    ratio = 1 / (4 * cos(b/4)**2)
    target_full = -expm1(-alpha*b)
    target_half = -expm1(-alpha*b/2)
    p = min(1, (target_full+target_half)/(full+half))
    error = max((target_half-ratio*target_full)/(1+ratio),
                target_full-full, target_half-half)
    return p, error


def survival(weights, frequencies, t):
    amplitudes = [weight*cis_exp(-1j*frequency*t)
                  for weight, frequency in zip(weights, frequencies)]
    return complex(fsum(z.real for z in amplitudes),
                   fsum(z.imag for z in amplitudes))


def error_at_holds(weights, frequencies, alpha, b):
    return max(abs(survival(weights, frequencies, t)-exp(-alpha*t))
               for t in (b/2, b))


def check_two_holds():
    rng = Random(39)
    branch_counts = [0, 0]
    spectra = 0
    tolerance = 3e-14
    for alpha in (0.0001, 0.01, 0.2, 1, 20, 100):
        for b in (0.00001, 0.01, 0.18, 0.9, 1.9, 3.1):
            p, error = minimize_error(alpha, b)
            branch_counts[p == 1] += 1
            weights = (p/2, 1-p, p/2)
            frequencies = (-1, 0, 1)
            assert error > 0
            assert abs(error_at_holds(weights, frequencies, alpha, b)-error) < tolerance
            for n in (1, 2, 3, 7, 16, 41):
                for _ in range(20):
                    raw_weights = [rng.random() for _ in range(n)]
                    normalizer = fsum(raw_weights)
                    weights = [weight/normalizer for weight in raw_weights]
                    frequencies = [rng.uniform(-1, 1) for _ in range(n)]
                    ratio = 1/(4*cos(b/4)**2)
                    loss_full = fsum(w*2*sin(b*x/2)**2
                                     for w, x in zip(weights, frequencies))
                    loss_half = fsum(w*2*sin(b*x/4)**2
                                     for w, x in zip(weights, frequencies))
                    assert loss_half <= ratio*loss_full + tolerance
                    assert error_at_holds(weights, frequencies, alpha, b) + tolerance >= error
                    spectra += 1
    assert min(branch_counts) > 0
    print(f"{branch_counts[0]} interior and {branch_counts[1]} saturated extremizers verified.")
    print(f"{spectra} arbitrary finite spectra satisfy the sharp bound.")


def leading_coefficient(b):
    value = cos(b/2)
    return b*value/(3+2*value)


def optimum_phase():
    lower, upper = 0.0, pi/2
    for _ in range(60):
        v = (lower+upper)/2
        if cos(v)*(3+2*cos(v)) > 3*v*sin(v):
            lower = v
        else:
            upper = v
    return lower+upper


def check_optimum():
    b_opt = optimum_phase()
    coefficient = leading_coefficient(b_opt)
    assert 1.92453 < b_opt < 1.92454
    assert 0.26553 < coefficient < 0.26554
    assert all(leading_coefficient(pi*k/1000) <= coefficient + 1e-14
               for k in range(1001))
    print(f"Small-rate optimal phase {b_opt:.12f}, coefficient {coefficient:.12f}.")
    print("a/B          optimal-phase E/(a/B)     grid maximum E/(a/B)")
    for alpha in (1e-2, 1e-3, 1e-4, 1e-5):
        error = minimize_error(alpha, b_opt)[1]
        grid_maximum = max(minimize_error(alpha, pi*k/1001)[1]
                           for k in range(1, 1001))
        assert abs(error/alpha-coefficient) < 2*alpha
        assert grid_maximum <= error + 2*alpha**2
        print(f"{alpha:<12g} {error/alpha:<25.12g} {grid_maximum/alpha:.12g}")


def check_cauchy():
    # Normalized bandwidth B=1. The physical horizon is one amplitude lifetime.
    # Exact CDF bin masses are used, with the discarded tail moved to zero.
    print("a/B          atoms      sampled max error      certified upper bound")
    for alpha in (0.2, 0.1, 0.05, 0.03):
        horizon = 1/alpha
        bins = ceil(horizon/alpha)
        width = 2/bins
        frequencies = [-1 + width*(k+0.5) for k in range(bins)]
        cdf = [atan((-1+width*k)/alpha)/pi for k in range(bins+1)]
        weights = [right-left for left, right in zip(cdf, cdf[1:])]
        tail = 2*atan(alpha)/pi
        weights.append(tail)
        frequencies.append(0)
        assert min(weights) >= 0 and abs(fsum(weights)-1) < 1e-13
        bound = 2*tail + width*horizon/2
        sample_error = max(abs(survival(weights, frequencies, horizon*k/100)
                               - exp(-k/100)) for k in range(101))
        assert sample_error <= bound + 1e-13
        b_opt = optimum_phase()
        assert b_opt <= horizon
        assert error_at_holds(weights, frequencies, alpha, b_opt) >= (
            minimize_error(alpha, b_opt)[1]-1e-13)
        print(f"{alpha:<12g} {bins+1:<10d} {sample_error:<22.12g} {bound:.12g}")


def check_radiation():
    root = Path(__file__).parent
    overlap = run_path(str(root / "ch39-collective-graviton-emission.py"))["overlap"]
    coefficient = leading_coefficient(optimum_phase())
    # Conditional scaling illustration at fixed Gamma_0/B.
    gamma_over_b = Decimal("0.01")
    print("y         tuned E/(Gamma_0/B*y^4)    odd E/(Gamma_0/B*y^2)")
    with localcontext() as context:
        context.prec = 100
        for y in map(Decimal, ("0.1", "0.05", "0.025", "0.0125")):
            overlap_near, overlap_far = overlap(y), overlap(2*y)
            split = (overlap_far**2+8*overlap_near**2).sqrt()
            # Rationalized smallest even damping eigenvalue, at exact tuning.
            tuned = 2*(1+overlap_far-2*overlap_near**2)/(2+overlap_far+split)
            odd = 1-overlap_far
            tuned_error = minimize_error(float(gamma_over_b*tuned/2), optimum_phase())[1]
            odd_error = minimize_error(float(gamma_over_b*odd/2), optimum_phase())[1]
            scaled_tuned = tuned_error / float(gamma_over_b*y**4)
            scaled_odd = odd_error / float(gamma_over_b*y**2)
            assert abs(scaled_tuned/(coefficient*10/1323)-1) < float(2*y**2)
            assert abs(scaled_odd/(coefficient*11/21)-1) < float(2*y**2)
            print(f"{str(y):<10} {scaled_tuned:<27.12g} {scaled_odd:.12g}")


if __name__ == "__main__":
    check_two_holds()
    check_optimum()
    check_cauchy()
    check_radiation()
