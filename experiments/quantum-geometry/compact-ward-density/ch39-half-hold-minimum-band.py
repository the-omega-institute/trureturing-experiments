"""Replay the minimum band for exact half-hold survival probabilities."""

from math import acos, cos, fsum, pi, sin, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

survival = run_path(str(Path(__file__).with_name("ch39-survival-bandwidth.py")))["survival"]
TRANSITION = 1/3
TOLERANCE = 8e-15


def two_edge_spectrum(r):
    band = 2*acos(sqrt(1+r)/2)
    imbalance = sqrt((3*r-1)/(3-r))
    # The smaller weight is rationalized near r = 1.
    small_weight = 2*(1-r)/((3-r)*(1+imbalance))
    return band, (small_weight, 1-small_weight), (-band/2, band/2)


def three_slot_spectrum(r):
    root = sqrt(r)
    edge_cosine = (2*root+r-1)/(2*(1-root))
    band = 2*acos(edge_cosine)
    occupied_edges = (1-root)/(1-edge_cosine)
    return band, (occupied_edges/2, 1-occupied_edges, occupied_edges/2), (-band/2, 0, band/2)


def check_minima():
    print("r          joint b        full-only b    half-only b    narrow-band rejection gap")
    for r in (1e-8, 0.04, 0.16, 0.25, TRANSITION, 0.4, 0.8, 1-1e-8):
        band, weights, phases = (two_edge_spectrum(r) if r >= TRANSITION
                                 else three_slot_spectrum(r))
        assert min(weights) >= -TOLERANCE and abs(fsum(weights)-1) < TOLERANCE
        assert max(map(abs, phases)) == band/2
        half = survival(weights, phases, 1)
        full = survival(weights, phases, 2)
        assert abs(abs(half)**2-r) < TOLERANCE
        assert abs(abs(full)**2-r*r) < TOLERANCE
        if r < TRANSITION:
            assert abs(half-sqrt(r)) < TOLERANCE and abs(full+r) < TOLERANCE

        smaller_band = band-1e-4
        edge_cosine = cos(smaller_band/2)
        if r >= TRANSITION:
            impossible_gap = (1-r)*(4*edge_cosine**2-(1+r))
        else:
            impossible_gap = 2*(1-sqrt(r))*edge_cosine-(2*sqrt(r)+r-1)
        assert impossible_gap > 0

        full_only = acos(r)
        half_only = 2*acos(sqrt(r))
        assert half_only > full_only > 0
        if r == TRANSITION:
            assert abs(band-half_only) < TOLERANCE
        else:
            assert band > half_only
        assert abs(abs(survival((0.5, 0.5), (-full_only, full_only), 1))**2-r*r) < TOLERANCE
        assert abs(abs(survival((0.5, 0.5), (-half_only/2, half_only/2), 1))**2-r) < TOLERANCE
        if r < 3-2*sqrt(2):
            assert band > pi
        print(f"{r:<10.8g} {band:<14.9g} {full_only:<14.9g} {half_only:<14.9g} {impossible_gap:.9g}")

    left_band, left_weights, _ = three_slot_spectrum(TRANSITION)
    right_band, right_weights, _ = two_edge_spectrum(TRANSITION)
    assert abs(left_band-right_band) < TOLERANCE
    assert abs(left_weights[1]) < TOLERANCE
    assert all(abs(weight-0.5) < TOLERANCE for weight in (*left_weights[::2], *right_weights))
    low_band, low_weights, _ = three_slot_spectrum(0)
    assert abs(low_band-4*pi/3) < TOLERANCE
    assert all(abs(weight-TRANSITION) < TOLERANCE for weight in low_weights)
    high_band, high_weights, _ = two_edge_spectrum(1)
    assert abs(high_band-pi/2) < TOLERANCE and high_weights == (0, 1)
    assert survival((1,), (0,), 1) == survival((1,), (0,), 2) == 1
    print("Both branches agree at r=1/3. The endpoints give 4π/3 and the π/2 one-sided limit.")


def check_inequalities():
    rng = Random(3908)
    checks = 0
    for band in (0.05, 1, pi/2, 2.5, pi, 3.7, 4*pi/3, 6.2):
        edge_cosine = cos(band/2)
        for size in (1, 2, 3, 7, 19):
            for _ in range(20):
                raw = [rng.random() for _ in range(size)]
                total = fsum(raw)
                weights = [value/total for value in raw]
                phases = [rng.uniform(-band/2, band/2) for _ in raw]
                half = survival(weights, phases, 1)
                full = survival(weights, phases, 2)
                secant = 2*(1+edge_cosine)*half.real-1-2*edge_cosine
                assert full.real <= secant+TOLERANCE
                if band <= pi:
                    half_loss = fsum(wi*wj*2*sin((ti-tj)/2)**2
                                     for wi,ti in zip(weights,phases)
                                     for wj,tj in zip(weights,phases))
                    full_loss = fsum(wi*wj*2*sin(ti-tj)**2
                                     for wi,ti in zip(weights,phases)
                                     for wj,tj in zip(weights,phases))
                    assert abs(half_loss-(1-abs(half)**2)) < TOLERANCE
                    assert abs(full_loss-(1-abs(full)**2)) < TOLERANCE
                    assert 4*edge_cosine**2*half_loss <= full_loss+TOLERANCE
                checks += 1
    print(f"{checks} finite spectra satisfy the applicable lower-bound inequalities.")


if __name__ == "__main__":
    check_minima()
    check_inequalities()
