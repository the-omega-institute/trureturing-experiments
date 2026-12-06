"""Recompute the published redshift fit and the two-readout shell predictions."""
import csv
import hashlib
from math import erf, exp, hypot, isclose, log, sqrt
from pathlib import Path


def fit_clock_data():
    path = Path(__file__).with_name("Fig3.csv")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "a4384040d5678893b4df15ea0be2980661023305f5009de876179fab1dea632f")
    with path.open(newline="") as source:
        rows = list(csv.reader(source))
    assert rows[1] == ["cm", "1e-19", "1e-19", "", "1e-19/cm", "1e-19/cm"]
    rows = rows[2:]
    assert [int(row[3]) for row in rows] == list(range(1, 15))
    readings = [(float(row[4]), float(row[5])) for row in rows]
    weight = sum(1/error**2 for _, error in readings)
    mean = sum(y/error**2 for y, error in readings) / weight
    stat = 1/sqrt(weight)
    chi2 = sum(((y-mean)/error)**2 for y, error in readings)
    scaled_stat = stat * sqrt(chi2/(len(rows)-1))
    # Second analysis of the same data, conditional on a zero intercept.
    heights = [tuple(map(float, row[:3])) for row in rows if row[0]]
    info = sum((z/error)**2 for z, _, error in heights)
    slope = sum(z*y/error**2 for z, y, error in heights) / info
    assert (round(mean, 1), round(stat, 1), round(slope, 1)) == (-12.4, 0.7, -11.9)
    print(f"14 runs: {mean:.6f} +/- {stat:.6f} statistical; chi-square {chi2:.4f} / 13")
    print(f"Scatter-scaled statistical error: {scaled_stat:.6f}")
    print(f"Distance bins: {slope:.6f}; diagonal-only standard error {1/sqrt(info):.6f}")
    print(f"Residual vs -10.9, using reported systematic 2.5: {(mean+10.9)/hypot(scaled_stat, 2.5):.4f} sigma")


def round_trip(k, detector=8):
    radius = 2/(1-k*k)
    outer_leg = detector-radius + 2*log((detector-2)/(radius-2))
    return 2*sqrt(1-2/detector)*(outer_leg+radius/k)


def match_probability(times, pulse_width):
    return sum(exp(-(a-b)**2/(8*pulse_width**2)) for a in times for b in times)/len(times)**2


def check_radar():
    times = [round_trip(0.5+j/28) for j in range(8)]
    assert all(a > b for a, b in zip(times, times[1:]))
    lower, upper = 0.1, 2.0
    threshold = 11/32
    assert match_probability(times, lower) < threshold < match_probability(times, upper)
    for _ in range(60):
        mid = (lower+upper)/2
        if match_probability(times, mid) <= threshold:
            lower = mid
        else:
            upper = mid
    assert isclose(upper, 0.5867626716)
    print(f"Outer-observer returns: {times[0]:.6f} to {times[-1]:.6f} in GM/c^3")
    print(f"Joint witness threshold width: {upper:.8f} in GM/c^3")
    success = (1 + sum(erf((a-b)/(2*sqrt(2)*upper)) for a,b in zip(times,times[1:]))) / 8
    print(f"Timestamp guess success at threshold: {success:.8f}")
    for width in (0.1, 1.0):
        print(f"Width {width}: match sum {match_probability(times, width)+25/32:.8f}")


def double_shell_echo(annulus_mass, outer_radius, detector=8):
    lapse = sqrt(8/15)
    scale = sqrt((1-2/outer_radius)/(1-2*annulus_mass/outer_radius))
    inner = 2*annulus_mass/(1-(lapse/scale)**2)
    assert 2*annulus_mass < inner < outer_radius < detector
    # Products of the two local Schwarzschild square-root factors at each shell.
    assert sqrt(1-2*annulus_mass/inner) > 1/5
    assert sqrt((1-2/outer_radius)*(1-2*annulus_mass/outer_radius)) > 1/5
    def leg(mass, lower, upper):
        return upper-lower + 2*mass*log((upper-2*mass)/(lower-2*mass))
    time = 2*sqrt(1-2/detector)*(leg(1, outer_radius, detector)
                                + leg(annulus_mass, inner, outer_radius)/scale + inner/lapse)
    return inner, time


def check_two_interiors():
    _, target = double_shell_echo(0.5, 6)
    lower, upper = 5, 5.5
    assert double_shell_echo(0.25, lower)[1] > target > double_shell_echo(0.25, upper)[1]
    for _ in range(50):
        mid = (lower+upper)/2
        if double_shell_echo(0.25, mid)[1] > target:
            lower = mid
        else:
            upper = mid
    inner, echo = double_shell_echo(0.25, mid)
    assert isclose(echo, target, abs_tol=1e-12)
    assert isclose(double_shell_echo(0.25, mid, 12)[1], double_shell_echo(0.5, 6, 12)[1])
    print(f"Same central lapse and echo: (3,6) and ({inner:.8f},{mid:.8f}); echo {echo:.8f}")


if __name__ == "__main__":
    fit_clock_data()
    check_radar()
    check_two_interiors()
