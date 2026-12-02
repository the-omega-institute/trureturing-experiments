#!/usr/bin/env python3
"""Replay general flat-character bounds and the periodic-Higgs comparison."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
HEAT = "ch39-coherent-heat-bound-full-higgs-no-positive-light-crossing"
FULL = "ch39-adjacent-fixed-scale-full-higgs-tower-crossing"
YUKAWA = "ch39-half-turn-gauge-crossing-real-flavor-yukawas"
SOURCES = {
    f"{HEAT}.md": "0ad0f7597cc62e1f3b71d1cb6eacaebf272687a77dda8b753718bb70a40c99f5",
    f"{HEAT}.py": "6ba28228bb5275ad25ebee33fb080aeba15c17878d3283f36df9791bf4e52636",
    f"{FULL}.md": "75c502b98805a0ad741e3f8da5f6686da98a9ff58fa462e01a34f6457b348df5",
    f"{FULL}.py": "9a86ed881a865b56dd03b418c85da48eff50d190e125569e74db9aee452b0eaf",
    f"{YUKAWA}.md": "91dd5800882b3e95fbfd1a24a12b8757d87b7215e4519c410b097476a4d93ca4",
    f"{YUKAWA}.py": "ce2c4a2dde5633f3724d234f74a432c1da561576abff4b1f9fe3f7759eb745d1",
}


def check_projected_budget(heat, full):
    dot = full["dot"]
    coefficient = full["field_coefficients"]
    fields = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
    fermions = tuple(coefficient(*field, F(4, 3)) for field in fields)
    higgs = coefficient(3, 1, 2, F(1, 3))
    projection = (F(2, 3), F(-6, 5), F(8, 15))
    assert sum(projection) == 0 and dot(projection, higgs) == -F(2, 15)
    assert tuple(dot(projection, field) for field in fermions) == tuple(
        F(x, 15) for x in (-24, 16, 8, -8, 8)
    )
    quarks = tuple(map(sum, zip(*fermions[:3], strict=True)))
    leptons = tuple(map(sum, zip(*fermions[3:], strict=True)))
    assert quarks == (F(22, 15), 2, F(8, 3))
    assert leptons == (F(6, 5), F(2, 3), 0)
    assert dot(projection, quarks) == dot(projection, leptons) == 0
    assert quarks[0] != quarks[1]

    flat = run_path(str(HERE / f"{heat['FLAT']}.py"))
    pi_lo = flat["PI_LO"]
    scale_min = F("0.3968") * 10**13
    # The scalar and the finite-SM derivative estimates use these strict bounds.
    assert F(2310) / scale_min < F(1, 10**9)
    assert (arb(5) / 4).exp() < arb(7) / 2
    assert F("0.639")**2 > F(20, 49)
    derivative = F("0.002557")
    assert 4 * F("0.639") / full["MU0"] + F(9*2900 + 401) / scale_min < derivative

    def projection_upper(higgs_mass, lipschitz):
        return F("-2.92990") + (
            F(2, 15)*F("43.54") + F(32, 15)*higgs_mass*lipschitz
        ) / (2*pi_lo)

    assert projection_upper(130, F("0.002667")) < -F("1.573") * F(6, 5)
    assert projection_upper(2200, F("0.002667")) < 0
    assert projection_upper(130, derivative) < -F("1.5775") * F(6, 5)
    assert projection_upper(2310, derivative) < -F("0.00045")
    print("All compatible twists: Lipschitz < 0.002557/GeV, spread > 1.5775 at h <= 130 GeV.")
    print("Any positive crossing with parallel Yukawa evaluations requires h > 2310 GeV.")


def dual_norm_squared(momentum):
    return sum(x*x for x in momentum) + sum(momentum)**2


def check_half_periods():
    zero = (0, 0, 0, 0)
    half_turn = (0, 0, 1, 1)
    minima = {}
    mismatches = {}
    for sign in product((0, 1), repeat=4):
        total_bits = tuple((start + extra) % 2 for start, extra in zip(half_turn, sign))
        shift = tuple(F(bit, 2) for bit in total_bits)
        norms = [
            dual_norm_squared(tuple(n + x for n, x in zip(momentum, shift)))
            for momentum in product((-1, 0, 1), repeat=4)
        ]
        k = sum(total_bits)
        assert min(norms) == F(k + k % 2, 4)
        degeneracy = (1 + k % 2) * comb(k, k // 2)
        assert norms.count(min(norms)) == degeneracy
        minima[k] = (min(norms), degeneracy)
        # The original odd and even fermion characters sum to the half turn.
        mismatch = tuple((a + b) % 2 for a, b in zip(half_turn, total_bits))
        assert mismatch == sign
        mismatches[sign] = mismatch
        assert (min(norms) == 0) == (sign == half_turn)
    assert mismatches[zero] == zero and mismatches[half_turn] == half_turn
    assert minima == {
        0: (0, 1), 1: (F(1, 2), 2), 2: (F(1, 2), 2), 3: (1, 6), 4: (1, 6)
    }
    shell = [
        n for n in product((-1, 0, 1), repeat=4) if dual_norm_squared(n) == 2
    ]
    assert len(shell) == 20
    assert all(dual_norm_squared(n) % 2 == 0 for n in product((-1, 0, 1), repeat=4))
    print("16 scalar signs: (lowest square, multiplicity) by bit count = (0,1),(1/2,2),(1/2,2),(1,6),(1,6).")
    print("Only the extra 0011 sign cancels the geometric Higgs mass; all three old vertices then have mismatch 0011.")
    return len(shell)


def entire_ein(x):
    """Enclose integral from 0 to x of (1-exp(-t))/t for 0 <= x < 1."""
    assert x >= 0 and x < 1
    terms = [(-1)**(k+1) * x**k / (k*factorial(k)) for k in range(1, 15)]
    lower = sum(terms)
    return lower.union(lower + x**15 / (15*factorial(15)))


def check_countermodel(full, shell_count, mass, corners, limits):
    ball, hull, enclose = (full[name] for name in ("ball", "hull", "enclose"))
    two_pi = 2 * arb.pi()
    upper_time = full["UPPER_TIME"]
    assert full["integer_theta_bound"](1)**4 < 25
    mass_square = ball(F(mass, full["MKK"])**2)
    log0, contrast0, common0 = map(hull, zip(*(
        full["unshifted_values"](g, 67, ball(F(23, 6)), two_pi) for g in corners
    ), strict=True))

    def scalar_excess(time):
        first_shell = 2 + mass_square
        time_lo, time_hi = time.lower(), time.upper()
        first_lower = (time_hi*first_shell).expint(1)
        first_upper = (time_lo*first_shell).expint(1)
        # E1(b*s) < exp(-4000) for the whole first shell. All other
        # nonzero shells start at square 4 plus the bare shift.
        assert upper_time*first_shell > 4000
        light_lo = light_hi = arb(0)
        if mass:
            ein_b = entire_ein(upper_time*mass_square)
            light_lo = (entire_ein(time_lo*mass_square) - ein_b)/2
            light_hi = (entire_ein(time_hi*mass_square) - ein_b)/2
        lower = light_lo + (shell_count//2)*(first_lower - arb(-4000).exp())
        upper = light_hi + (shell_count//2)*first_upper + full["trace_tail"](
            time_lo, 4 + mass_square, ball(F(25, 2))
        )
        return lower, upper

    shift_lo, shift_hi = map(ball, limits["shift"])
    time_at_lo = upper_time * (-2*(log0 + shift_lo)).exp()
    time_at_hi = upper_time * (-2*(log0 + shift_hi)).exp()
    assert 67*shift_lo + scalar_excess(time_at_lo)[1] < 0
    assert 67*shift_hi + scalar_excess(time_at_hi)[0] > 0
    shift = shift_lo.union(shift_hi)
    log_scale = log0 + shift
    scale = full["MU0"] * log_scale.exp()
    time = upper_time * (-2*log_scale).exp()
    print(limits["label"])
    print(f"ln(mu/mu_SM) at fixed KK in ({limits['shift'][0]}, {limits['shift'][1]})")
    enclose("mu [GeV]", scale, *limits["scale"])
    enclose("a", time, *limits["time"])
    if limits.get("scalar"):
        lower, upper = scalar_excess(time)
        enclose("W_H - ln(mu/mu0)", lower.union(upper), *limits["scalar"])

    # Use the exact root identity Delta = -67*(log_scale-log0).
    delta = -67*shift
    contrast = contrast0 - ball(F(11, 134))*delta
    enclose("required W_o-W_e", contrast, *limits["contrast"])
    min_time = ball(limits["time"][0])
    below = full["trace_tail"](min_time, ball(F(3, 40)), 50)
    above_error = full["trace_tail"](min_time, ball(F(1, 2)), 50)
    even = full["trace_tail"](min_time, ball(F(1, 25)), 50)
    assert below < contrast < 4*log_scale - above_error
    assert even < arb("1e-12")
    common = common0 + (delta/201 - ball(F(8, 3))*arb(0).union(even))/two_pi
    enclose("common inverse coupling", common, *limits["common"])
    print("All exceptional phases have strict signs; any interpolated crossing is stable.")


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag")
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    heat, full, yukawa = (run_path(str(HERE / f"{name}.py")) for name in (HEAT, FULL, YUKAWA))
    heat["main"]()
    full["main"]()
    yukawa["check_roles_and_waves"]()
    ctx.prec = 3600
    ctx.threads = 1
    check_projected_budget(heat, full)
    shell_count = check_half_periods()
    center = full["CENTER"]
    corners = [
        tuple(g + sign*radius for g, sign, radius in zip(center, signs, full["RADIUS"]))
        for signs in product((-1, 1), repeat=3)
    ]
    check_countermodel(full, shell_count, 0, [center], {
        "label": "Periodic tower, zero bare mass, central inputs",
        "shift": ("-6.8e-779", "-6.4e-779"),
        "scale": ("669943233741440", "669943233741441"), "time": ("891.21", "891.23"),
        "scalar": ("4.3e-777", "4.6e-777"), "contrast": ("14.27147027", "14.27147028"),
        "common": ("38.52851969", "38.52851970"),
    })
    check_countermodel(full, shell_count, 125, [center], {
        "label": "Periodic tower, fixed +125^2 GeV^2 shift, central inputs",
        "shift": ("0.0001160", "0.0001163"),
        "scale": ("6.70020e14", "6.70022e14"), "time": ("891.00", "891.03"),
        "scalar": ("-0.007783", "-0.007781"), "contrast": ("14.2720", "14.2722"),
        "common": ("38.52851", "38.52853"),
    })
    for mass, shifts in (
        (0, ("-1e-300", "0")),
        (125, ("0.0001160", "0.0001163")),
    ):
        check_countermodel(full, shell_count, mass, corners, {
            "label": f"Periodic tower, bare mass {mass} GeV, full marginal input box",
            "shift": shifts,
            "scale": ("6.36e14", "7.07e14"), "time": ("800", "990"),
            "contrast": ("14.08", "14.46"), "common": ("38.47", "38.59"),
        })
    print("General flat twists and periodic scalar tower replay passed.")


if __name__ == "__main__":
    main()
