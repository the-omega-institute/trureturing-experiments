#!/usr/bin/env python3
"""Certify endpoint signs for a gauge-source and portal-square truncation."""

from dataclasses import dataclass
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tempfile import TemporaryDirectory

from flint import arb, ctx

PIN = "32a07d2270399ed20447eff0fbadfecd4c3d6b36"
REPLAY = Path("experiments/ch39-omega-research/replay")
ZERO_SOURCE = "ch39-two-fixed-mass-actual-zeros.py"
GAUGE_SOURCE = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
SCALAR_SOURCE = "ch39-periodic-scalars-zero-wilson-crossing.py"
ANGLE = ("0.00000009334", "0.00000009349")
TOP = ("0.8573", "0.8659")
GAUGE = ("0.467453", "0.63811", "1.0583")
LAMBDA_WEAK = ("0.125", "0.128")
WEAK_GEV = "173.34"
NORM_CEILING = "0.02408"
COMMON_POSITIVE = "0.0445"
STEP = Fraction(1, 512)
DECIMAL_SCALE = 10**12


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def load_sources(scratch):
    repo = Path(__file__).resolve().parents[len(REPLAY.parts)]
    for name in (ZERO_SOURCE, GAUGE_SOURCE, SCALAR_SOURCE):
        source = check_output(["git", "-C", repo, "show", f"{PIN}:{REPLAY / name}"])
        (scratch / name).write_bytes(source)
    return tuple(run_path(str(scratch / name))
                 for name in (ZERO_SOURCE, GAUGE_SOURCE, SCALAR_SOURCE))


def check_angles(zeros):
    covered = {}
    for n, _, _, _, limits, _ in zeros["ZEROS"]:
        lo, hi = map(ball, limits)
        sign = 1 if lo > 0 else -1
        reflected = ANGLE if sign == 1 else tuple("-" + value for value in reversed(ANGLE))
        left, right = map(ball, reflected)
        require(left < lo < hi < right, f"strict signed angle containment for ordinal {n}")
        covered[str(n)] = {"published_d_turns": limits, "signed_window_turns": reflected}
    require({int(n) for n in covered} == {1665780304, 2852211511}, "two published ordinals")
    return covered


def compile_sectors(gauge, fields, family):
    scalar = []
    for q, weak, color, copies, _ in fields:
        index, casimir = gauge["invariants"](q, weak, color)
        beta = tuple(Fraction(copies, 3)*entry for entry in index)
        matrix = tuple(tuple(copies*ti*(4*cj + (
            Fraction(2, 3)*gauge["ADJOINT"][i] if i == j else 0))
            for j, cj in enumerate(casimir)) for i, ti in enumerate(index))
        scalar.append((beta, matrix))

    return ((gauge["SM_BETA"], gauge["SM_MATRIX"]), *scalar,
            *(gauge["dirac_group"]((rep,)) for rep in family))


def time_steps(duration):
    step = ball(STEP)
    count = (duration/step).floor().unique_fmpz()
    require(count is not None and count >= 0, "number of complete time cells")
    for i in range(int(count)):
        yield i*step, step
    rest = duration - int(count)*step
    require(0 < rest < step, "positive final time cell")
    yield int(count)*step, rest


@dataclass(frozen=True)
class Cell:
    duration: arb
    linear: arb
    constant: arb
    # Each channel is a scalar representation/weak component, with spectator copies.
    channels: tuple = ()


class Background:
    def __init__(self, zeros, gauge, scalar_source):
        self.kk = zeros["KK"]
        self.mu0 = zeros["M0"]
        self.stop = ball(zeros["STOP"])
        self.fields = zeros["FIELDS"]
        family = tuple(field[:3] for field in self.fields[:5])
        self.dot = gauge["dot"]
        self.pi4 = 4*arb.pi()
        self.loop = self.pi4**2
        gauge_loop = self.loop/2
        self.initial = (*(self.pi4/ball(g)**2 for g in GAUGE), 2*box(*TOP).log())
        sectors = compile_sectors(gauge, self.fields, family)
        self.beta = tuple(tuple(2*ball(x)/self.pi4 for x in b) for b, _ in sectors)
        self.matrix = tuple(tuple(tuple(ball(x)/gauge_loop for x in row) for row in m)
                            for _, m in sectors)

        q_index, q_casimir = gauge["invariants"](1, 2, 3)
        u_index, u_casimir = gauge["invariants"](-4, 1, 3)
        gauge_top = tuple(q+2*u for q, u in zip(q_index, u_index, strict=True))
        top_gauge = tuple(3*(q+u) for q, u in zip(q_casimir, u_casimir, strict=True))
        require(gauge_top == (Fraction(17, 10), Fraction(3, 2), 2), "two-loop top column")
        require(top_gauge == (Fraction(17, 20), Fraction(9, 4), 8), "one-loop top row")
        self.gauge_top = tuple(ball(x)/(self.pi4*gauge_loop) for x in gauge_top)
        self.top_gauge = tuple(self.pi4*ball(x)/gauge_loop for x in top_gauge)
        self.top_self = ball("4.5")/gauge_loop

        angle = box(*ANGLE)
        require(0 < angle < ball(zeros["RADIUS"]), "full reflected window in source radius")
        require(482963273787050 < self.mu0*self.stop.exp() < 482963273787051,
                "fixed matching scale")
        self.mass_squared = tuple((arb(mass)/self.mu0)**2
                                  + 2*(q*(self.kk//self.mu0)*angle)**2
                                  for q, _, _, _, mass in self.fields)
        a = ((self.kk//self.mu0)*(-self.stop).exp())**2
        shift = max(abs(rep[0]) for rep in family)*arb(2).sqrt()*angle.upper()
        # Source certificate for the spin 0011 towers: s(0) > .12 and K(5) < 4.1.
        gap = ball("0.12").sqrt() - shift
        require(a > 1714 and gap > 0 and gap**2 > ball("0.11999"), "shifted Dirac gap")
        require(1 > shift and (1-shift)**2 > ball("0.99"), "shifted scalar spectrum")
        self.scalar_tail = scalar_source["flat_tail"](ball("0.99")*a)
        self.dirac_tail = ball("4.1")*(-ball("0.11999")*(a-5)).exp()
        require(self.scalar_tail < ball("4e-737") and self.dirac_tail < ball("3.3e-89"),
                "uniform heat tails")

    def heat_weights(self, span):
        # The zero momentum has exactly this weight. The rest is positive.
        inv_scale_squared = (-2*span).exp()
        scalar_weights = tuple(
            (-mass*inv_scale_squared).exp() + arb(0).union(self.scalar_tail.upper())
            for mass in self.mass_squared
        )
        dirac_weights = (arb(0).union(self.dirac_tail.upper()),)*5
        return (arb(1), *scalar_weights, *dirac_weights)

    def cell(self, state, time, duration, with_portals):
        span = time.union(time+duration)
        weights = self.heat_weights(span)
        pads = (ball("0.025"),)*3 + (ball("0.001"),)
        tube = tuple(value+arb(0, pad) for value, pad in zip(state, pads, strict=True))
        require(all(a > 0 for a in tube[:3]), f"positive gauge tube at {time}")
        inverse = tuple(1/a for a in tube[:3])
        top_squared = tube[3].exp()
        speed = tuple(
            self.gauge_top[i]*top_squared - sum(
                w*(b[i]+self.dot(m[i], inverse))
                for w, b, m in zip(weights, self.beta, self.matrix, strict=True))
            for i in range(3)
        ) + (self.top_self*top_squared-self.dot(self.top_gauge, inverse),)
        require(all(abs(duration*v) < pad for v, pad in zip(speed, pads, strict=True)),
                f"background first-exit bound at {time}")
        endpoint = tuple(x+duration*v for x, v in zip(state, speed, strict=True))

        g_y2 = ball(Fraction(3, 5))*self.pi4*inverse[0]
        g_22 = self.pi4*inverse[1]
        linear = (12*top_squared-9*g_22-3*g_y2)/self.loop
        constant = (ball("0.375")*(2*g_22**2+(g_22+g_y2)**2)-6*top_squared**2)/self.loop
        channels = []
        if with_portals:
            for (q, weak, color, copies, _), weight in zip(
                self.fields, weights[1:1+len(self.fields)], strict=True
            ):
                y = arb(q)/6
                hypercharge = 3*y**2*g_y2**2
                numerators = (hypercharge,)
                if weak == 2:
                    diagonal = hypercharge + ball("2.25")*g_22**2
                    mixed = 3*y*g_y2*g_22
                    numerators = (diagonal-mixed, diagonal+mixed)
                for numerator in numerators:
                    require(numerator > 0, f"positive gauge portal source at {time}")
                    channels.append((max(arb(0), weight.lower()), weight.upper(),
                                     numerator/self.loop, copies*color))

        return endpoint, Cell(abs(duration), linear, constant, tuple(channels))

    def build(self):
        weak = []
        state = self.initial
        weak_span = (arb(self.mu0)/ball(WEAK_GEV)).log()
        for time, duration in time_steps(weak_span):
            state, cell = self.cell(state, -time, -duration, with_portals=False)
            weak.append(cell)

        high = []
        state = self.initial
        for time, duration in time_steps(self.stop):
            state, cell = self.cell(state, time, duration, with_portals=True)
            high.append(cell)
        return weak[::-1], high


def quartic_step(value, cell, quadratic, force):
    pad = ball("0.0003")
    tube = value+arb(0, pad)
    speed = (quadratic*tube+cell.linear)*tube + cell.constant+force
    motion = cell.duration*speed
    require(abs(motion) < pad, "quartic first-exit bound")
    return value+motion


def weak_boundary(cells, quadratic):
    low, high = map(ball, LAMBDA_WEAK)
    for cell in cells:
        low = quartic_step(low.lower(), cell, quadratic, 0).lower()
        high = quartic_step(high.upper(), cell, quadratic, 0).upper()
    return low, high


def quartic_comparisons(cells, low, high, loop):
    """Propagate the zero, common-positive lower, and two signed-vector upper comparisons."""
    positive = ball(COMMON_POSITIVE)
    small = ball(NORM_CEILING)
    quadratic = 24/loop
    zero_lower = positive_lower = low
    small_upper = large_upper = high
    accumulated_low = [arb(0)]*len(cells[0].channels)
    accumulated_high = accumulated_low[:]
    for cell in cells:
        lower = upper_small = upper_large = arb(0)
        for i, (w_lo, w_hi, beta, multiplicity) in enumerate(cell.channels):
            # Lower: left end of cell, common positive initial portal only.
            lower += multiplicity*w_lo*(positive+accumulated_low[i])**2
            accumulated_low[i] = (accumulated_low[i] + cell.duration*w_lo*beta).lower()

            # Upper: right end of cell and |bare_i + increment_i| <= norm + increment_i.
            accumulated_high[i] = (accumulated_high[i] + cell.duration*w_hi*beta).upper()
            upper_small += multiplicity*w_hi*(small+accumulated_high[i])**2
            upper_large += multiplicity*w_hi*(positive+accumulated_high[i])**2

        zero_lower = quartic_step(zero_lower, cell, quadratic, 0).lower()
        positive_lower = quartic_step(positive_lower, cell, quadratic, (lower/loop).lower()).lower()
        small_upper = quartic_step(small_upper, cell, quadratic, (upper_small/loop).upper()).upper()
        large_upper = quartic_step(large_upper, cell, quadratic, (upper_large/loop).upper()).upper()
    return zero_lower, positive_lower, small_upper, large_upper


def outward(value):
    ticks = DECIMAL_SCALE*value
    return [int(ticks.lower().floor().unique_fmpz()), int(ticks.upper().ceil().unique_fmpz())]


def main():
    ctx.prec, ctx.threads = 128, 1
    with TemporaryDirectory(prefix="ch39-portal-sources-") as directory:
        zeros, gauge, scalar_source = load_sources(Path(directory))
    angles = check_angles(zeros)
    flow = Background(zeros, gauge, scalar_source)
    weak, high = flow.build()
    low, upper = weak_boundary(weak, 24/flow.loop)
    l_zero, l_positive, u_small, u_large = quartic_comparisons(high, low, upper, flow.loop)
    require(u_small < 0 < l_positive,
            f"strict opposite comparison signs: small upper {u_small}, positive lower {l_positive}")
    record = {
        "source_commit": PIN,
        "angle_windows": angles,
        "matching_log_scale": zeros["STOP"],
        "mu_weak_GeV": WEAK_GEV,
        "yt_1TeV": TOP,
        "lambda_weak": LAMBDA_WEAK,
        "max_log_step": str(STEP),
        "cells": {"below_1TeV": len(weak), "above_1TeV": len(high)},
        "scalar_channels": len(high[0].channels),
        "complex_scalar_multiplicity": sum(channel[-1] for channel in high[0].channels),
        "lambda_1TeV_e12": [outward(low)[0], outward(upper)[1]],
        "lambda_star_universal_lower_e12": outward(l_zero)[0],
        "signed_bare_norm_ceiling": NORM_CEILING,
        "lambda_star_at_signed_norm_ceiling_upper_e12": outward(u_small)[1],
        "common_positive_bare": COMMON_POSITIVE,
        "lambda_star_at_common_positive_e12": [outward(l_positive)[0], outward(u_large)[1]],
    }
    print(json.dumps(record, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
