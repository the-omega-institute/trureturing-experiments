#!/usr/bin/env python3
"""Certify the paired-portal quartic and the signed finite threshold sum."""

from dataclasses import dataclass
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

# The sibling replay supplies the published full-tower gauge/top time tubes.
orbit = run_path(str(Path(__file__).with_name(
    "ch39-two-fixed-mass-higgs-weak-critical-quartic.py"
)))
Certificate, ball, box, require, theta_tail = (
    orbit[key] for key in ("Certificate", "ball", "box", "require", "flat_tail")
)
ANGLES, FIELDS, KK, MU0, STOP, TOP = (
    orbit[key] for key in ("ANGLES", "FIELDS", "KK", "MU0", "STOP", "TOP")
)
P_LOW, K_LOW, K_HIGH = "-.0043", ".0315", ".054"


@dataclass(frozen=True)
class Channel:
    field: int
    q: int
    weak_sign: int
    count: int
    paired: int


CHANNELS = tuple(
    Channel(field, q, sign, copies * color, (copies - copies % 2) * color)
    for field, ((q, weak, color), copies, _) in enumerate(FIELDS)
    for sign in ((-1, 1) if weak == 2 else (0,))
)


def interval(lower, upper):
    return lower.lower().union(upper.upper())


def nonnegative_square(value):
    lo, hi = value.abs_lower(), value.abs_upper()
    return interval(lo**2, hi**2)


def portal_source(channel, gy2, gw2):
    hypercharge = ball(channel.q) / 6
    if channel.weak_sign == 0:
        return 3 * nonnegative_square(hypercharge * gy2)
    # Complete the square to retain positivity for both weak components.
    weak = channel.weak_sign * gw2 / 2
    return (3 * nonnegative_square(hypercharge * gy2 + weak)
            + (ball(3) / 2) * nonnegative_square(gw2))


class PairedCertificate(Certificate):
    def __init__(self, top):
        super().__init__()
        self.initial[-1] = 2 * box(*top).log()
        self.loop = 2 * self.norm
        self.high_cells = []

    def cell(self, state, left, right, weak=False):
        end, coefficients = super().cell(state, left, right, weak)
        if not weak:
            # These are the gauge tubes whose first-exit bounds super().cell checked.
            pad = arb(0, ball(".025"))
            gy2 = (ball(3) / 5) * 2 * self.two_pi / (state[0] + pad)
            gw2 = 2 * self.two_pi / (state[1] + pad)
            self.high_cells.append((left, right, coefficients, gy2, gw2))
        return end, coefficients

    def hot_weights(self, left, right):
        lo, hi = (-2 * right).exp(), (-2 * left).exp()
        a = ball(KK // MU0)**2 * lo
        tail = theta_tail(ball(".99") * a)
        return tuple(
            interval((-hi * mass.upper()).exp(), (-lo * mass.lower()).exp() + tail)
            for mass in self.mass_sq
        )

    def threshold_bound(self):
        threshold_times = tuple(mass.log() / 2 for mass in self.mass_sq)
        require(all(0 < t < ball(STOP) for t in threshold_times),
                "all seven physical thresholds lie in the high segment")
        primary = arb(1).expint(1) / 2
        require(primary < ball(".11"), "zero-mode exposure E1(1)/2")
        gy2 = (ball(3) / 5) * 2 * self.two_pi / 10
        gw2 = 2 * self.two_pi / 10
        for channel in CHANNELS:
            a_r = ball(KK // MU0)**2 / self.mass_sq[channel.field]
            require(a_r > 10**12, "shifted threshold heat parameter")
            b = ball(".99") * a_r
            # Integrate theta_tail from a_r to infinity with dt = -da/(2a).
            exposure = primary + theta_tail(b) / (2 * b)
            require(exposure < ball(".111"), "whole pre-threshold heat exposure")

            hypercharge = abs(ball(channel.q)) / 6
            gauge_bound = 3 * (hypercharge * gy2)**2
            if channel.weak_sign:
                gauge_bound += (ball(9) / 4) * gw2**2 + 3 * hypercharge * gy2 * gw2
            require(gauge_bound < 6, "pre-threshold B < 6 from A_i > 10")
            require(gauge_bound * exposure / self.loop < -ball(P_LOW),
                    "coarse pre-threshold regeneration bound")
        return threshold_times

    def portal_flow(self, p, threshold_times):
        accumulated = [arb(0) for _ in CHANNELS]
        at_threshold = [arb(0) for _ in CHANNELS]
        coefficients = []
        paired_exposure = arb(0)
        for left, right, (h, b, c), gy2, gw2 in self.high_cells:
            weights = self.hot_weights(left, right)
            common_term = arb(0)
            paired_term = arb(0)
            for i, channel in enumerate(CHANNELS):
                weight = weights[channel.field]
                gauge_source = portal_source(channel, gy2, gw2)
                require(gauge_source > 0, "positive gauge source in each channel")
                # Wide exponential balls can include zero even though the exact heat trace is positive.
                source = weight * gauge_source / self.loop
                increment = h * source
                in_cell = accumulated[i] + interval(arb(0), increment)
                common_term += channel.count * weight * nonnegative_square(p + in_cell)
                paired_term += channel.paired * weight
                accumulated[i] += increment

                cutoff = threshold_times[channel.field]
                if cutoff.upper() > left.lower():
                    offset = cutoff - left
                    duration = interval(
                        max(arb(0), min(h.lower(), offset.lower())),
                        max(arb(0), min(h.upper(), offset.upper())),
                    )
                    at_threshold[i] += duration * source
            coefficients.append((h, b, c + common_term / self.loop, paired_term / self.loop))
            paired_exposure += h * paired_term / self.loop
        require(paired_exposure > 0, "strict dependence on k squared")
        require(all(0 < value < -ball(P_LOW) for value in at_threshold),
                "positive regeneration below its analytic upper bound")
        masses = tuple(MU0**2 * mass for mass in self.mass_sq)
        total = sum(ch.count * masses[ch.field] for ch in CHANNELS)
        p0 = -sum(ch.count * masses[ch.field] * value
                  for ch, value in zip(CHANNELS, at_threshold, strict=True)) / total
        return coefficients, p0

    def mass_precision(self):
        counted = sum(ch.count for ch in CHANNELS)
        paired = sum(ch.paired for ch in CHANNELS)
        body = sum(ch.count * FIELDS[ch.field][2]**2 for ch in CHANNELS)
        charge = sum(ch.count * ch.q**2 for ch in CHANNELS)
        require((counted, paired, body, charge) == (168, 156, 153 * 10**18, 1254),
                "multiplicities and exact mass-squared sum")

        def tolerance(angle):
            slope = (body + 2 * charge * (KK * ball(angle))**2) / self.loop
            return (ball(125)**2 / 2) / slope

        min_budget, max_budget = tolerance(ANGLES[1]), tolerance(ANGLES[0])
        require(ball("1.3828e-16") < min_budget <= max_budget < ball("1.3873e-16"),
                "absolute tolerance for the signed finite contribution")
        print("components", counted, "paired components", paired)
        print("absolute p tolerance", min_budget.str(15), max_budget.str(15))


def show(label, value):
    print(label, value.lower().str(16), value.upper().str(16))


def certify(certificate):
    weak, high = certificate.tubes(256)
    require(len(high) == len(certificate.high_cells), "complete portal time grid")
    lambda_tev = certificate.scalar(box(".125", ".128"), weak)
    thresholds = certificate.threshold_bound()
    coefficients, p0 = certificate.portal_flow(box(P_LOW, 0), thresholds)
    def terminal(k):
        return certificate.scalar(lambda_tev, (
            (h, b, c + paired * k**2) for h, b, c, paired in coefficients
        ))

    # The entire k interval has a finite solution on the same time mesh.
    return p0, terminal(box(K_LOW, K_HIGH)), terminal(ball(K_LOW)), terminal(ball(K_HIGH))


def main():
    ctx.prec, ctx.threads = 128, 1
    require(482963273787050 < MU0 * ball(STOP).exp() < 482963273787051,
            "fixed terminal scale in GeV")
    midpoint = sum(TOP) / 2
    lower = PairedCertificate((TOP[0], midpoint))
    lower.mass_precision()
    lower_bounds = certify(lower)
    upper_bounds = certify(PairedCertificate((midpoint, TOP[1])))
    p0, lambda_box, lambda_low, lambda_high = (
        left.union(right) for left, right in zip(lower_bounds, upper_bounds, strict=True)
    )
    show("p0", p0)
    require(ball(P_LOW) < ball("-.00007550") < p0 < ball("-.00007306") < 0,
            "mass-cancelling p lies in the tighter integrated interval")
    show("lambda star on full k box", lambda_box)
    require(ball("-.022") < lambda_box < ball(".020"), "finite full-box terminal enclosure")
    show("lambda star at k=.0315", lambda_low)
    show("lambda star at k=.054", lambda_high)
    require(lambda_low < ball("-.0007861"), "negative endpoint throughout the p box")
    require(lambda_high > ball(".0005241"), "positive endpoint throughout the p box")


if __name__ == "__main__":
    main()
