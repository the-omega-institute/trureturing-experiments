#!/usr/bin/env python3
"""Certify the separation of two zeta-zero spectra by three Regge readouts."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly, ctx, fmpz_poly

GEOMETRY = "ch39-two-fixed-actual-zeros-regge-crossover.py"
GEOMETRY_SHA256 = "ddda57eb443625c4753dac49378f1b6ea9b3af779345111d35f9e6bd63f2b846"
MIN_SEPARATION = "2.13e-17"
# On each closed interval, certify the indicated sign and strict lower bound.
# A factor of 2 in s corresponds to multiplying a by sqrt(2).
COVER = (
    ("1e-5", "0.0843", 24, 1, -1, MIN_SEPARATION),
    ("0.0843", "0.0860", 28, 2, 1, "1.68e-7"),
    ("0.0860", "0.2582", 24, 1, 1, MIN_SEPARATION),
    ("0.2582", "0.2618", 28, 2, -1, "8.92e-9"),
    ("0.2618", "10", 24, 1, -1, MIN_SEPARATION),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    return arb(value.numerator) / value.denominator


class Probe:
    def __init__(self, size, geometry, components, kk_ratio):
        p, r, w = geometry(size)
        difference = p - r
        coefficient = {24: 42, 28: 36}[size]
        x = fmpz_poly([0, 1])
        require(p.leading_coefficient() == r.leading_coefficient() == 1
                and difference.degree() == r.degree() - 6
                and difference.leading_coefficient() == coefficient,
                f"{size}-cell tail polynomial degree and leading coefficients")
        require(all(c >= 0 for c in (coefficient * r - x**6 * difference).coeffs()),
                f"{size}-cell coefficientwise tail bound")
        denominator = p * r
        slope = w.derivative() * denominator - w * denominator.derivative()
        curvature = slope.derivative() * denominator - 2 * slope * denominator.derivative()
        self.numerator = arb_poly(w)
        self.denominator = arb_poly(denominator)
        self.curvature = arb_poly(curvature)
        # The shifted infinity-norm shell sum is at most 90.
        self.tail_constant = components * coefficient * 90 / (
            arb("0.999999")**12 * kk_ratio**12
        )

    def mean_enclosures(self, scale, rho, delta_b, fields):
        """Enclose N times the mean of -f' over the two mode arguments."""
        for energy1, energy2, charge_squared, components in fields:
            x1 = scale * energy1
            increment = scale * delta_b * (charge_squared - rho * energy2)
            midpoint = x1 + increment / 2
            span = x1.union(x1 + increment)
            denominator = self.denominator(span)
            if not denominator > 0:
                yield arb('nan'), energy2, charge_squared
                continue
            midpoint_value = self.numerator(midpoint) / self.denominator(midpoint)
            # Taylor's linear term integrates to zero around the midpoint.
            curvature = self.curvature(span) / denominator**3
            error = abs(curvature) * increment**2 / 24
            mean = midpoint_value + arb(0, error.upper())
            yield components * mean, energy2, charge_squared

    def tail_error(self, first_scale, second_scale):
        """Enclose the signed difference of the two nonzero-momentum sums."""
        tail = self.tail_constant * (first_scale**-6 + second_scale**-6)
        return arb(0, tail.upper())


class ScaleMatch:
    def __init__(self, first_angle_squared, second_angle_squared, layers, probe):
        self.delta_b = second_angle_squared - first_angle_squared
        self.fields = tuple(
            (mass_squared + q2 * first_angle_squared,
             mass_squared + q2 * second_angle_squared, q2, components)
            for q2, components, mass_squared in layers
        )
        self.probe = probe
        self.low, self.high, self.center = map(arb, ("0.11", "0.16", "0.13"))
        self.trial_ratio = self.low.union(self.high)
        require(0 < self.delta_b and self.second_scale(arb(1), self.trial_ratio) > 0,
                "ordered B inputs and positive trial scales")

    def second_scale(self, s, rho):
        return s * (1 - rho * self.delta_b)

    def enclose_ratio(self, s):
        """First prove opposite endpoint signs, then enclose every match."""
        rho = self.trial_ratio
        for step in range(4):
            second = self.second_scale(s, rho)
            denominator = arb(0)
            numerator = arb(0)
            for weight, energy2, charge_squared in self.probe.mean_enclosures(
                s, rho, self.delta_b, self.fields
            ):
                denominator += weight * energy2
                numerator += weight * (charge_squared - self.center * energy2)
            if not denominator > 0:
                return None
            error = self.probe.tail_error(s, second) / (s * self.delta_b)
            updated = self.center + (numerator - error) / denominator
            # The full 28-cell difference equals s*delta_b*denominator*(rho-updated).
            if step == 0 and not self.low < updated < self.high:
                return None
            rho = rho.intersection(updated)
        return rho

    def difference(self, s, rho, probe):
        second = self.second_scale(s, rho)
        principal = sum(
            weight * (rho * energy2 - charge_squared)
            for weight, energy2, charge_squared in probe.mean_enclosures(
                s, rho, self.delta_b, self.fields
            )
        )
        return s * self.delta_b * principal + probe.tail_error(s, second)


def certify_interval(left, right, probe, factor, sign, floor, match):
    threshold = arb(floor)
    pending = [(Fraction(left), Fraction(right), 0)]
    cells, max_depth, minimum = 0, 0, None
    while pending:
        lo, hi, depth = pending.pop()
        s = ball(lo).union(ball(hi))
        rho = match.enclose_ratio(s)
        if rho is not None:
            signed = sign * match.difference(factor * s, rho, probe)
            if signed > threshold:
                bound = signed.lower()
                minimum = bound if minimum is None else min(minimum, bound)
                cells += 1
                max_depth = max(max_depth, depth)
                continue
        require(depth < 26, f"undecided cell [{lo}, {hi}] in [{left}, {right}]")
        midpoint = (lo + hi) / 2
        pending.extend(((lo, midpoint, depth + 1), (midpoint, hi, depth + 1)))
    return cells, max_depth, minimum


def main():
    ctx.prec, ctx.threads = 192, 1
    source = Path(__file__).resolve().with_name(GEOMETRY)
    require(sha256(source.read_bytes()).hexdigest() == GEOMETRY_SHA256,
            "unexpected geometry and arithmetic input source")
    geometry = run_path(str(source))
    layers = geometry["LAYERS"]
    require(tuple(row[1] for row in layers) == (60, 27, 27, 30, 9, 12, 3),
            "all seven scalar entries")
    components = sum(row[1] for row in layers)
    require(components == 168, "complex scalar multiplicity")
    kk_ratio = Fraction(geometry["M_KK_GEV"], geometry["M_STAR_GEV"])
    require(kk_ratio == 2 * 10**7, "dimensionless KK scale")
    b1, b2 = geometry["angle_inputs"]()
    max_charge_squared = max(q2 for q2, _, _ in layers)
    require(max_charge_squared * b2 < 2 * (ball(kk_ratio) * arb("1e-6"))**2,
            "all periodic momentum shifts have |qd| < 1e-6")
    probes = {
        size: Probe(size, geometry["reduced_polynomials"], components, ball(kk_ratio))
        for size in (24, 28)
    }
    match = ScaleMatch(b1, b2, layers, probes[28])
    print(f"B1={b1.str(24)}, B2={b2.str(24)}, delta B={match.delta_b.str(20)}")
    require(Fraction(COVER[0][0]) == Fraction("1e-5") and Fraction(COVER[-1][1]) == 10
            and all(Fraction(a[1]) == Fraction(b[0]) for a, b in zip(COVER, COVER[1:])),
            "adjacent closed intervals cover the stated scale window")
    for left, right, size, factor, sign, floor in COVER:
        cells, max_depth, minimum = certify_interval(
            left, right, probes[size], factor, sign, floor, match
        )
        print(f"[{left},{right}]: sign {sign:+d}, {size}-cell at {factor}*s, "
              f"{cells} cells, depth {max_depth}, certified > {floor} "
              f"(computed lower endpoint {minimum.str(12)})", flush=True)
    print(f"All 168 complex scalar towers: max(|Delta24|,|Delta28 at 2*s|) > {MIN_SEPARATION}")


if __name__ == "__main__":
    main()
