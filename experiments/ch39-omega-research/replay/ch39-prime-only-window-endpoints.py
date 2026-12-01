"""Certify the twelve physical-window endpoint counts from finite prime phases."""

from argparse import ArgumentParser
from collections import Counter
from math import comb, factorial, isqrt
import json

from flint import __FLINT_VERSION__, __version__, acb, acb_poly, arb, ctx, fmpq


# Dyadic brackets in dd65d398, in increasing height order.
HEIGHTS = (
    ("58850-2^-20", 58850 * 2**20 - 1, 2**20),
    ("58850+2^-20", 58850 * 2**20 + 1, 2**20),
    ("e1-", 7898843997425, 2**27),
    ("e1+", 7898843997937, 2**27),
    ("e2-", 15797746643271, 2**28),
    ("e2+", 15797746643783, 2**28),
    ("e3-", 31595677209597, 2**29),
    ("e3+", 31595677211645, 2**29),
    ("e4-", 63191588501641, 2**30),
    ("e4+", 63191588501769, 2**30),
    ("58854-2^-20", 58854 * 2**20 - 1, 2**20),
    ("58854+2^-20", 58854 * 2**20 + 1, 2**20),
)


def smallest_prime_factors(limit):
    factors = list(range(limit + 1))
    for prime in range(2, isqrt(limit) + 1):
        if factors[prime] == prime:
            for multiple in range(prime * prime, limit + 1, prime):
                if factors[multiple] == multiple:
                    factors[multiple] = prime
    return factors


def bernoulli_coefficients(order):
    # Solve the defining binomial recurrence over the rationals.
    numbers = [fmpq(1)]
    for n in range(1, 2 * order + 1):
        numbers.append(-sum(comb(n + 1, j) * numbers[j] for j in range(n)) / (n + 1))
    return [arb(numbers[n] / factorial(n)) for n in range(2, 2 * order + 1, 2)]


def necessary_integer(value, label):
    integer = value.unique_fmpz()
    if integer is None or not abs(value - int(integer)) < arb(1) / 2:
        raise ArithmeticError(f"{label}: integer not isolated in {value}")
    return int(integer)


class EulerMaclaurin:
    def __init__(self, cutoff, order, degree):
        self.cutoff = cutoff
        self.order = order
        self.degree = degree
        self.pi = arb.pi()
        self.center = arb(5) / 4
        self.factors = smallest_prime_factors(cutoff)
        self.logs = [arb(0)] * (cutoff + 1)
        self.primes = []
        for n in range(2, cutoff + 1):
            prime = self.factors[n]
            if prime == n:
                self.logs[n] = arb(n).log()
                self.primes.append(n)
            else:
                self.logs[n] = self.logs[prime] + self.logs[n // prime]
        self.weights = [(-self.center * log).exp() for log in self.logs]
        self.bernoulli = bernoulli_coefficients(order)
        self.scaling = [arb(1) / factorial(j) for j in range(degree + 1)]
        self.sqrt_cutoff = arb(cutoff).sqrt()
        self.taylor_bound = (
            2 * self.sqrt_cutoff * (3 * self.logs[cutoff] / 4)**(degree + 1)
            / factorial(degree + 1)
        )

    def phases(self, height):
        phases = [acb(1)] * (self.cutoff + 1)
        for n in range(2, self.cutoff + 1):
            prime = self.factors[n]
            if prime == n:
                sine, cosine = (-height * self.logs[n]).sin_cos()
                phases[n] = acb(cosine, sine)
            else:
                phases[n] = phases[prime] * phases[n // prime]
        return phases

    def horizontal(self, height):
        phases = self.phases(height)
        # The term n=1 contributes only to the constant coefficient.
        coefficients = [acb(1)] + [acb(0)] * self.degree
        for n in range(2, self.cutoff):
            term = phases[n] * self.weights[n]
            minus_log = -self.logs[n]
            for j in range(self.degree):
                coefficients[j] += term
                term *= minus_log
            coefficients[self.degree] += term
        polynomial = acb_poly([c * scale for c, scale in zip(coefficients, self.scaling)])

        scaled = (height**2 + (2 * self.order + 1)**2).sqrt() / (2 * self.pi * self.cutoff)
        remainder = 4 * self.sqrt_cutoff * scaled**(2 * self.order) / (2 * self.order - arb(1) / 2)
        radius = (self.taylor_bound + remainder).upper()
        if not radius.is_finite():
            raise ArithmeticError(f"nonfinite error bound at {height}")
        component_error = arb(0, radius)
        error = acb(component_error, component_error)

        def enclose(sigma):
            s = acb(sigma, height)
            scaled_s = s / self.cutoff
            product = scaled_s
            correction = self.cutoff / (s - 1) + arb(1) / 2
            for k, bernoulli in enumerate(self.bernoulli, start=1):
                correction += bernoulli * product
                if k < self.order:
                    product *= (s + 2 * k - 1) / self.cutoff
                    product *= (s + 2 * k) / self.cutoff
            last_term = (-sigma * self.logs[self.cutoff]).exp() * phases[self.cutoff]
            return polynomial(sigma - self.center) + last_term * correction + error

        return enclose, scaled, remainder


def endpoint_count(model, label, height, min_depth):
    enclose, scaled, remainder = model.horizontal(height)
    right, left = arb(2), arb(1) / 2
    initial, final = enclose(right), enclose(left)
    if not initial.real > 0:
        raise ArithmeticError(f"{label}: could not enclose the initial value in the right half-plane")

    depths, cuts = Counter(), [right.fmpq()]
    minimum = None

    def argument_increment(start, end, at_start, at_end, depth):
        nonlocal minimum
        if depth >= min_depth:
            midpoint = (start + end) / 2
            segment = arb(midpoint, (start - end) / 2)
            # A fixed half-plane for the image of the entire closed segment.
            projection = (enclose(segment) * at_start.conjugate()).real
            rotated_end = at_end * at_start.conjugate()
            if projection > 0 and rotated_end.real > 0:
                lower = projection.lower()
                minimum = lower if minimum is None else min(minimum, lower)
                depths[depth] += 1
                cuts.append(end.fmpq())
                return (rotated_end.imag / rotated_end.real).atan()
        if depth == 20:
            raise ArithmeticError(f"{label}: unresolved segment [{end}, {start}]")
        midpoint = (start + end) / 2
        middle = enclose(midpoint)
        return (
            argument_increment(start, midpoint, at_start, middle, depth + 1)
            + argument_increment(midpoint, end, middle, at_end, depth + 1)
        )

    argument = initial.arg() + argument_increment(right, left, initial, final, 0)
    # gamma_log is real on the positive real axis and analytic for Re z > 0.
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * model.pi.log() / 2
    st = argument / model.pi
    count_ball = 1 + theta / model.pi + st
    count = necessary_integer(count_ball, label)
    branch_turns = necessary_integer((argument - final.arg()) / (2 * model.pi), label)
    return {
        "label": label,
        "t": str(height.fmpq()),
        "N": count,
        "S_interval": st.str(22),
        "count_interval": count_ball.str(26),
        "euler_maclaurin_ratio_upper": scaled.upper().str(12),
        "euler_maclaurin_error_upper": remainder.upper().str(12),
        "min_projection_lower": minimum.str(12),
        "principal_arg_turns": branch_turns,
        "segments": len(cuts) - 1,
        "depth_histogram": dict(sorted(depths.items())),
        "sigma_cuts_descending": [str(value) for value in cuts],
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recheck", action="store_true", help="change cutoff, order, degree, precision and mesh")
    args = parser.parse_args()
    cutoff, order, degree, bits, min_depth = (32768, 24, 56, 192, 6) if args.recheck else (16384, 40, 52, 128, 4)
    ctx.prec = bits
    ctx.threads = 1
    model = EulerMaclaurin(cutoff, order, degree)
    results = [
        endpoint_count(model, label, arb(numerator) / denominator, min_depth)
        for label, numerator, denominator in HEIGHTS
    ]
    counts = [row["N"] for row in results]
    if counts != sorted(counts) or counts[0] < 0:
        raise ArithmeticError(f"counts violate monotonicity: {counts}")
    gaps = [
        {"bracket": [a["label"], b["label"]], "zeros_with_multiplicity": b["N"] - a["N"]}
        for a, b in zip(results[::2], results[1::2])
    ]
    if any(gap["zeros_with_multiplicity"] for gap in gaps):
        raise ArithmeticError(f"an endpoint bracket contains a zero: {gaps}")
    windows = []
    for left, right in ((results[3], results[4]), (results[7], results[8])):
        windows.append({
            "first": left["N"] + 1 if right["N"] > left["N"] else None,
            "last": right["N"] if right["N"] > left["N"] else None,
            "zeros_with_multiplicity": right["N"] - left["N"],
        })
    print(json.dumps({
        "python_flint": __version__, "flint": __FLINT_VERSION__, "bits": bits, "threads": ctx.threads,
        "cutoff": cutoff, "prime_count": len(model.primes), "euler_maclaurin_order_2K": 2 * order,
        "taylor_degree": degree, "taylor_error_upper": model.taylor_bound.upper().str(12),
        "min_mesh_depth": min_depth, "endpoints": results, "bracket_counts": gaps, "windows": windows,
    }, indent=2))


if __name__ == "__main__":
    main()
