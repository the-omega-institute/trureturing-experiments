#!/usr/bin/env python3
"""Enclose the paired-portal critical quartic and seven threshold mass terms."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

SOURCES = {
    "ch39-two-fixed-mass-actual-zeros.py":
        "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6",
    "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py":
        "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
}
ANGLE_BOUNDS = ("9.334e-8", "9.349e-8")
TOP_BOUNDS = ("0.8573", "0.8659")
QUARTIC_BOUNDS = ("0.125", "0.128")
GAUGE_INPUT = ("0.467453", "0.63811", "1.0583")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def box(bounds):
    lo, hi = map(ball, bounds)
    return lo.union(hi)


def scalar_sector(source, q, weak, color, copies):
    index, casimir = source["invariants"](q, weak, color)
    beta = tuple(Fraction(copies, 3) * value for value in index)
    matrix = tuple(tuple(copies * index[i] * (
        4 * casimir[j] + (Fraction(2, 3) * source["ADJOINT"][i] if i == j else 0)
    ) for j in range(3)) for i in range(3))
    return beta, matrix


def portal_components(fields):
    for field, (q, weak, color, copies, _) in enumerate(fields):
        for weak_sign in ((-1, 1) if weak == 2 else (0,)):
            yield field, q, weak_sign, copies * color, (copies - copies % 2) * color


def mass_squared(fields, kk, angle):
    return tuple(m**2 + 2 * (q * kk * angle)**2 for q, _, _, _, m in fields)


class Flow:
    def __init__(self, actual, source):
        self.pi4 = 4 * arb.pi()
        self.loop = 16 * arb.pi()**2
        self.fields = actual["FIELDS"]
        self.scale = actual["M0"]
        self.end = ball(actual["STOP"])
        angle = box(ANGLE_BOUNDS)
        for _, _, _, _, difference, _ in actual["ZEROS"]:
            require(angle.contains(abs(box(difference))), "actual angle inside replay box")
        require(angle < ball(actual["RADIUS"]), "published full-tower heat domain")
        self.masses = mass_squared(self.fields, actual["KK"], angle)
        self.components = tuple(portal_components(self.fields))
        reps = (row[:3] for row in self.fields[:5])
        sectors = (
            (source["SM_BETA"], source["SM_MATRIX"]),
            *(scalar_sector(source, *row[:4]) for row in self.fields),
            *(source["dirac_group"]((rep,)) for rep in reps),
        )
        two_pi, norm = self.pi4 / 2, self.loop / 2
        self.betas = tuple(tuple(ball(v) / two_pi for v in beta) for beta, _ in sectors)
        self.matrices = tuple(
            tuple(tuple(ball(v) / norm for v in row) for row in matrix) for _, matrix in sectors
        )
        self.c = tuple(ball(v) / (2 * two_pi * norm) for v in ("1.7", "1.5", "2"))
        self.d = tuple(ball(v) * self.pi4 / norm for v in ("0.85", "2.25", "8"))
        self.top_self = ball("4.5") / norm
        self.initial = (*(self.pi4 / ball(g)**2 for g in GAUGE_INPUT),
                        2 * box(TOP_BOUNDS).log())
        self.dot = source["dot"]
        self.weak_sm_rate = -self.betas[0][1] + self.c[1]
        self.scalar_tail = arb(0).union(ball("4e-737"))
        self.dirac_tail = arb(0).union(ball("3.3e-89"))
        require(-self.betas[0][0] + self.c[0] < 0, "negative A1 rate bound")
        require(all(v >= 0 for matrix in self.matrices for row in matrix[:2] for v in row)
                and all(v >= 0 for beta in self.betas[1:] for v in beta[:2]),
                "first two gauge rows have same nonpositive matter contributions")

    def weights(self, span):
        x = (-2 * span).exp() / self.scale**2
        scalars = tuple((-m2 * x).exp() + self.scalar_tail for m2 in self.masses)
        return (arb(1), *scalars) + (self.dirac_tail,) * 5

    def cells(self, duration, with_portals):
        state = self.initial
        step = arb(1) / 1024
        count = int((abs(duration).lower() / step).floor().unique_fmpz())
        signed_step = step if duration > 0 else -step
        tail = duration - count * signed_step
        gauge_pad, top_pad = ball(".00625"), ball(".00025")
        gauge_floor = 10 if with_portals else 0
        for i in range(count + 1):
            h = signed_step if i < count else tail
            t = i * signed_step
            weights = self.weights(t.union(t + h)) if with_portals else (arb(1),)
            tube = tuple(a + arb(0, gauge_pad) for a in state[:3])
            top = state[3] + arb(0, top_pad)
            require(all(a > gauge_floor for a in tube) and top < 0, f"physical gauge/top tube at step {i}")
            inv = tuple(1 / a for a in tube)
            z = top.exp()
            speed = tuple(self.c[j] * z - sum(
                w * (beta[j] + self.dot(matrix[j], inv))
                for w, beta, matrix in zip(weights, self.betas[:len(weights)], self.matrices[:len(weights)],
                                           strict=True)
            ) for j in range(3))
            top_speed = self.top_self * z - self.dot(self.d, inv)
            require(all(abs(h * v) < gauge_pad for v in speed) and abs(h * top_speed) < top_pad,
                    f"first-exit gauge/top tube at step {i}")
            state = tuple(x + h * v for x, v in zip(state, (*speed, top_speed), strict=True))
            a, b = (ball(".6") * self.pi4 * inv[0], self.pi4 * inv[1])
            linear = (12 * z - 9 * b - 3 * a) / self.loop
            constant = (ball(".375") * (2 * b**2 + (b + a)**2) - 6 * z**2) / self.loop
            portals = []
            if with_portals:
                for field, q, sign, copies, paired in self.components:
                    # Equivalent to 3(Y a +/- b/2)^2 + 3 b^2/2 for a doublet.
                    beta = (q * a)**2 / 12
                    if sign:
                        beta += ball("2.25") * b**2 + sign * q * a * b / 2
                    require(beta > 0, f"positive component source at step {i}, field {field}")
                    w = weights[1 + field]
                    portals.append((w, w * beta / self.loop, copies, paired))
            yield abs(h), linear, constant, portals

    def scalar_step(self, value, h, linear, constant):
        def bound(endpoint):
            pad = ball(".000075")
            tube = endpoint + arb(0, pad)
            rate = (24 * tube / self.loop + linear) * tube + constant
            require(abs(h * rate) < pad, "first-exit quartic tube")
            return endpoint + h * rate

        return bound(value.lower()).lower().union(bound(value.upper()).upper())

    def certify_critical(self):
        value = box(QUARTIC_BOUNDS)
        t_low = -(arb(self.scale) / ball("173.34")).log()
        for h, linear, constant, _ in reversed(list(self.cells(t_low, with_portals=False))):
            value = self.scalar_step(value, h, linear, constant)
        cells = list(self.cells(self.end, with_portals=True))
        counts = [sum(component[i] for component in self.components) for i in (3, 4)]
        require(counts == [168, 156], "total and paired complex components")
        print("Complex components (total, paired):", *counts)
        for k, cap in (("0.030", "-0.0012055"), ("0.055", "0.0018231")):
            quartic = value
            regenerated = [arb(0)] * len(self.components)
            k2 = ball(k)**2
            for h, linear, constant, portals in cells:
                forcing = arb(0)
                for i, (weight, source, copies, paired) in enumerate(portals):
                    before = regenerated[i]
                    after = before + h * source
                    forcing += weight * (copies * before.union(after)**2 + paired * k2)
                    regenerated[i] = after
                quartic = self.scalar_step(quartic, h, linear, constant + forcing / self.loop)
            scaled = quartic * 10**12
            lo = scaled.lower().floor().unique_fmpz()
            hi = scaled.upper().ceil().unique_fmpz()
            print(f"k={k}, lambda at t* in [{lo}, {hi}] * 10^-12")
            require(quartic < ball(cap) if k == "0.030" else quartic > ball(cap), f"sign at k={k}")

    def certify_mass_floor(self, kk):
        t_max = ball("16.59")
        t_thresholds = tuple((m2.sqrt() / self.scale).log() for m2 in self.masses)
        require(all(20 < (2 * t).exp() and t < t_max for t in t_thresholds), "physical threshold window")
        require(self.weak_sm_rate.overlaps(19 / (3 * self.pi4) + 3 / (64 * arb.pi()**3)),
                "SM weak rate with the top gauge term")
        a_min = ball(".6") * ball(GAUGE_INPUT[0])**2
        b_min = self.pi4 / (self.initial[1] + self.weak_sm_rate * t_max)
        require(b_min > ball(".3201793689"), "weak coupling floor")
        heat_sum = sum((-x).exp() / x for i in range(1, 38001) for x in (1 + arb(i) / 2000,)) / 4000
        heat_floor = ball(".10964")
        require(heat_sum > heat_floor, "monotone right-endpoint sum on [1, 20]")

        total = arb(0)
        min_angle = ball(ANGLE_BOUNDS[0])
        for (q, weak, color, copies, _), m2 in zip(
                self.fields, mass_squared(self.fields, kk, min_angle), strict=True):
            beta_min = (q * a_min)**2 / 12
            if weak == 2:
                beta_min += ball("2.25") * b_min**2
            floor = copies * weak * color * m2 * heat_floor * beta_min / self.loop**2
            total += floor
            print(f"q={q:+d}, weak={weak}, copies={copies}, bound: {floor.lower().str(18)} GeV^2")
        require(total > ball("3.4941e15"), "signed matching magnitude floor")
        print("Sum of conservative terms:", total.str(23), "GeV^2")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True,
                        help="directory with the two pinned public replay sources")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    loaded = []
    for name, expected in SOURCES.items():
        path = args.source_dir / name
        require(sha256(path.read_bytes()).hexdigest() == expected, f"source digest: {name}")
        loaded.append(run_path(str(path)))
    actual, source = loaded
    flow = Flow(actual, source)
    flow.certify_mass_floor(actual["KK"])
    flow.certify_critical()


if __name__ == "__main__":
    main()
