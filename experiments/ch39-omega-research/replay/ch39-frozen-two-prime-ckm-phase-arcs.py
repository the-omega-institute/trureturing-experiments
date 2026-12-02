#!/usr/bin/env python3
"""Certify all phases of two fixed positive kernels in the 1 TeV flavor box."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, acb_series, arb, arb_series, ctx

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-natural-coherent-two-prime-five-zeros.py":
        "7c4ae58a80ea48fe793a88141cab61993d6f6d5102fce2e79036f0674c81022d",
    "ch39-natural-coherent-two-prime-five-zeros.json":
        "1bbef722d770a9c0b2fea903873a204b32b2af9d665e9940a4933cc4ea34f0b3",
    "ch39-coherent-prime-ckm.json":
        "7be107e2af6ee90850e4ef7050cbb68f66d83e2322e2a8bcdf96c23c5ee796d1",
}
CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
RHO = ("0.000396", "0.000404")
PERM = (2, 1, 0)
IMAG = acb(0, 1)
MAX_DEPTH = 27
ROOT_WIDTH = Fraction(1, 2**58)
SCALE = 10**17
NAMES = ("theta12", "theta23", "theta13", "delta", "rho")
LABELS = tuple(f"{name}_{side}" for name in NAMES for side in ("min", "max"))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def source(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], f"source digest: {name}")
    return path


def rational(x):
    x = Fraction(x)
    return arb(x.numerator) / x.denominator


def interval(bounds):
    lo, hi = map(rational, bounds)
    return lo.union(hi)


def outward(x):
    y = x * SCALE
    return (
        int(y.lower().floor().unique_fmpz()),
        int(y.upper().ceil().unique_fmpz()),
    )


def dyadic(x):
    require(x.is_exact(), "exact dyadic value")
    return tuple(map(int, x.man_exp()))


def refine_height(n, zero, hardy_sign):
    lo, hi = (arb(tuple(endpoint)) for endpoint in zero["inner"])
    outer_lo, outer_hi = (arb(v) / zero["outer_denominator"] for v in zero["outer"])
    counts = (outer_lo.zeta_nzeros(), outer_hi.zeta_nzeros())
    require(outer_lo < lo < hi < outer_hi and counts == (n - 1, n)
            and zero["counts"] == [n - 1, n], "full-strip count bracket")
    sign = hardy_sign(lo)
    require([sign, hardy_sign(hi)] == zero["hardy_signs"] == [sign, -sign],
            "published Hardy bracket")
    for _ in range(44):
        mid = (lo + hi) / 2
        require(mid.is_exact(), "exact height midpoint")
        if hardy_sign(mid) == sign:
            lo = mid
        else:
            hi = mid
    return lo.union(hi), (dyadic(lo), dyadic(hi))


def reconstruct(p, q, height, candidate, derive_angles, pdg):
    a, b = 1 / arb(p).sqrt(), 1 / arb(q).sqrt()
    frequency = (arb(q) / p).log()
    eta = (-height * frequency * IMAG).exp()
    alpha = (-height * arb(p).log() * IMAG).exp() * a
    beta = (-height * arb(q).log() * IMAG).exp() * b
    require((eta - (beta / b) / (alpha / a)).contains(0), "signed relative phase")
    seed = (a, b * eta)
    light = ((seed[0] * seed[1]).conjugate(), -sum(seed).conjugate(), acb(1))
    norm = sum(abs(x)**2 for x in light).sqrt()
    light = tuple(light[j] / norm for j in PERM)
    require(candidate["permutation"] == list(PERM) and candidate["status"] == "inside",
            "published physical row order and witness")
    t23, t13 = map(rational, candidate["free_coordinates"])
    t12, cosine = derive_angles(t23, t13, tuple(abs(x)**2 for x in light))
    angles = (t12, t23, t13, cosine.acos())
    v, _, target = pdg((*angles, arb(1) / 2500))
    phases = tuple(light[i] / v[i][0] for i in range(3))
    require(all(abs(x).contains(1) for x in phases), "unit row phases")
    h = acb_mat([[phases[i] * target[i][j] * phases[j].conjugate() for j in range(3)]
                 for i in range(3)])
    s = acb_mat([[x**j for x in seed] for j in PERM])
    adj = s.conjugate().transpose()
    inverse = (adj * s).inv() * adj
    k = inverse * h * inverse.conjugate().transpose()
    require(all((k[i, j] - k[j, i].conjugate()).contains(0)
                for i in range(2) for j in range(2)), "Hermitian enclosure")
    reconstructed = s * k * adj
    residual = reconstructed - h
    require(all(residual[i, j].contains(0) and abs(residual[i, j]).upper() < arb("1e-23")
                for i in range(3) for j in range(3)), "anchor Gram reconstruction")
    old_scale = 10**18
    for i in range(2):
        for j in range(2):
            published = candidate["witness"]["K"][i][j]
            for part, bounds in zip((k[i, j].real, k[i, j].imag), published, strict=True):
                require(part.overlaps(interval([Fraction(v, old_scale) for v in bounds])),
                        "kernel agrees with published witness")
    return a, b, k[0, 0].real, k[0, 1], k[1, 1].real, frequency, eta, angles


def real_part(series):
    return arb_series([series[0].real, series[1].real], prec=2)


def imag_part(series):
    return arb_series([series[0].imag, series[1].imag], prec=2)


class Flavor:
    def __init__(self, a, b, k00, k01, k11, angle_box):
        self.a, self.b = a, b
        self.k00, self.k01, self.k11 = k00, k01, k11
        self.det = k00 * k11 - (k01.real**2 + k01.imag**2)
        require(k00 > 0 and self.det > 0, "fixed positive-definite kernel")
        self.squared_bounds = [
            tuple(rational(v).sin()**2 for v in band) for band in angle_box[:3]
        ]
        self.delta_edges = tuple(rational(v).sin_cos() for v in angle_box[3])
        self.rho_bounds = tuple(map(rational, RHO))

    def readouts(self, quadrant, t):
        # Formal series conjugation here is coefficientwise, for real t.
        positive = (1 + IMAG * t) / (1 - IMAG * t) * IMAG**quadrant
        negative = (1 - IMAG * t) / (1 + IMAG * t) * (-IMAG)**quadrant
        a, b, c = self.a, self.b, self.k01
        s0 = tuple(a**j for j in PERM)
        s1 = (b**2 * positive * positive, b * positive, acb_series([1], prec=2))
        s1_bar = (b**2 * negative * negative, b * negative, acb_series([1], prec=2))

        def gram(i, j):
            return (s0[i] * self.k00 * s0[j] + s1[i] * self.k11 * s1_bar[j]
                    + s0[i] * c * s1_bar[j] + s1[i] * c.conjugate() * s0[j])

        h = tuple(real_part(gram(i, i)) for i in range(3))
        plus = a*a + b*b + 2*a*b*real_part(positive)
        minus = a*a + b*b - 2*a*b*real_part(positive)
        norm = 1 + plus + (a*b)**2
        product = self.det * minus * norm
        trace = sum(h)
        discriminant = trace * trace - 4 * product
        if not (discriminant[0] > 0 and product[0] > 0 and trace[0] > 0):
            return None
        gap = discriminant.sqrt()
        high = (trace + gap) / 2
        low = product / high
        w_u, w_c = 1 / norm, plus / norm
        # H = low * P_s + high * P_b, with P_s + P_b = I - P_d.
        b_u = (h[0] - low * (1 - w_u)) / gap
        b_c = (h[1] - low * (1 - w_c)) / gap
        s_u = (high * (1 - w_u) - h[0]) / gap
        c13_sq = 1 - b_u
        cycle = imag_part(gram(0, 1) * gram(1, 2) * gram(2, 0))
        jarlskog = cycle / (product * gap)
        # Multiply the real and imaginary PDG factors by c13_sq**2.
        real_delta = (w_c*c13_sq*c13_sq - s_u*(c13_sq - b_c)
                      - (c13_sq - s_u)*b_c*b_u) / 2
        imag_delta = jarlskog * c13_sq
        return (
            (s_u, b_c, b_u), (c13_sq, c13_sq, arb_series([1], prec=2)),
            real_delta, imag_delta, low, high, jarlskog,
        )

    def margins(self, quadrant, bounds, differentiate=False):
        t = acb_series([interval(bounds), int(differentiate)], prec=2)
        values = self.readouts(quadrant, t)
        if values is None:
            return None
        numerators, denominators, real, imag, low, high, _ = values
        slacks = []
        for n, d, (lo, hi) in zip(numerators, denominators, self.squared_bounds,
                                  strict=True):
            slacks.extend((n - lo*d, hi*d - n))
        (sin_lo, cos_lo), (sin_hi, cos_hi) = self.delta_edges
        slacks.extend((imag*cos_lo - real*sin_lo, real*sin_hi - imag*cos_hi))
        lo, hi = self.rho_bounds
        slacks.extend((low - lo*high, hi*high - low))
        if differentiate:
            return tuple(value[1] for value in slacks)
        return tuple(value[0] for value in slacks)

    def point_angles(self, t):
        values = self.readouts(0, acb_series([t], prec=2))
        nums, dens, real, imag, low, high, j = values
        angles = tuple((n[0] / d[0]).sqrt().asin()
                       for n, d in zip(nums, dens, strict=True))
        return (*angles, acb(real[0], imag[0]).arg(), low[0] / high[0]), j[0]


def sign(value):
    return (1 if value > 0 else -1 if value < 0 else 0)


def isolate(flavor, quadrant, lo, hi, axis, slope):
    while hi - lo > ROOT_WIDTH:
        mid = (lo + hi) / 2
        value = sign(flavor.margins(quadrant, (mid, mid))[axis])
        require(value != 0, f"strict interior root comparison for {LABELS[axis]}")
        if value == slope:
            hi = mid
        else:
            lo = mid
    return lo, hi


def cover(flavor):
    roots = []
    quadrant_counts = []
    for quadrant in range(4):
        counts = {"inside": 0, "outside": 0, "single_root": 0}
        pending = [(Fraction(0), Fraction(1), 0)]
        while pending:
            lo, hi, depth = pending.pop()
            margins = flavor.margins(quadrant, (lo, hi))
            if margins is not None:
                signs = tuple(map(sign, margins))
                if -1 in signs:
                    counts["outside"] += 1
                    continue
                remaining = [i for i, state in enumerate(signs) if state == 0]
                if not remaining:
                    counts["inside"] += 1
                    continue
                if len(remaining) == 1:
                    i = remaining[0]
                    derivative = flavor.margins(quadrant, (lo, hi), differentiate=True)
                    slope = sign(derivative[i])
                    if slope:
                        left = sign(flavor.margins(quadrant, (lo, lo))[i])
                        right = sign(flavor.margins(quadrant, (hi, hi))[i])
                        if left == -slope and right == slope:
                            outer = isolate(flavor, quadrant, lo, hi, i, slope)
                            roots.append((quadrant, outer, i, slope, (lo, hi), derivative[i]))
                            counts["single_root"] += 1
                            continue
            require(depth < MAX_DEPTH, f"unclassified chart {quadrant}, [{lo}, {hi}]")
            mid = (lo + hi) / 2
            pending.extend(((mid, hi, depth + 1), (lo, mid, depth + 1)))
        quadrant_counts.append(counts)
    return roots, quadrant_counts


def phase(quadrant, t):
    return quadrant * arb.pi() / 2 + 2 * t.atan()


def certify(n, p, q, prior, light_only, derive_angles, pdg, hardy_sign):
    record = next(row for row in prior["ordinals"] if row["ordinal"] == n)
    candidate = next(row for row in record["component_survivors"]
                     if (row["p"], row["q"]) == (p, q))
    height, height_endpoints = refine_height(n, record["zero"], hardy_sign)
    a, b, k00, k01, k11, frequency, eta, original_angles = reconstruct(
        p, q, height, candidate, derive_angles, pdg
    )
    flavor = Flavor(a, b, k00, k01, k11, prior["angles_closed"])
    roots, cells = cover(flavor)
    # Each target has one arc in the first quadrant, away from the chart seams.
    require(len(roots) == 2 and [root[0] for root in roots] == [0, 0]
            and [root[3] for root in roots] == [1, -1]
            and roots[0][1][1] < roots[1][1][0], "one nonwrapping closed arc")
    left, right = (interval(root[1]) for root in roots)
    left_phase, right_phase = (phase(0, t) for t in (left, right))
    t_anchor = eta.imag / (1 + eta.real)
    anchor_phase = eta.arg()
    require(eta.real > 0 and eta.imag > 0 and left < t_anchor < right,
            "strictly interior anchor on chart 0")
    angles_and_ratio, signed_j = flavor.point_angles(t_anchor)
    require(signed_j > 0 and all(actual.overlaps(original)
                for actual, original in zip(angles_and_ratio, (*original_angles, arb(1)/2500),
                                            strict=True)), "signed anchor spectral readout")
    require(all(rational(lo) < actual < rational(hi) for actual, (lo, hi) in
                zip(angles_and_ratio, (*prior["angles_closed"], RHO), strict=True)),
            "strictly accepted anchor")
    reflected, _ = flavor.point_angles(-t_anchor)
    require(any(actual < rational(lo) or actual > rational(hi)
                for actual, (lo, hi) in zip(reflected, (*prior["angles_closed"], RHO),
                                           strict=True)), "wrong-sign phase rejected")
    arc_outer = [roots[0][1][0], roots[1][1][1]]
    arc_inner = [roots[0][1][1], roots[1][1][0]]
    tolerances = (anchor_phase - left_phase, right_phase - anchor_phase)
    return {
        "ordinal": n,
        "pair": [p, q],
        "free_theta23_theta13": candidate["free_coordinates"],
        "refined_height_dyadic": height_endpoints,
        "fixed_kernel": {
            "K00": outward(k00), "Re_K01": outward(k01.real),
            "Im_K01": outward(k01.imag), "K11": outward(k11),
            "det_K": outward(flavor.det),
        },
        "light_only_482191db": next(row for row in light_only["feasible_pairs"]
                                   if row["pair"] == [p, q]),
        "anchor": {
            "phi": outward(anchor_phase), "t": outward(t_anchor),
            "angles_and_rho": list(map(outward, angles_and_ratio)),
            "signed_J": outward(signed_j),
            "reflected_angles_and_rho": list(map(outward, reflected)),
        },
        "cover_cells_by_quadrant": cells,
        "arc_count": 1,
        "roots": [
            {"constraint": LABELS[i], "sign_of_slope": slope,
             "chart": quadrant, "monotonic_cell_t": list(map(str, cell)),
             "slope_enclosure": outward(derivative),
             "root_enclosure_t": list(map(str, outer)),
             "root_enclosure_phi": outward(phase(quadrant, interval(outer)))}
            for quadrant, outer, i, slope, cell, derivative in roots
        ],
        "inner_arc_rational_t": list(map(str, arc_inner)),
        "outer_arc_rational_t": list(map(str, arc_outer)),
        "angular_width": outward(right_phase - left_phase),
        "anchor_phi_tolerance_decrease_increase": list(map(outward, tolerances)),
        "anchor_gamma_tolerance_decrease_increase": [
            outward(value / frequency) for value in tolerances[::-1]
        ],
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    prior = json.loads(source("ch39-natural-coherent-two-prime-five-zeros.json").read_text())
    light_only = json.loads(source("ch39-coherent-prime-ckm.json").read_text())
    original = run_path(str(source("ch39-natural-coherent-two-prime-five-zeros.py")))
    clocks, ckm = (original["source"](*entry) for entry in original["SOURCES"])
    outer = clocks["load_source"](*clocks["SOURCES"][0])
    require(prior["angles_closed"] == light_only["box"][:4]
            and light_only["box"][4] == list(RHO) and prior["rho"] == "1/2500",
            "published flavor box and anchor mass ratio")
    cases = [certify(*case, prior, light_only, original["eliminated_angles"],
                     ckm["matrix"], outer["hardy_sign"]) for case in CASES]
    output = {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": SOURCES,
        "precision_bits": ctx.prec,
        "scale": SCALE,
        "light_only_scale": light_only["scale"],
        "angle_box": prior["angles_closed"],
        "rho_box": RHO,
        "phase": "phi = -gamma*log(q/p) mod 2*pi",
        "charts": "phi = k*pi/2 + 2*atan(t), k=0,1,2,3 and 0<=t<=1",
        "PDG_row_character_exponents": PERM,
        "cases": cases,
        "sum_of_angular_widths": [sum(case["angular_width"][edge] for case in cases)
                                  for edge in range(2)],
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
