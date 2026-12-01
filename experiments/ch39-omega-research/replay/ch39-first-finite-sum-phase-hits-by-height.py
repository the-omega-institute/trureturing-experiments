#!/usr/bin/env python3
"""Certify the first finite Riemann–Siegel phase hits by increasing height."""

from argparse import ArgumentParser
from functools import cache
import json
from itertools import pairwise

from flint import acb, arb, ctx


START = 14
CAP = 2_300_000
TOLERANCE_DENOMINATOR = 1000
WINDING_SCALE = 2**100
SLAB_SCALE = 2**28
ROOT_SCALE = 2**64
DISPLAY_SCALE = 10**12
MODES = ("S", "A")
# Exact rational endpoints of the original (undoubled) turns in 4fc301bd4.
TARGET_PHASES = {
    99596: (("0.269233339026339743", "0.269233339026339786"),
            ("0.376672235651405075", "0.376672235651405303")),
    4194321: (("0.249598824182", "0.249598824182"),
              ("0.375666465612949638", "0.375666465612949833")),
}


def floor(x):
    return int(x.floor().unique_fmpz())


def ceil(x):
    return int(x.ceil().unique_fmpz())


def ticks(x, scale=DISPLAY_SCALE):
    return [floor((x * scale).lower()), ceil((x * scale).upper())]


def sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def phase_inputs():
    pi = arb.pi()
    theta_244, theta_724, theta_804 = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    rates = ((theta_724 - theta_244) / pi, (theta_804 - theta_244) / pi)
    phases = {target: tuple(2 * arb(a).union(arb(b)) for a, b in endpoints)
              for target, endpoints in TARGET_PHASES.items()}
    return rates, phases


def slabs(rates, phase):
    """Yield outward dyadic covers and strict inward guards, in height order."""
    nu1, nu2 = rates
    u, v = phase
    eps = arb(1) / TOLERANCE_DENOMINATOR
    assert all(eps < angle < 1 - eps for angle in phase)
    assert nu1 > 0 and nu2 > 0
    ratio = nu2 / nu1
    offset, width = ratio*u - v, (1 + ratio)*eps
    last = ceil((nu1 * CAP).upper())

    # Use the integer band from the actual-pair search. At this cap a
    # direct sweep with integer division is simpler than floor-sum rank selection.
    slope = floor((WINDING_SCALE * ratio).lower())
    assert 0 <= WINDING_SCALE * ratio - slope < 2
    low = floor((WINDING_SCALE * (offset - width)).lower()) - 1
    high = ceil((WINDING_SCALE * (offset + width)).upper()) + 2*last + 1
    assert 0 < high - low < WINDING_SCALE

    previous_right = -1
    for k in range(last + 1):
        if (slope*k + high)//WINDING_SCALE == (slope*k + low - 1)//WINDING_SCALE:
            continue
        band = ratio*k + offset
        lo = ceil((band - width).lower())
        hi = floor((band + width).upper())
        assert hi - lo <= 0
        for ell in range(lo, hi + 1):
            winding = (k, ell)
            starts = [(j + angle - eps)/nu
                      for j, angle, nu in zip(winding, phase, rates, strict=True)]
            ends = [(j + angle + eps)/nu
                    for j, angle, nu in zip(winding, phase, rates, strict=True)]
            left, right = max(x.lower() for x in starts), min(x.upper() for x in ends)
            if left > right or right < 0 or left > CAP:
                continue
            outer = (max(0, floor(left*SLAB_SCALE) - 1),
                     min(CAP*SLAB_SCALE, ceil(right*SLAB_SCALE) + 1))
            inner = (max(START*SLAB_SCALE, ceil(max(x.upper() for x in starts)*SLAB_SCALE) + 1),
                     min(CAP*SLAB_SCALE, floor(min(x.lower() for x in ends)*SLAB_SCALE) - 1))
            assert previous_right < outer[0] < outer[1]
            previous_right = outer[1]
            yield winding, outer, inner


@cache
def term(k):
    return arb(k).log(), 2 / arb(k).sqrt()


class FiniteSums:
    def __init__(self):
        self.pi = arb.pi()
        self.two_pi = 2 * self.pi
        self.log_pi = self.pi.log()

    def pieces(self, outer):
        left, right = (arb(t) / SLAB_SCALE for t in outer)
        first, last = (int((t / self.two_pi).sqrt().floor().unique_fmpz()) for t in (left, right))
        assert 1 <= first <= last
        # Each fixed-N expression is enclosed up to its closed endpoints.
        # The true value at the cutoff belongs to the piece on the right.
        points = [left, *(self.two_pi*k**2 for k in range(first + 1, last + 1)), right]
        for n, (a, b) in enumerate(pairwise(points), first):
            assert a < b
            yield n, a, b

    def theta(self, t):
        return acb(arb(1)/4, t/2).lgamma().imag - t*self.log_pi/2

    def correction(self, t, n, derivative):
        u = (t / self.two_pi).sqrt()
        p = u - n
        # Cancel the common sine zero at 1/4 or 3/4, including at the zero.
        left_chart = p.mid() <= arb(1)/2
        r = arb(1 if left_chart else 3)/4
        d = p - r
        a = 2*r - 1 + d
        x, y = 2*d*a, 2*d
        sx, sy = x.sinc_pi(), y.sinc_pi()
        assert sy > 0
        ratio = a*sx/sy
        parity = (-1 if n % 2 == 0 else 1) * (-1 if left_chart else 1)
        amplitude = parity / u.sqrt()
        if not derivative:
            return amplitude * ratio
        # sinc_pi(z) = integral_0^1 cos(pi*z*v) dv.
        dx = arb(0, (self.pi**2 * abs(x) / 3).upper())
        dy = arb(0, (self.pi**2 * abs(y) / 3).upper())
        ratio_dp = (sx + a*dx*2*(d + a) - 2*ratio*dy)/sy
        return amplitude * (ratio_dp - ratio/(2*u))/(2*self.two_pi*u)

    def value(self, t, n, mode):
        theta = self.theta(t)
        total = sum(weight*(theta - t*log_k).cos() for log_k, weight in map(term, range(1, n + 1)))
        return total if mode == "S" else total + self.correction(t, n, derivative=False)

    def slope(self, t, n, mode):
        center = t.mid()
        theta = self.theta(center)
        speed = (acb(arb(1)/4, t/2).digamma().real - self.log_pi)/2
        total = arb(0)
        for log_k, weight in map(term, range(1, n + 1)):
            frequency = speed - log_k
            angle = theta - center*log_k + (t - center)*frequency
            total -= weight*frequency*angle.sin()
        return total if mode == "S" else total + self.correction(t, n, derivative=True)


def phase_errors(rates, phase, winding, height):
    return [nu*height - j - angle for nu, j, angle in zip(rates, winding, phase, strict=True)]


def refine(model, mode, n, left, right, direction):
    # Bisect with strict interior dyadic points, even at uncertain cutoffs.
    for _ in range(80):
        if right - left < arb(1)/2**55:
            break
        a, b = left.upper(), right.lower()
        for fraction in (arb(1)/2, arb(1)/4, arb(3)/4):
            middle = (a + fraction*(b - a)).mid()
            assert left < middle < right
            side = sign(model.value(middle, n, mode))
            if side:
                break
        if not side:
            break
        if side == direction:
            right = middle
        else:
            left = middle
    lo = floor((left*ROOT_SCALE).lower())
    hi = ceil((right*ROOT_SCALE).upper())
    return lo, hi


def search_piece(model, mode, piece, inner, rates, phase, winding, evidence):
    n, left, right = piece
    stack = [(left, right, 0)]
    while stack:
        a, b, depth = stack.pop()
        domain = a.union(b)
        center = domain.mid()
        slope = model.slope(domain, n, mode)
        value_range = model.value(center, n, mode) + (domain - center)*slope
        if sign(value_range):
            evidence["range_exclusions"] += 1
            continue
        direction = sign(slope)
        if direction:
            fa = sign(model.value(a, n, mode))
            fb = sign(model.value(b, n, mode))
            if fa and fb:
                if fa == fb:
                    evidence["monotone_exclusions"] += 1
                    continue
                assert fb == direction
                bracket = refine(model, mode, n, a, b, direction)
                lo, hi = (arb(t)/ROOT_SCALE for t in bracket)
                height = lo.union(hi)
                errors = phase_errors(rates, phase, winding, height)
                eps = arb(1) / TOLERANCE_DENOMINATOR
                # Direct recheck of the emitted bracket after outward rounding.
                if (arb(inner[0])/SLAB_SCALE < lo < hi < arb(inner[1])/SLAB_SCALE
                        and all(abs(e) < eps for e in errors)
                        and model.two_pi*n**2 < lo < hi < model.two_pi*(n + 1)**2
                        and sign(model.value(lo, n, mode)) == -direction
                        and sign(model.value(hi, n, mode)) == direction):
                    root_slope = model.slope(height, n, mode)
                    assert sign(root_slope) == direction
                    return {"status": "first_hit", "cutoff": n, "root_ticks_2^-64": bracket,
                            "height_e12": ticks(height), "slope_e12": ticks(root_slope),
                            "monotone_piece_slope_e12": ticks(slope),
                            "monotone_piece_height_ticks_2^-64": ticks(domain, ROOT_SCALE),
                            "root_endpoint_signs": [-direction, direction],
                            "doubled_phase_errors_e12": [ticks(e) for e in errors]}
                return {"status": "unresolved", "reason": "outer_root_not_certified_inside",
                        "possible_root_ticks_2^-64": bracket, "cutoff": n,
                        "exclusion_below_ticks_2^-64": floor((a*ROOT_SCALE).lower())}
        if depth == 24:
            return {"status": "unresolved", "reason": "sign_and_slope_unresolved",
                    "cutoff": n, "exclusion_below_ticks_2^-64": floor((a*ROOT_SCALE).lower())}
        assert a < center < b
        stack.append((center, b, depth + 1))
        stack.append((a, center, depth + 1))
    return None


def model_search(model, rates, phase):
    evidence = {mode: {"range_exclusions": 0, "monotone_exclusions": 0,
                       "cutoff_cuts": []} for mode in MODES}
    results = {}
    first_slab = None
    slab_count = 0
    for slab_count, (winding, outer, inner) in enumerate(slabs(rates, phase), 1):
        if first_slab is None:
            assert outer[0] > START*SLAB_SCALE
            first_slab = outer
        pieces = tuple(model.pieces(outer))
        for mode in MODES:
            if mode in results:
                continue
            proof = evidence[mode]
            for n, a, _ in pieces[1:]:
                proof["cutoff_cuts"].append({"winding": winding, "right_cutoff": n,
                                             "boundary_e12": ticks(a)})
            for piece in pieces:
                outcome = search_piece(model, mode, piece, inner, rates, phase, winding, proof)
                if outcome is not None:
                    results[mode] = {**outcome, **proof, "winding": winding,
                                     "excluded_earlier_slabs": slab_count - 1,
                                     "outer_height_ticks_2^-28": outer,
                                     "inner_height_ticks_2^-28": inner}
                    break
        if len(results) == len(MODES):
            break
    for mode in MODES:
        if mode not in results:
            results[mode] = {"status": "excluded_to_cap", **evidence[mode],
                             "excluded_earlier_slabs": slab_count,
                             "exclusion_through_height": CAP}
    return {"first_outer_slab_ticks_2^-28": first_slab, "models": results}


def score_public_actual(rates, phase, target, results):
    # Only scoring reads the actual reference ordinals or calls zeta routines.
    # Values are from the fixed 4fc301bd4 actual-pair certificate.
    public = {99596: (115742, (11200, 12713), 46),
              4194321: (55676, (5834, 6622), 26)}
    ordinal, actual_winding, expected_earlier = public[target]
    for earlier, (winding, outer, inner) in enumerate(slabs(rates, phase)):
        a, b = (arb(t)/SLAB_SCALE for t in outer)
        counts = [int(h.zeta_nzeros().unique_fmpz()) for h in (a, b)]
        if winding == actual_winding:
            assert earlier == expected_earlier and counts == [ordinal - 1, ordinal]
            break
        assert counts[0] == counts[1]
    else:
        raise ArithmeticError("published actual winding never reached")

    a, b = (arb(t)/SLAB_SCALE for t in inner)
    assert [int(h.zeta_nzeros().unique_fmpz()) for h in (a, b)] == counts
    actual = acb.zeta_zero(ordinal)
    assert actual.real == arb(1)/2 and a < actual.imag < b
    height = actual.imag
    errors = phase_errors(rates, phase, actual_winding, height)
    eps = arb(1) / TOLERANCE_DENOMINATOR
    assert all(abs(e) < eps for e in errors)
    comparisons = {}
    for mode, result in results["models"].items():
        if result["status"] != "first_hit":
            continue
        lo, hi = (arb(t)/ROOT_SCALE for t in result["root_ticks_2^-64"])
        root = lo.union(hi)
        comparisons[mode] = {"same_slab": result["winding"] == actual_winding,
                             "height_minus_actual_e12": ticks(root - height)}
    return {"actual_ordinal": ordinal, "actual_winding": actual_winding,
            "actual_height_e12": ticks(height), "actual_outer_ticks_2^-28": outer,
            "actual_inner_ticks_2^-28": inner, "actual_strip_counts": counts,
            "actual_empty_earlier_slabs": earlier,
            "actual_doubled_phase_errors_e12": [ticks(e) for e in errors],
            "comparisons": comparisons}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that all certificate checks execute.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--models-only", action="store_true", help="omit the public actual-zero score")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    model = FiniteSums()
    rates, phases = phase_inputs()
    emit({"stage": "inputs", "start_height": START, "height_cap": CAP,
          "tolerance_denominator": TOLERANCE_DENOMINATOR, "arb_precision": ctx.prec,
          "original_phase_endpoints": TARGET_PHASES,
          "phase_source": "4fc301bd457cf8006c8b7df94c15dc4918898d77",
          "continuous_root_source": "16d92887ac0032c345d8f75ed85c4f283b35c37b",
          "model_source": "78a983db52d0da07a5844ec25339305afa56198c"})
    predictions = {}
    for target, phase in phases.items():
        predictions[target] = model_search(model, rates, phase)
        emit({"stage": "model", "target": target, **predictions[target]})
    if not args.models_only:
        with ctx.workprec(192):
            rates, phases = phase_inputs()
            for target, phase in phases.items():
                emit({"stage": "score", "target": target,
                      **score_public_actual(rates, phase, target, predictions[target])})


if __name__ == "__main__":
    main()
