"""Replay the finite proper-time Gram certificate and print its JSON."""
from fractions import Fraction as Q
from math import isqrt, prod
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def squared_distance(exponents, target):
    return prod(
        ((target - exponent) / (target + exponent + 1)) ** 2
        for exponent in exponents
    ) / (2 * target + 1)


def gram_determinant(exponents):
    matrix = [[1 / (a + b + 1) for b in exponents] for a in exponents]
    for k, pivot_row in enumerate(matrix):
        pivot = pivot_row[k]
        if pivot == 0:
            return Q(0)
        for row in matrix[k + 1:]:
            factor = row[k] / pivot
            for j in range(k + 1, len(matrix)):
                row[j] -= factor * pivot_row[j]
    return prod(row[k] for k, row in enumerate(matrix))


def rational_test():
    exponents = tuple(map(Q, ("0", "1/2", "3/2", "4")))
    target = Q(1)
    ratio = gram_determinant((*exponents, target)) / gram_determinant(exponents)
    product = squared_distance(exponents, target)
    require(ratio == product == Q(1, 58800), "wrong exact rational Gram ratio")
    require(squared_distance((Q(0),), target) == Q(1, 12), "wrong constant-only ratio")
    require(squared_distance(exponents, Q(3, 2)) == 0, "collision should give zero")
    return {
        "exponents_including_normalization": list(map(str, exponents)),
        "target": str(target),
        "determinant_ratio": str(ratio),
        "squared_distance_product": str(product),
    }


def zero_intervals():
    from flint import __FLINT_VERSION__, __version__, acb, arb, ctx

    ctx.prec = 160
    scale = 10**40
    zeros = acb.zeta_zeros(1, 20)
    require(len(zeros) == 20, "incorrect number of zero balls")
    bounds = []
    signs = []
    log_pi = arb.pi().log()
    for zero in zeros:
        lower = Q(str(zero.imag.lower().fmpq()))
        upper = Q(str(zero.imag.upper().fmpq()))
        ticks = (lower * scale // 1 - 1, -(-upper * scale // 1) + 1)
        bounds.append(tuple(Q(tick, scale) for tick in ticks))
        endpoint_signs = []
        for tick in ticks:
            t = arb(tick) / scale
            theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * log_pi / 2
            hardy = ((acb(0, theta)).exp() * acb(arb(1) / 2, t).zeta()).real
            endpoint_signs.append(1 if hardy > 0 else -1 if hardy < 0 else 0)
        require(endpoint_signs[0] * endpoint_signs[1] == -1, "missing Hardy Z sign change")
        signs.append(endpoint_signs)
    require(all(0 < lower < upper for lower, upper in bounds), "invalid zero enclosure")
    require(
        all(left[1] < right[0] for left, right in zip(bounds, bounds[1:])),
        "zero enclosures overlap",
    )
    require(bounds[18][1] < 76 < bounds[19][0] <= bounds[19][1] < 78, "bad count heights")
    counts = {76: 19, 78: 20}
    for height, count in counts.items():
        require(arb(height).zeta_nzeros() == arb(count), f"unexpected count at {height}")
    return bounds, signs, counts, {"python-flint": __version__, "FLINT": __FLINT_VERSION__}


def distance_box(exponent_boxes, target_box):
    q_lo, q_hi = target_box
    lower, upper = 1 / (2 * q_hi + 1), 1 / (2 * q_lo + 1)
    for a_lo, a_hi in exponent_boxes:
        if a_hi < q_lo:
            # (q-a)/(q+a+1) increases in q and decreases in a.
            factor_lo = (q_lo - a_hi) / (q_lo + a_hi + 1)
            factor_hi = (q_hi - a_lo) / (q_hi + a_lo + 1)
        elif q_hi < a_lo:
            # (a-q)/(q+a+1) increases in a and decreases in q.
            factor_lo = (a_lo - q_hi) / (q_hi + a_lo + 1)
            factor_hi = (a_hi - q_lo) / (q_lo + a_hi + 1)
        else:
            raise ValueError("overlapping sampled exponent and target enclosures")
        lower *= factor_lo**2
        upper *= factor_hi**2
    require(0 < lower <= upper, "nonpositive or inverted Gram interval")
    return lower, upper


def decimal_box(bounds, places, *, square_root=False):
    scaled = [value * 10 ** (2 * places if square_root else places) for value in bounds]
    floors = [value.numerator // value.denominator for value in scaled]
    if square_root:
        floors = [isqrt(floor) for floor in floors]
    require(floors[0] > 0, "increase the output decimal precision")
    return [f"{floors[0]}e-{places}", f"{floors[1] + 1}e-{places}"]


def actual_zero_test():
    zero_boxes, signs, counts, library = zero_intervals()
    probes = []
    for power in (1, 2):
        boxes = [(lower**power, upper**power) for lower, upper in zero_boxes]
        exponent_boxes = [(Q(0), Q(0)), *boxes[:19]]
        for target, target_box in (("1", (Q(1), Q(1))), (f"gamma_20^{power}", boxes[19])):
            bounds = distance_box(exponent_boxes, target_box)
            distance = decimal_box(bounds, 36, square_root=True)
            require(Q(distance[0])**2 < bounds[0], "witness lower bound is not strict")
            probes.append({
                "sample_power": power,
                "target": target,
                "target_interval": list(map(str, target_box)),
                "squared_distance_interval": decimal_box(bounds, 52),
                "distance_interval": distance,
                "strict_lower_bound_on_witness_gap": distance[0],
            })
    return {
        "N": 19,
        "library": library,
        "zero_count_at_height": counts,
        "ordinate_intervals": [list(map(str, interval)) for interval in zero_boxes],
        "hardy_z_endpoint_signs": signs,
        "probes": probes,
    }


if __name__ == "__main__":
    print(json.dumps({"rational_test": rational_test(), "actual_zeros": actual_zero_test()}, indent=2))
