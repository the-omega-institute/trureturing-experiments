"""Replay the fifteen-weight plaquette stiffness and classify its stationary mixtures."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


PIN = "a66055c45cee76b8dbe739495aab5101c0750b02"
ROOT = Path(__file__).resolve().parent
SOURCE_SHA256 = {
    "plaquette-plane-stiffness-stationarity": "29b8589da76bca326e11d2e076983eedcfc455ea48c69114b21b70103b659a87",
    "magnetic-action-low-energy-density": "c14dbaf694f8956f918d49e586b6cf0f6fb9968b862e40cf82bc4a43798b7024",
    "raw-mirror-gauge-density-at-99596": "131c493679be65f80b275ce64375897588751684494d41b3860665d4e9c96382",
    "squared-tower-five-representations": "f861ae447806dc8eb022a3c9002137934c32524bd8a970a9f0c256468356f397",
    "four-high-magnetic-targets": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "prime-response-magnetic-fourth-moment": "78852e40841d0e7a86c9182ffae36250544602162fa4d397093ea292e8afc4b0",
    "fifth-root-index-torus": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "closed-five-link-three-clock38": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "rh-driven-local-index-certificate": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "closed-five-link-three-patches": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "full-index-three-local-patches": "aade421b02533957a698a45f151e6cdd815b9cd246293e5040d53b088e84eedf",
    "rh-driven-local-index-search": "d510f1a2fceb51e51ae926b448ef0a875a53ed4fae023e24e512c2ec60e71f02",
    "weyl-full-clock-endpoint": "81a691e593868ed9251c323fc79de37e2719a0102360a81c602867feb2c46956",
    "weyl-two-zero-clocks": "e345fb12f6341f689c4abe94277c760fefb3d2d1e855aaf1d1f4359524b52aaa",
}
PIVOT = "1,5"
PURE_AXIS = "3,4"
POSITIVE_RESIDUAL = ("1,3", "1,4", "2,3", "2,4", PURE_AXIS)
NEGATIVE_RESIDUAL = ("1,2", "2,5", "3,5", "4,5")


def source(name):
    return ROOT / f"ch39-{name}.py"


def rational(numerator, denominator=1):
    return arb(fmpq(numerator, denominator))


def bounds(value, scale):
    lower = int((value * scale).lower().floor().unique_fmpz())
    upper = int((value * scale).upper().ceil().unique_fmpz())
    assert rational(lower, scale) <= value <= rational(upper, scale)
    return [lower, upper]


def weight_multiplicities(representations):
    signed = {}
    for name, hypercharge, weak_weights, colors in representations:
        assert all((hypercharge + weak) % 2 == 0 for weak in weak_weights)
        signed[name] = [(hypercharge + weak)//2 for weak in weak_weights for _ in range(colors)]
    absolute = Counter(abs(power) for powers in signed.values() for power in powers)
    assert absolute == {0: 3, 1: 7, 2: 4, 3: 1}
    return signed, absolute


def face_derivatives(sine, cosine, one_plus_cosine):
    return (
        4*sine*one_plus_cosine*(1 + 3*cosine),
        4*one_plus_cosine*(9*cosine**2 - cosine - 4),
        -4*sine*(27*cosine**2 + 16*cosine - 5),
    )


def derivatives(pairs, turns, quarter):
    """Return gradient, Hessian and symmetric third partials in radians."""
    u, v = (2*arb.pi()*x for x in turns)
    result = {}
    for plane, modes in pairs.items():
        first = [arb(0) for _ in range(2)]
        second = [arb(0) for _ in range(3)]
        third = [arb(0) for _ in range(4)]
        for p, q, count in modes:
            if (p, q) == (0, 0):
                continue
            if plane == PURE_AXIS:
                assert (p, q, count) == (0, 2, 128)
                # Half the deviation of the face angle from the odd multiple of pi.
                sine_half, cosine_half = (2*arb.pi()*(turns[1] - quarter)).sin_cos()
                assert cosine_half > 0 and 1 - 3*sine_half**2 > 0
                one_plus_cosine = 2*sine_half**2
                sine = -2*sine_half*cosine_half
                cosine = one_plus_cosine - 1
                _, f2, f3 = face_derivatives(sine, cosine, one_plus_cosine)
                f1 = 32*sine_half**3*cosine_half*(1 - 3*sine_half**2)
            else:
                sine, cosine = (p*u + q*v).sin_cos()
                f1, f2, f3 = face_derivatives(sine, cosine, 1 + cosine)
            for order, partials, value in ((1, first, f1), (2, second, f2), (3, third, f3)):
                for j in range(order + 1):
                    partials[j] += count*p**(order-j)*q**j*value
        result[plane] = (first, second, third)
    return result


def mix(weights, data, order):
    return [
        sum(weight*data[plane][order-1][j] for plane, weight in weights.items())
        for j in range(order + 1)
    ]


def determinant(hessian):
    h11, h12, h22 = hessian
    return h11*h22 - h12**2


def stationary_weights(data, positive, negative, epsilon):
    """Solve the gradient equations and normalization for three weights."""
    a, b = data[PIVOT][0]
    residual = {plane: d[0][1] - (b/a)*d[0][0] for plane, d in data.items() if plane != PIVOT}
    mass = {plane: 1 - data[plane][0][0]/a for plane in residual}
    free = {plane: epsilon for plane in residual if plane not in (positive, negative)}
    mass_rhs = 1 - sum(mass[plane]*weight for plane, weight in free.items())
    residual_rhs = -sum(residual[plane]*weight for plane, weight in free.items())
    det = mass[negative]*residual[positive] - mass[positive]*residual[negative]
    assert det > 0, (positive, negative, "linear determinant", det)
    free[positive] = (mass[negative]*residual_rhs - residual[negative]*mass_rhs)/det
    free[negative] = (residual[positive]*mass_rhs - mass[positive]*residual_rhs)/det
    free[PIVOT] = -sum(data[plane][0][0]*weight for plane, weight in free.items())/a
    active = {plane: weight for plane, weight in free.items() if weight != 0}
    assert all(weight > 0 for weight in active.values()), (positive, negative, active)
    assert sum(active.values()).contains(1)
    assert all(coordinate.contains(0) for coordinate in mix(active, data, 1))
    return active


def mixing_certificate(data):
    a, b = data[PIVOT][0]
    assert a < 0
    residual = {
        plane: g[1] - (b/a)*g[0] for plane, (g, _, _) in data.items() if plane != PIVOT
    }
    assert all(residual[plane] > 0 for plane in POSITIVE_RESIDUAL)
    assert all(residual[plane] < 0 for plane in NEGATIVE_RESIDUAL)
    positive_x_on_balance = {
        plane: data[plane][0][0] + r/10 for plane, r in residual.items()
    }
    assert min(value.lower() for value in positive_x_on_balance.values()) > 0
    equal_x = sum(row[0][0] for row in data.values())/10
    assert equal_x > 0

    # Every stationary mixture is a convex combination of the 20 three-plane vertices.
    # For H11<0 the Schur complement H22 + H12^2/(-H11) is convex in H.
    direction_x = rational(-1, 5).union(rational(1, 5))
    vertex_rows = {}
    for positive, negative in product(POSITIVE_RESIDUAL, NEGATIVE_RESIDUAL):
        weights = stationary_weights(data, positive, negative, arb(0))
        h11, h12, h22 = mix(weights, data, 2)
        assert h11 < 0
        schur = h22 - h12**2/h11
        null_slope = -h12/h11
        t111, t112, t122, t222 = mix(weights, data, 3)
        cubic = ((t111*direction_x + 3*t112)*direction_x + 3*t122)*direction_x + t222
        assert abs(null_slope) < rational(1, 5), (positive, negative, null_slope)
        if positive == PURE_AXIS:
            assert 0 < schur < 7 and cubic > 500, (negative, schur, cubic)
        else:
            assert schur < -200 and cubic > -10000, (positive, negative, schur, cubic)
        vertex_rows[f"{positive}|{negative}"] = {
            "schur_e3": bounds(schur, 10**3),
            "null_slope_e6": bounds(null_slope, 10**6),
            "third_along_v1_in_plus_minus_1_over_5_v2_1_e3": bounds(cubic, 10**3),
        }
    # A singular stationary mixture can have at most 7/207 of its vertex mass
    # in the group with negative Schur complement. Its null cubic is positive.
    singular_cubic_lower = Fraction(500) - Fraction(7, 207)*(500 + 10000)
    assert singular_cubic_lower > 0

    witnesses = {}
    for kind, positive in (("strict_maximum", "1,3"), ("saddle", PURE_AXIS)):
        free_weight = rational(1, 10**6)
        weights = stationary_weights(data, positive, "1,2", free_weight)
        assert len(weights) == 10
        hessian = mix(weights, data, 2)
        det = determinant(hessian)
        assert hessian[0] < 0
        if kind == "saddle":
            assert hessian[2] > 0 and det < 0, (hessian, det)
        else:
            assert det > 0, (hessian, det)
        witnesses[kind] = {
            "solved_planes": [positive, "1,2", PIVOT],
            "other_weights_exact": "1/1000000",
            "weights_e12": {plane: bounds(weight, 10**12) for plane, weight in weights.items()},
            "hessian_11_12_22_e3": [bounds(value, 10**3) for value in hessian],
            "hessian_determinant_e3": bounds(det, 10**3),
        }
    return {
        "positive_residual_planes": POSITIVE_RESIDUAL,
        "negative_residual_planes": NEGATIVE_RESIDUAL,
        "residual_by_plane_e6": {plane: bounds(r, 10**6) for plane, r in residual.items()},
        "a_plus_residual_over_10_by_plane_e6": {
            plane: bounds(value, 10**6) for plane, value in positive_x_on_balance.items()
        },
        "equal_weight_first_gradient_e3": bounds(equal_x, 10**3),
        "vertices": vertex_rows,
        "singular_hessian_cubic_strict_lower": str(singular_cubic_lower),
        "positive_weight_witnesses": witnesses,
    }


def certify_region(pairs, turns, number, mixing_subboxes=()):
    quarter = rational(3 if number == 99596 else 1, 4)
    data = derivatives(pairs, turns, quarter)
    assert data[PURE_AXIS][0][0] == 0 and data[PURE_AXIS][1][:2] == [0, 0]
    assert all(row[1][0] < 0 for plane, row in data.items() if plane != PURE_AXIS)
    assert data[PURE_AXIS][1][2] > 0
    sign = -1 if number == 99596 else 1
    assert sign*data[PURE_AXIS][0][1] > 0
    result = {
        "hessian_11_by_plane_e3": {plane: bounds(row[1][0], 10**3) for plane, row in data.items()},
        "plane_34_second_gradient_e9": bounds(data[PURE_AXIS][0][1], 10**9),
        "plane_34_hessian_22_e3": bounds(data[PURE_AXIS][1][2], 10**3),
    }
    if mixing_subboxes:
        result["stationary_mixing_subboxes"] = [
            {
                "endpoints_over_1e6": ends,
                "stationary_mixing": mixing_certificate(
                    derivatives(pairs, tuple(rational(lo, 10**6).union(rational(hi, 10**6))
                                             for lo, hi in ends), quarter)
                ),
            }
            for ends in mixing_subboxes
        ]
    elif number == 91038:
        result["stationary_mixing"] = mixing_certificate(data)
    else:
        projections = {plane: sign*(g[0] + g[1]/4) for plane, (g, _, _) in data.items()}
        assert all(value > 0 for value in projections.values())
        result["separator_direction"] = [str(sign), str(Fraction(sign, 4))]
        result["gradient_projections_by_plane_e6"] = {
            plane: bounds(value, 10**6) for plane, value in projections.items()
        }
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    for name, digest in SOURCE_SHA256.items():
        assert sha256(source(name).read_bytes()).hexdigest() == digest, name
    prior = run_path(str(source("plaquette-plane-stiffness-stationarity")))
    low = prior["load"]("ch39-magnetic-action-low-energy-density.py")
    density = prior["load"]("ch39-raw-mirror-gauge-density-at-99596.py")
    square = low["load"]("ch39-prime-response-magnetic-fourth-moment.py")
    magnetic = low["load"]("ch39-fifth-root-index-torus.py")
    heights = density["load"]("squared-tower-five-representations")
    hardy_z = heights["load"]("four-high-magnetic-targets")["hardy_z"]
    pairs, _, edge_digest = prior["square_coefficients"](square, magnetic)
    signed, multiplicities = weight_multiplicities(heights["REPRESENTATIONS"])
    slopes = tuple(speed/(2*arb.pi()) for speed in square["clocks"]())
    x_ends = density["BOXES"][density["TARGET"]]
    x_divisor = density["DIVISOR"]
    x_widths = [Fraction(hi-lo, x_divisor) for lo, hi in x_ends]
    x_area = x_widths[0]*x_widths[1]
    assert x_divisor == 2**24 and x_area == Fraction(9, 2**48)
    targets = {}
    for number, (ends, _) in prior["TARGETS"].items():
        point_height, guard = heights["height_certificate"](number, hardy_z)
        cut = guard["cut_ticks"]
        height_scale = heights["HEIGHT_SCALE"]
        height_box = rational(cut[0], height_scale).union(rational(cut[1], height_scale))
        lifted = [height_box*slope for slope in slopes]
        integer_parts = [int(angle.floor().unique_fmpz()) for angle in lifted]
        guard_phase = [angle-n for angle, n in zip(lifted, integer_parts, strict=True)]
        point_phase = [
            point_height*slope-n for slope, n in zip(slopes, integer_parts, strict=True)
        ]
        assert all(outer.contains(inner) for outer, inner in zip(guard_phase, point_phase, strict=True))
        prior["verify_interior"](guard_phase, ends, prior["BOX_SCALE"])
        box = prior["rectangle"](ends, prior["BOX_SCALE"])
        mixing_subboxes = ()
        if number == 91038:
            grid = []
            for lo, hi in ends:
                cuts = range(lo, hi+1, 50)
                assert cuts[-1] == hi
                grid.append(tuple(pairwise(cuts)))
            mixing_subboxes = tuple(product(*grid))
        targets[number] = {
            "height_guard_ticks_over_2_to_24": cut,
            "height_guard_counts": guard["counts"],
            "height_guard_hardy_z_signs": guard["hardy_z_signs"],
            "clock_integer_parts": integer_parts,
            "certified_actual_phase_turns_e15": [bounds(x, 10**15) for x in point_phase],
            "closed_box_endpoints_over_1e6": ends,
            "actual_point": certify_region(pairs, point_phase, number),
            "full_closed_box": certify_region(pairs, box, number, mixing_subboxes),
        }
        if number == density["TARGET"]:
            assert (cut, guard["counts"], guard["hardy_z_signs"]) == density["ZERO_GUARDS"][number]
            prior["verify_interior"](guard_phase, x_ends, x_divisor)
            x_box = prior["rectangle"](x_ends, x_divisor)
            prior["verify_interior"](x_box, ends, prior["BOX_SCALE"])
            raw_box = certify_region(pairs, x_box, number)
    print(json.dumps({
        "public_pin": PIN,
        "source_sha256": SOURCE_SHA256,
        "edge_sha256": edge_digest,
        "signed_standard_line_powers": signed,
        "absolute_line_power_counts": multiplicities,
        "targets": targets,
        "raw_mirror_X": {
            "fixed_reference": density["REFERENCE"],
            "endpoints_over_2_to_24": x_ends,
            "haar_measure": str(x_area),
            **raw_box,
        },
    }, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
