"""Certify rank-two separation and native rank-one range and retiming distances."""

from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def derivative_at_end(leg):
    _, _, _, cosine, sine, length = leg
    angle = 2 * length
    return -cosine[0] * angle.sin() + sine[0] * angle.cos()


def minimum_height(leg):
    _, _, center, cosine, sine, length = leg
    angle = arb.atan2(-sine[0], -cosine[0])
    if angle < 0:
        angle += 2 * arb.pi()
    assert 0 < angle < 2 * length
    assert sine[0] < 0 < derivative_at_end(leg)
    return center[0] - (cosine[0]**2 + sine[0]**2).sqrt()


def main():
    ctx.prec = 176
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
        spatial = run_path(str(ROOT / "native-seam-hopf-two-plane-bound.py"))
        witnesses = run_path(str(ROOT / "native-seam-hopf-spatial-witness.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    assert turns["AXIS"] == (0, 1, 0, 0)
    dot = turns["dot"]
    radial_gaps, lifted_bounds = [], []
    height_collisions = 0
    retiming_equal_ranges, retiming_distinct_ranges = [], []
    for coefficients in registry["PHASES"]:
        parameter = turns["T"]
        factor = Poly.from_list(coefficients, parameter, domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        shorts, longs = registry["matched_routes"](turns, root)
        u = parameter if coefficients == registry["PHASES"][0] else (1 - parameter) / (1 + parameter)

        def reduce(expression):
            return registry["reduce_rational"](expression, factor)

        assert reduce(2 * u**3 + u**2 + 2 * u - 1).is_zero
        common = tuple(map(reduce, (-(6 * u**2 + u + 2) / 11,
                                    (34 - 16 * u - 30 * u**2) / 121)))
        lower = tuple(map(reduce, ((2 * u**2 - 5 * u + 1) / 8,
                                   (26 * u**2 + 19 * u + 15) / 32)))
        final = tuple(map(reduce, (u**2 / 2 + u / 4, ((2 * u + 1) / 4)**2)))

        def height_invariants(leg):
            signature = source["signature"](leg, parameter)
            return tuple(map(reduce, signature[:2]))

        @cache
        def profile(route):
            route_legs = spatial["legs"](route, source, turns, slope)
            widths = []
            for _, _, center, cosine, _, length in route_legs:
                latitude = dot(center, center).sqrt()
                radius = dot(cosine, cosine).sqrt()
                # Nine equally spaced points force a triple on one of four lifted planes.
                half_width = radius * (length / 8).sin()**2
                widths.append((latitude, half_width))

            # Every registered route starts at native height one on the unit sphere.
            assert route[0] == turns["START"]
            start = source["point"](route[0], parameter)
            assert start[2:] == (0, 0)
            assert derivative_at_end(route_legs[0]) < 0
            minimum = minimum_height(route_legs[1])
            for _, _, center, cosine, sine, length in route_legs[:1] + route_legs[2:]:
                assert witnesses["certify_arc"](-center[0], -cosine[0], -sine[0],
                                                2 * length, -minimum)
            exact = height_invariants(route[1:3])
            # The final junction of a two-turn path and both final endpoints are at height zero.
            for vertex in route[2:]:
                a, b, c, d = source["point"](vertex, parameter)
                assert reduce(a**2 + b**2 - c**2 - d**2).is_zero
            last_minimum = None
            if len(route_legs) == 3:
                assert exact == common and height_invariants(route[2:4]) == final
                last_minimum = minimum_height(route_legs[2])
            else:
                assert exact in (common, lower)
            return widths, minimum, exact, last_minimum

        for key, one_turn_routes in shorts.items():
            for short in one_turn_routes:
                short_widths, short_minimum, short_invariants, _ = profile(short)
                short_latitudes = [latitude for latitude, _ in short_widths]
                assert len(short_latitudes) == 2
                for long in longs[key]:
                    long_widths, long_minimum, long_invariants, last_minimum = profile(long)
                    drawdown_error = -last_minimum / 2
                    assert long_minimum < -drawdown_error < 0 and short_minimum < -drawdown_error
                    if short_invariants == long_invariants:
                        height_collisions += 1
                        retiming_equal_ranges.append(drawdown_error)
                    else:
                        range_error = abs(short_minimum - long_minimum)
                        assert range_error > drawdown_error
                        retiming_distinct_ranges.append(range_error)
                    gaps, bounds = [], []
                    for latitude, half_width in long_widths:
                        gap = min(abs(latitude - other).lower() for other in short_latitudes)
                        gaps.append(gap)
                        bounds.append((gap * half_width / (half_width + arb(2).sqrt())).lower())
                    radial_gaps.append(max(gaps))
                    lifted_bounds.append(max(bounds))

    assert len(lifted_bounds) == 128
    assert min(radial_gaps) > arb(".148")
    lifted = min(lifted_bounds)
    projected = lifted**2 / (1 + (1 + lifted**2).sqrt())
    assert projected > arb("4.88e-6")
    assert height_collisions == 64
    print("PASS: 128 matched pairs; unmatched absolute latitude gap > .148.")
    print(f"A uniform lower bound for directed projected distance is {projected.lower()}.")
    print(f"PASS: {height_collisions} exact native height-range collisions.")
    for values, lo, hi in ((retiming_equal_ranges, ".13665058", ".13665060"),
                           (retiming_distinct_ranges, ".23691490", ".23691494")):
        assert len(values) == 64 and all(arb(lo) < value < arb(hi) for value in values)
        print(f"PASS: 64 native height retiming distances in ({lo}, {hi}).")


if __name__ == "__main__":
    main()
