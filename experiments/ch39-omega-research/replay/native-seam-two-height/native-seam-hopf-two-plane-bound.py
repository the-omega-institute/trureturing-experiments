"""Verify separation of each native two-turn Hopf image from any two planes."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def legs(route, source, turns, slope):
    dot, multiply, conjugate = (turns[key] for key in ("dot", "multiply", "conjugate"))
    points = [source["point"](vertex, slope) for vertex in route]
    result = []
    for start, end in zip(points, points[1:]):
        raw_axis = multiply(end, conjugate(start))[1:]
        axis_norm = dot(raw_axis, raw_axis).sqrt()
        normal = tuple(component / axis_norm for component in raw_axis)
        start_norm = dot(start, start)
        image = tuple(value / start_norm
                      for value in multiply(multiply(start, turns["AXIS"]), conjugate(start))[1:])
        height = dot(normal, image)
        radius = (1 - height**2).sqrt()
        length = (dot(start, end) / (start_norm * dot(end, end)).sqrt()).acos()
        assert 0 < length < arb.pi() / 2 and radius > 0
        # The minimum width of any three quarter-spaced samples is at least 2*width.
        width = radius * (length / 4).sin()**2
        center = tuple(height * component for component in normal)
        result.append((normal, width, center, subtract(image, center), cross(normal, image), length))
    return result


def sample(leg, angle):
    _, _, center, cosine, sine, _ = leg
    c, s = angle.cos(), angle.sin()
    return tuple(m + a * c + b * s for m, a, b in zip(center, cosine, sine))


def tetrahedron_half_width(points, dot):
    """Use the facet normals of the tetrahedron's difference body."""
    a, b, c, d = points
    ab, ac, ad = (subtract(point, a) for point in (b, c, d))
    bc, bd, cd = subtract(c, b), subtract(d, b), subtract(d, c)
    axes = (cross(ab, ac), cross(ab, ad), cross(ac, ad), cross(bc, bd),
            cross(ab, cd), cross(ac, bd), cross(ad, bc))
    volume = abs(dot(ab, axes[2]))
    if not volume > 0:
        return arb(0)
    # For each candidate axis, the unnormalized projection range is the determinant.
    return volume / (2 * max(dot(axis, axis).upper() for axis in axes).sqrt())


def partition_bound(route_legs, dot):
    subdivisions = 5
    samples = [sample(leg, 2 * index * leg[-1] / subdivisions)
               for leg in route_legs for index in range(subdivisions)]
    samples.append(sample(route_legs[-1], 2 * route_legs[-1][-1]))
    count = len(samples)
    widths = [arb(0)] * (1 << count)
    for indices in combinations(range(count), 4):
        mask = sum(1 << index for index in indices)
        widths[mask] = tetrahedron_half_width(tuple(samples[index] for index in indices), dot).lower()
    for index in range(count):
        # Max-subset transform: store the strongest tetrahedron in each color class.
        bit = 1 << index
        for mask in range(len(widths)):
            if mask & bit and widths[mask ^ bit] > widths[mask]:
                widths[mask] = widths[mask ^ bit]
    full = len(widths) - 1
    return min(max(widths[mask], widths[full ^ mask]) for mask in range(1, full + 1, 2))


def main():
    ctx.prec = 176
    arc_tolerance = arb(".02023")
    partition_tolerance = arb(".05573")
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    dot = turns["dot"]
    route_count = 0
    matched_count = 0
    limiting_tolerance = None
    partition_tolerances = []
    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, turns["T"], domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        shorts, longs = registry["matched_routes"](turns, root)
        matched_count += sum(len(routes) * len(longs[key]) for key, routes in shorts.items())
        assert all(len(route) == 3 for routes in shorts.values() for route in routes)
        phase_routes = {route for key in shorts for route in longs[key]}
        route_count += len(phase_routes)
        for route in sorted(phase_routes):
            route_legs = legs(route, source, turns, slope)
            assert len(route_legs) == 3
            partition_tolerances.append(partition_bound(route_legs, dot))
            for first_leg, second_leg in combinations(route_legs, 2):
                first, first_width = first_leg[:2]
                second, second_width = second_leg[:2]
                cosine = abs(dot(first, second))
                assert cosine < 1
                sine = (1 - cosine**2).sqrt()
                # Weighted distance to two unoriented axes at their optimal intermediate angle.
                threshold = first_width * second_width * sine / (
                    first_width**2 + second_width**2 + 2 * first_width * second_width * cosine
                ).sqrt()
                assert threshold > arc_tolerance
                if limiting_tolerance is None or threshold.lower() < limiting_tolerance.lower():
                    limiting_tolerance = threshold
    assert matched_count == 128
    assert route_count == 16 and min(partition_tolerances) > partition_tolerance
    print(f"PASS: {route_count} two-turn routes across all {matched_count} matched pairs.")
    print(f"Limiting two-plane tolerance (lower envelope): {limiting_tolerance.lower()}.")
    print(f"Limiting 16-sample partition tolerance: {min(partition_tolerances)}.")


if __name__ == "__main__":
    main()
