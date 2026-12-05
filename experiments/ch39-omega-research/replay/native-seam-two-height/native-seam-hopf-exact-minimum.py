"""Exact minimum of the matched Hopf-image Hausdorff distances."""

from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ, Rational


ROOT = Path(__file__).resolve().parent


def restrict(arc, left, right):
    center, cosine, sine, length = arc
    angle = left * length
    c, s = angle.cos(), angle.sin()
    return (center, tuple(a * c + b * s for a, b in zip(cosine, sine)),
            tuple(b * c - a * s for a, b in zip(cosine, sine)), (right - left) * length)


def verify_minimizer(short, long, witness, dot, point_at, certify_arc, certify_cover, support):
    first, active = short
    assert certify_arc(*(dot(witness, vector) for vector in first[:3]), first[3], support)
    center, cosine, sine, length = active
    b, c = dot(witness, cosine), dot(witness, sine)
    amplitude = (b**2 + c**2).sqrt()
    assert c > 0
    phase = arb.atan2(c, b)
    assert 0 < phase < length
    nearest = tuple(a + (x * b + y * c) / amplitude
                    for a, x, y in zip(center, cosine, sine))

    cut = arb(1) / 16
    before, after = long[1], long[2]
    for leg, interval, direction in (
        (before, (1 - cut).union(arb(1)), -1),
        (after, arb(0).union(cut), 1),
    ):
        angle = interval * leg[3]
        derivative = -dot(nearest, leg[1]) * angle.sin() + dot(nearest, leg[2]) * angle.cos()
        assert direction * derivative > 0
    assert all((x - y).contains(0) for x, y in zip(point_at(before, arb(1)), witness))
    assert all((x - y).contains(0) for x, y in zip(point_at(after, arb(0)), witness))
    assert certify_cover((long[0], restrict(before, arb(0), 1 - cut),
                          restrict(after, cut, arb(1))), short, dot, support)
    assert certify_cover(short, long, dot, support)


def main():
    ctx.prec = 176
    witness_replay = run_path(str(ROOT / "native-seam-hopf-spatial-witness.py"))
    cross, point_at, certify_arc, certify_cover = (
        witness_replay[key] for key in ("cross", "point_at", "certify_arc", "certify_cover"))
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    dot, multiply, conjugate = (turns[key] for key in ("dot", "multiply", "conjugate"))
    parameter = turns["T"]
    u = source["cubic_root"](registry["PHASES"][0])
    support = -u**2 / 2 - u / 4 + (17 - 8 * u - 20 * u**2).sqrt() / 4
    distance = (2 - 2 * support).sqrt()
    assert arb(".81176") < distance < arb(".81178") < arb(".82")
    strict = 0
    minimizing = []

    for phase in registry["PHASES"]:
        factor = Poly.from_list(phase, parameter, domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](phase)
        short_routes, long_routes = registry["matched_routes"](turns, root)
        canonical = parameter if phase == registry["PHASES"][0] else (1 - parameter) / (1 + parameter)

        def reduce(expression):
            return registry["reduce_rational"](expression, factor)

        assert reduce(2 * canonical**3 + canonical**2 + 2 * canonical - 1).is_zero
        canonical_value = slope if canonical == parameter else (1 - slope) / (1 + slope)
        assert arb(1) / 3 < canonical_value < arb(1) / 2

        def hopf(point):
            image = multiply(multiply(point, turns["AXIS"]), conjugate(point))[1:]
            return tuple(x / dot(point, point) for x in image)

        @cache
        def arcs(route):
            points = tuple(source["point"](vertex, slope) for vertex in route)
            result = []
            for start, end in zip(points, points[1:]):
                current = hopf(start)
                axis = multiply(end, conjugate(start))[1:]
                norm = dot(axis, axis).sqrt()
                axis = tuple(x / norm for x in axis)
                center = tuple(dot(axis, current) * x for x in axis)
                cosine = tuple(x - a for x, a in zip(current, center))
                length = (dot(start, end) / (dot(start, start) * dot(end, end)).sqrt()).acos()
                assert 0 < length < arb.pi() / 2
                result.append((center, cosine, cross(axis, current), 2 * length))
            return tuple(result)

        @cache
        def witness_points(route):
            settings = ((2, 0), (0, 6), (0, 5), (2, 3), (0, 4), (2, 4), (0, 7), (2, 2))
            return tuple(point_at(arcs(route)[leg], arb(fraction) / 8)
                         for leg, fraction in settings)

        for key, shorts in short_routes.items():
            assert key[0].is_zero
            for short in shorts:
                start, end = (hopf(source["point"](v, slope)) for v in (short[0], short[-1]))
                normal = cross(start, end)
                norm = dot(normal, normal).sqrt()
                assert norm > arb(".99")
                normal = tuple(x / norm for x in normal)
                for long in long_routes[key]:
                    for route in (short, long):
                        assert route[0] == turns["START"]
                        assert turns["hopf_key"](route[-1], factor) == key
                        assert turns["overlap"](route[-1], route[-1]) == turns["SCALE"]
                    for sign in (0, 2):
                        def strictly_separated(point):
                            component = sign * dot(point, normal)
                            mapped = tuple(x - component * n for x, n in zip(point, normal))
                            return all(certify_arc(*(dot(mapped, vector) for vector in arc[:3]),
                                                   arc[3], 1 - arb(".82")**2 / 2)
                                       for arc in arcs(short))

                        if any(map(strictly_separated, witness_points(long))):
                            strict += 1
                            continue
                        assert sign == 0
                        p, q, w = (source["point"](v, parameter)
                                   for v in (short[-2], short[-1], long[-2]))
                        axis = multiply(q, conjugate(p))[1:]
                        norm_squared = dot(axis, axis)
                        a, b = (dot(axis, hopf(v)) for v in (p, w))
                        assert reduce(a * b / norm_squared) == reduce(-canonical**2 / 2 - canonical / 4)
                        assert reduce((1 - a**2 / norm_squared) * (1 - b**2 / norm_squared)) == reduce(
                            Rational(17, 16) - canonical / 2 - 5 * canonical**2 / 4)
                        actual_witness = hopf(source["point"](long[-2], slope))
                        verify_minimizer(arcs(short), arcs(long), actual_witness, dot,
                                         point_at, certify_arc, certify_cover, support)
                        minimizing.append((phase, short, long))

    assert strict + len(minimizing) == 256
    assert len(minimizing) == 32
    assert all(sum(record[0] == phase for record in minimizing) == 16
               for phase in registry["PHASES"])
    print(f"PASS: exact minimum = {distance}.")
    print(f"PASS: {len(minimizing)} identity-aligned minimizers, {strict} cases strictly above .82.")
    print("Representative phase and raw routes:", minimizing[0])


if __name__ == "__main__":
    main()
