"""Certify a whole-arc distance from a witness in each aligned Hopf pair."""

from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def certify_arc(constant, cosine, sine, length, threshold):
    """Enclose an entire trigonometric arc by adaptive interval subdivision."""
    if constant + (cosine**2 + sine**2).sqrt() < threshold:
        return True

    def cover(left, right, depth):
        angle = length * left.union(right)
        value = constant + cosine * angle.cos() + sine * angle.sin()
        if value < threshold:
            return True
        if value > threshold or depth == 18:
            return False
        middle = (left + right) / 2
        return cover(left, middle, depth + 1) and cover(middle, right, depth + 1)

    return cover(arb(0), arb(1), 0)


def point_at(arc, fraction):
    center, cosine, sine, length = arc
    angle = length * fraction
    c, s = angle.cos(), angle.sin()
    return tuple(a + b * c + d * s for a, b, d in zip(center, cosine, sine))


def certify_cover(source_arcs, target_arcs, dot, threshold):
    """Cover the source by balls centered at actual points of the target."""
    choices = []
    for arc in target_arcs:
        for index in range(97):
            point = point_at(arc, arb(index) / 96)
            choices.append((point, tuple(float(value.mid()) for value in point)))

    def cover(arc, left, right, depth):
        middle = (left + right) / 2
        midpoint = point_at(arc, middle)
        estimate = tuple(float(value.mid()) for value in midpoint)
        target, _ = max(choices, key=lambda record: dot(estimate, record[1]))
        center, cosine, sine, length = arc
        angle = length * left.union(right)
        bound = dot(target, center) + dot(target, cosine) * angle.cos() + dot(target, sine) * angle.sin()
        if bound > threshold:
            return True
        if depth == 17 or dot(target, midpoint) < threshold:
            return False
        return cover(arc, left, middle, depth + 1) and cover(arc, middle, right, depth + 1)

    return all(cover(arc, arb(0), arb(1), 0) for arc in source_arcs)


def main():
    ctx.prec = 160
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    dot, multiply, conjugate = (turns[key] for key in ("dot", "multiply", "conjugate"))
    threshold = 1 - arb(".8117")**2 / 2
    cover_threshold = 1 - arb(".812")**2 / 2
    comparisons = 0
    upper_pair = None

    def hopf(point):
        image = multiply(multiply(point, turns["AXIS"]), conjugate(point))[1:]
        return tuple(value / dot(point, point) for value in image)

    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, turns["T"], domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        short, long = registry["matched_routes"](turns, root)

        @cache
        def arcs(route):
            points = tuple(source["point"](vertex, slope) for vertex in route)
            result = []
            for start, end in zip(points, points[1:]):
                current = hopf(start)
                axis = multiply(end, conjugate(start))[1:]
                axis = tuple(component / dot(axis, axis).sqrt() for component in axis)
                center = tuple(dot(axis, current) * component for component in axis)
                cosine = tuple(value - base for value, base in zip(current, center))
                length = (dot(start, end) / (dot(start, start) * dot(end, end)).sqrt()).acos()
                assert 0 < length < arb.pi() / 2
                result.append((center, cosine, cross(axis, current), 2 * length))
            return tuple(result)

        @cache
        def witnesses(route):
            order = ((2, 0), (0, 6), (0, 5), (2, 3), (0, 4), (2, 4), (0, 7), (2, 2))
            values = []
            for j, n in order:
                values.append(point_at(arcs(route)[j], arb(n) / 8))
            return tuple(values)

        for key, one_turn_routes in short.items():
            assert key[0].is_zero
            for a in one_turn_routes:
                assert a[0] == turns["START"] and turns["hopf_key"](a[-1], factor) == key
                assert turns["overlap"](a[-1], a[-1]) == turns["SCALE"]
                start, end = (hopf(source["point"](vertex, slope)) for vertex in (a[0], a[-1]))
                normal = cross(start, end)
                norm = dot(normal, normal).sqrt()
                assert norm > arb(".99")
                normal = tuple(value / norm for value in normal)
                for b in long[key]:
                    assert b[0] == turns["START"] and turns["hopf_key"](b[-1], factor) == key
                    assert turns["overlap"](b[-1], b[-1]) == turns["SCALE"]
                    for sign in (0, 2):
                        def separated(witness):
                            normal_component = sign * dot(witness, normal)
                            reflected = tuple(value - normal_component * axis
                                              for value, axis in zip(witness, normal))
                            return all(certify_arc(dot(reflected, center), dot(reflected, cosine),
                                                   dot(reflected, sine), length, threshold)
                                       for center, cosine, sine, length in arcs(a))

                        assert any(map(separated, witnesses(b))), (coefficients, a, b, sign)
                        comparisons += 1
                    if upper_pair is None:
                        a_arcs, b_arcs = arcs(a), arcs(b)
                        if (certify_cover(a_arcs, b_arcs, dot, cover_threshold)
                                and certify_cover(b_arcs, a_arcs, dot, cover_threshold)):
                            upper_pair = (coefficients, a, b)
    assert comparisons == 256
    assert upper_pair is not None
    print("PASS: 128 matched pairs, both endpoint-preserving alignments, distance > .8117.")
    print("PASS: a particular identity-aligned pair has Hausdorff distance < .812.")
    print("Upper witness phase and raw vertices:", upper_pair)


if __name__ == "__main__":
    main()
