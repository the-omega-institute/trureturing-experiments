"""Check the first crossing of a common-endpoint chord on the literal routes."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def profiles(route, slope, source, turns):
    dot, multiply, conjugate = (turns[key] for key in ("dot", "multiply", "conjugate"))
    points = [source["point"](vertex, slope) for vertex in route]

    def hopf(point):
        image = multiply(multiply(point, turns["AXIS"]), conjugate(point))[1:]
        return tuple(value / dot(point, point) for value in image)

    endpoint = hopf(points[-1])
    for start, finish in zip(points, points[1:]):
        axis = multiply(finish, conjugate(start))[1:]
        axis = tuple(value / dot(axis, axis).sqrt() for value in axis)
        current = hopf(start)
        cross = tuple(axis[j] * current[k] - axis[k] * current[j]
                      for j, k in ((1, 2), (2, 0), (0, 1)))
        length = (dot(start, finish) / (dot(start, start) * dot(finish, finish)).sqrt()).acos()

        def harmonic(direction):
            center = dot(axis, current) * dot(axis, direction)
            return center, dot(current, direction) - center, dot(cross, direction)

        yield length, harmonic((1, 0, 0)), harmonic(endpoint)


def check_route(route, slope, source, turns, allowed_heights):
    lower, upper = arb(".15"), arb(".17")
    samples = 1000
    checked = 0
    for leg_index, (length, height, endpoint) in enumerate(profiles(route, slope, source, turns)):
        if leg_index == 0:
            assert (1 - endpoint[0] - endpoint[1]) / 2 > upper
        for index in range(samples):
            fraction = (arb(index) / samples).union(arb(index + 1) / samples)
            angle = 2 * length * fraction
            harmonics = (1, angle.cos(), angle.sin())
            chord = (1 - sum(x * y for x, y in zip(endpoint, harmonics))) / 2
            # At this cell the reported clock is already below the target.
            # A continuous report starting above it has crossed earlier.
            if chord < lower:
                assert checked > 0
                return checked
            if not chord > upper:
                value = sum(x * y for x, y in zip(height, harmonics))
                assert any(low < value < high for low, high in allowed_heights), value
                checked += 1
    raise AssertionError("No certified first crossing")


def main():
    ctx.prec = 160
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    one_turn_bounds = tuple((arb(low), arb(high)) for low, high in (
        ("-.751596", "-.670439"), ("-.373444", "-.346846"), (".656886", ".706137")
    ))
    two_turn_bounds = tuple((arb(low), arb(high)) for low, high in (
        ("-.622865", "-.603072"), ("-.251453", "-.242545")
    ))
    height_error = arb(".02378")
    for one_low, one_high in one_turn_bounds:
        for two_low, two_high in two_turn_bounds:
            assert (one_low - two_high).max(two_low - one_high) > 2 * height_error

    matched_count = 0
    candidate_cells = 0
    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, turns["T"], domain=QQ).monic()
        root, = turns["real_roots"](factor)
        slope = source["cubic_root"](coefficients)
        short, long = registry["matched_routes"](turns, root)
        assert short.keys() <= long.keys()
        for key, shorter_routes in short.items():
            matched_count += len(shorter_routes) * len(long[key])
            for routes, bounds in ((shorter_routes, one_turn_bounds), (long[key], two_turn_bounds)):
                for route in routes:
                    assert turns["hopf_key"](route[-1], factor) == key
                    assert turns["overlap"](route[-1], route[-1]) == turns["SCALE"]
                    candidate_cells += check_route(route, slope, source, turns, bounds)
    assert matched_count == 128
    print(f"PASS: first projected overlap crossing in all {matched_count} matched pairs "
          f"({candidate_cells} possible trigger cells).")
    print("PASS: chord error .01 and a single height error .02378 allow forward classification.")


if __name__ == "__main__":
    main()
