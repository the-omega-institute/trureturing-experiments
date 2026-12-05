"""Check terminal overlap loss and the separation when adding overlap back."""

from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent


def chord_extrema(chords):
    maxima = []
    derivatives = []
    for center, cosine, sine, length in chords[:-1]:
        end = center + cosine * length.cos() + sine * length.sin()
        end_derivative = -cosine * length.sin() + sine * length.cos()
        assert abs(sine) > 0 and abs(end_derivative) > 0
        derivatives.append((sine, end_derivative))
        extrema = [center + cosine, end]
        if sine > 0 > end_derivative:
            extrema.append(center + (cosine**2 + sine**2).sqrt())
        maxima.append(arb.max(*extrema[:2]) if len(extrema) == 2 else extrema[2])
    center, cosine, _, _ = chords[-1]
    # The final leg decreases to zero by the acute terminal rotation formula.
    maxima.append(center + cosine)
    maximum = maxima[0]
    for value in maxima[1:]:
        maximum = arb.max(maximum, value)
    return maximum, derivatives


def main():
    ctx.prec = 176
    with redirect_stdout(StringIO()):
        registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
        source = run_path(str(ROOT / "native-seam-height-signatures.py"))
        spatial = run_path(str(ROOT / "native-seam-hopf-two-plane-bound.py"))
        certify_arc = run_path(str(ROOT / "native-seam-hopf-spatial-witness.py"))["certify_arc"]
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    parameter = turns["T"]
    dot, multiply, conjugate = (turns[key] for key in ("dot", "multiply", "conjugate"))

    @cache
    def hopf(vertex):
        point = source["point"](vertex, parameter)
        image = multiply(multiply(point, turns["AXIS"]), conjugate(point))[1:]
        return tuple(value / dot(point, point) for value in image)

    counts = [0, 0]
    projection_witnesses = []
    clock_range_obstructions = 0
    clock_order_obstructions = 0
    for coefficients in registry["PHASES"]:
        factor = Poly.from_list(coefficients, parameter, domain=QQ).monic()
        root, = turns["real_roots"](factor)
        shorts, longs = registry["matched_routes"](turns, root)
        slope = source["cubic_root"](coefficients)
        u = parameter if coefficients == registry["PHASES"][0] else (1 - parameter) / (1 + parameter)

        def reduce(expression):
            return registry["reduce_rational"](expression, factor)

        @cache
        def legs(route):
            return spatial["legs"](route, source, turns, slope)

        @cache
        def chord_data(route):
            path = legs(route)
            last = path[-1]
            endpoint = spatial["sample"](last, 2 * last[-1])
            chords = [((1 - dot(endpoint, center)) / 2, -dot(endpoint, cosine) / 2,
                       -dot(endpoint, sine) / 2, 2 * length)
                      for _, _, center, cosine, sine, length in path]
            maximum, derivatives = chord_extrema(chords)
            return maximum, derivatives, chords

        @cache
        def log_overlap_finite(route):
            last = legs(route)[-1]
            antipode = tuple(-x for x in spatial["sample"](last, 2 * last[-1]))
            return all(certify_arc(dot(antipode, center), dot(antipode, cosine), dot(antipode, sine),
                                   2 * length, arb(1))
                       for _, _, center, cosine, sine, length in legs(route))

        assert reduce(2 * u**3 + u**2 + 2 * u - 1).is_zero
        chords = [reduce((1 + sign * (2 * u**2 + u)) / 2) for sign in (-1, 1)]
        for key, short_routes in shorts.items():
            for route in longs[key]:
                assert log_overlap_finite(route)
                junction, endpoint = map(hopf, route[-2:])
                assert reduce(junction[0]).is_zero and reduce(endpoint[0]).is_zero
                chord = reduce((1 - dot(junction, endpoint)) / 2)
                counts[chords.index(chord)] += len(short_routes)
            for short in short_routes:
                assert log_overlap_finite(short)
                first, final = legs(short)
                assert reduce(hopf(short[-1])[0]).is_zero
                assert spatial["sample"](first, 2 * first[-1])[0] < 0
                assert final[4][0] < 0  # No interior maximum on a sweep shorter than pi.
                end = spatial["sample"](final, 2 * final[-1])
                camera_normal = spatial["cross"]((1, 0, 0), end)
                normal, _, center, *_ = first
                offset = dot(normal, center)
                reflected_normal = tuple(x - 2 * dot(normal, camera_normal) * v
                                         for x, v in zip(normal, camera_normal))
                short_max, short_derivatives, _ = chord_data(short)
                for long in longs[key]:
                    assert all(reduce(a - b).is_zero
                               for a, b in zip(hopf(short[-1]), hopf(long[-1])))
                    long_first = legs(long)[0]
                    candidates = [spatial["sample"](long_first, index * long_first[-1] / 4)
                                  for index in (1, 2, 3, 4)]
                    projection_witnesses.append(max(
                        min(abs(dot(normal, point) - offset).lower(),
                            abs(dot(reflected_normal, point) - offset).lower())
                        for point in candidates if point[0] > arb(".3")))
                    long_max, long_derivatives, long_chords = chord_data(long)
                    if abs(short_max - long_max) > arb(".035"):
                        clock_range_obstructions += 1
                        continue
                    short_start, short_end = short_derivatives[0]
                    long_start, long_end = long_derivatives[0]
                    assert short_start > 0 > short_end and long_start > 0 > long_end
                    center, cosine, sine, length = long_chords[0]
                    peak = center + (cosine**2 + sine**2).sqrt()
                    valley = center + cosine * length.cos() + sine * length.sin()
                    next_peak = long_chords[2][0] + long_chords[2][1]
                    assert peak - valley > arb(".1366") and next_peak - valley > arb(".1366")
                    clock_order_obstructions += 1

    assert counts == [64, 64]
    u = source["cubic_root"](registry["PHASES"][0])
    smaller_chord = (1 - 2 * u**2 - u) / 2
    same_height_error = -(1 - smaller_chord).log() / 4
    assert arb(".17051645") < smaller_chord < arb(".17051647")
    assert arb(".04673800") < same_height_error < arb(".04673801")
    assert len(projection_witnesses) == 128
    assert min(projection_witnesses) > arb(".2497") > (arb(".03")**2 + arb(".06")).sqrt()
    assert (clock_range_obstructions, clock_order_obstructions) == (96, 32)
    print(f"PASS: all 128 pairs yield height-zero junction and endpoint with chord types {counts}.")
    print(f"Smallest half-gap in terminal projective log overlap: {same_height_error}.")
    print(f"PASS: the quotient paired with terminal chord separates by more than .015; "
          f"minimum lifted witness {min(projection_witnesses)}.")
    print("PASS: terminal chord alone stays over .035 apart under any retiming, "
          "by range (96 pairs) or visit order (32 pairs).")


if __name__ == "__main__":
    main()
