"""Certify reparametrization-invariant height separation on the matched turns."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ, Rational, cancel


PHASES = ((2, 1, 2, -1), (1, 0, 2, -1))


def reduce_rational(expression, factor):
    parameter = factor.gens[0]
    numerator, denominator = cancel(expression).as_numer_denom()
    return (Poly(numerator, parameter, domain=QQ)
            * Poly(denominator, parameter, domain=QQ).invert(factor)).rem(factor)


def exact_trough_profiles(t):
    first_phase = {
        "A": ((2*t**2-5*t+1)/8, (26*t**2+19*t+15)/32),
        "B": (-(6*t**2+t+2)/11, (34-30*t**2-16*t)/121),
        "C": ((2*t**2+t)/4, (4*t**2+4*t+1)/16),
    }
    second_phase = {
        "A": (-(t-1)**2/4, (8*t**2+5*t+9)/16),
        "B": (-(2*t**2+4*t+1)/11, (67-31*t**2-29*t)/242),
        "C": ((t**2+t)/4, (3*t**2+t+2)/16),
    }
    return first_phase, second_phase


def matched_routes(turns, root):
    factor, _, _ = root
    start, letters = turns["START"], turns["LETTERS"]
    act, overlap = turns["act"], turns["overlap"]
    acute, junction, hopf = turns["acute"], turns["junction"], turns["hopf_key"]
    letter_targets = {}

    def successors(vertex):
        if vertex not in letter_targets:
            candidates = [act(letter, vertex) for letter in letters]
            letter_targets[vertex] = [target for target in candidates
                                      if acute(overlap(vertex, target), root)]
        return letter_targets[vertex]

    single_turn, double_turn = defaultdict(list), defaultdict(list)
    for middle in successors(start):
        for corner in successors(middle):
            if junction(start, middle, corner).rem(factor).is_zero:
                route = start, middle, corner
                single_turn[hopf(corner, factor)].append(route)
                for end in successors(corner):
                    if junction(middle, corner, end).rem(factor).is_zero:
                        double_turn[hopf(end, factor)].append((*route, end))
    return single_turn, double_turn


def route_extrema(turns, root, slope, signature, profiles):
    parameter = turns["T"]
    factor = root[0]
    mul, conjugate = turns["multiply"], turns["conjugate"]
    trough_names = {tuple(reduce_rational(value, factor) for value in profile): name
                    for name, profile in profiles.items()}

    @cache
    def coordinates(vertex):
        return tuple(Poly(a+b*parameter, parameter, domain=QQ) for a, b in zip(*vertex))

    @cache
    def initial_sign(start, finish):
        left, right = coordinates(start), coordinates(finish)
        normal = mul(right, conjugate(left))[1:]
        hopf = mul(mul(left, turns["AXIS"]), conjugate(left))[1:]
        return turns["sign_at"](normal[1]*hopf[2]-normal[2]*hopf[1], root)

    @cache
    def leg_shape(start, finish):
        center, amplitude_squared, _, _, _ = signature((start, finish), slope)
        _, _, last, _, _ = signature((finish, start), slope)
        assert amplitude_squared > 0
        begin, end = initial_sign(start, finish), -initial_sign(finish, start)
        assert (begin, end) != (0, 0)
        terminal = arb(0) if turns["hopf_key"](finish, factor)[0].is_zero else last
        if begin*end < 0:
            label = None
            if begin < 0:
                symbolic = signature((start, finish), parameter)[:2]
                label = trough_names[tuple(reduce_rational(value, factor) for value in symbolic)]
            return (begin, end), ((center+int(begin)*amplitude_squared.sqrt(), label),
                                  (terminal, None))
        return (begin or end,), ((terminal, None),)

    def extrema(route):
        directions = []
        points = [(arb(1), None)]
        for start, finish in zip(route, route[1:]):
            leg_directions, leg_points = leg_shape(start, finish)
            directions.extend(leg_directions)
            points.extend(leg_points)
        return tuple([points[0]] + [
            value for i, value in enumerate(points[1:-1])
            if directions[i] != directions[i+1]
        ] + [points[-1]])

    return extrema


def fixed_fraction_height(turns, slope, signature, height_at):
    overlap = turns["overlap"]

    @cache
    def leg_angle(start, finish):
        cosine = arb(0)
        for coefficient in overlap(start, finish).all_coeffs():
            cosine = cosine*slope+arb(str(coefficient))
        return (cosine/(16*(1+slope**2))).acos()

    @cache
    def height_at_fraction(route):
        edges = tuple(zip(route, route[1:]))
        angles = [leg_angle(*edge) for edge in edges]
        location = arb(1379)/2000*sum(angles)
        for angle, edge in zip(angles, edges):
            if location < angle:
                phase = 2*location
                return height_at(signature(edge, slope), phase.cos(), phase.sin())
            assert location > angle
            location -= angle
        raise AssertionError("Sample must be in the open route interval")

    return height_at_fraction


def main():
    ctx.prec = 160
    source = run_path(str(Path(__file__).with_name("native-seam-height-signatures.py")))
    turns = source["hopf"]["spatial"]["orbit"]["turns"]
    t = turns["T"]
    profiles = exact_trough_profiles(t)
    factors = [Poly.from_list(coefficients, t, domain=QQ).monic() for coefficients in PHASES]
    transform = (1-t)/(1+t)
    slope_one = source["cubic_root"](PHASES[0])
    assert arb(1)/3 < (1-slope_one)/(1+slope_one) < arb(1)/2
    assert reduce_rational(factors[1].as_expr().subs(t, transform), factors[0]).is_zero
    for name in profiles[0]:
        for first, second in zip(profiles[0][name], profiles[1][name]):
            assert reduce_rational(first-second.subs(t, transform), factors[0]).is_zero
    cosines = ((t, Rational(1, 2)-t),
               ((t**2-t+1)/2, (t-t**2)/2))
    for first, second in zip(*cosines):
        assert reduce_rational(first-second.subs(t, transform), factors[0]).is_zero
    alpha, beta = slope_one.acos(), (arb(1)/2-slope_one).acos()
    speed_ratio = (2*alpha+beta)/(alpha+beta)
    assert arb("1.45035034") < speed_ratio < arb("1.45035036")
    print("Sharp common-time speed ratio:", speed_ratio)

    total_matches = 0
    for coefficients, factor, phase_profiles, phase_cosines in zip(PHASES, factors, profiles, cosines):
        slope = source["cubic_root"](coefficients)
        root, = turns["real_roots"](factor)
        first_routes, second_routes = matched_routes(turns, root)
        assert sum(map(len, first_routes.values())) == 32
        assert sum(map(len, second_routes.values())) == 32
        read_extrema = route_extrema(turns, root, slope, source["signature"], phase_profiles)
        read_height = fixed_fraction_height(turns, slope, source["signature"], source["height_at"])
        normalized_scale = turns["SCALE"].invert(factor)
        common_cosine, other_cosine = [reduce_rational(value, factor) for value in phase_cosines]

        def overlap_multiset(route):
            return Counter((turns["overlap"](start, finish)*normalized_scale).rem(factor)
                           for start, finish in zip(route, route[1:]))

        shallow, deep = 0, 0
        for key in first_routes.keys() & second_routes.keys():
            for first in first_routes[key]:
                (start, _), (a_minimum, first_label), (end, _) = read_extrema(first)
                assert start == 1 and end == 0
                assert first_label in ("A", "B")
                assert overlap_multiset(first) == Counter((common_cosine, other_cosine))
                for second in second_routes[key]:
                    start, first_trough, peak, last_trough, end = read_extrema(second)
                    first_trough, first_trough_label = first_trough
                    last_trough, last_trough_label = last_trough
                    assert first_trough_label == "B" and last_trough_label == "C"
                    start, peak, end = start[0], peak[0], end[0]
                    assert start == 1 and peak == 0 and end == 0
                    assert arb("-0.7361") < first_trough < arb("-0.7360")
                    assert arb("-0.2734") < last_trough < arb("-0.2732")
                    assert overlap_multiset(second) == Counter((common_cosine, common_cosine, other_cosine))
                    gap = abs(read_height(first)-read_height(second))
                    if first_label == "B":
                        shallow += 1
                        assert gap > arb("0.6430")
                    else:
                        deep += 1
                        assert arb("-0.9731") < a_minimum < arb("-0.9730")
                        assert first_trough-a_minimum > arb("0.2368")
                        assert first_trough-a_minimum > -last_trough/2
                        assert gap > arb("0.9727")
        assert shallow == deep == 32
        total_matches += shallow+deep
        print("Phase", slope, "| near-equal minima pairs", shallow, "| deep one-turn minima pairs", deep)
        print("One-turn pattern: 1, trough in (-0.9731,-0.9730) or (-0.7361,-0.7360), 0.")
        print("Two-turn pattern: 1, trough in (-0.7361,-0.7360), 0, trough in (-0.2734,-0.2732), 0.")
        print("Every pair has uniform trace distance above 0.1366 under increasing reparametrization.")
    assert total_matches == 128


if __name__ == "__main__":
    main()
