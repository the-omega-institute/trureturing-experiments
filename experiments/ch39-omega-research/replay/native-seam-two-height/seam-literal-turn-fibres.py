"""Classify strict one- and two-turn paths on the registered spinor fibre."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product

from sympy import Poly, QQ, Rational, Symbol, sign


T = Symbol("t")
SCALE = Poly(16 * (1 + T**2), T, domain=QQ)
UNIT = (1, 0, 0, 0)
AXIS = (0, 1, 0, 0)
HURWITZ_HALVES = tuple((1, *bits) for bits in product((-1, 1), repeat=3))
LETTERS = tuple(product(HURWITZ_HALVES, repeat=2))
START = (tuple(4 * c for c in UNIT), tuple(4 * c for c in AXIS))


def multiply(a, b):
    w, x, y, z = a
    W, X, Y, Z = b
    return (
        w * W - x * X - y * Y - z * Z,
        w * X + x * W + y * Z - z * Y,
        w * Y - x * Z + y * W + z * X,
        w * Z + x * Y - y * X + z * W,
    )


def conjugate(a):
    return (a[0], *(-c for c in a[1:]))


@cache
def act(gate, vertex):
    left, right = gate
    result = []
    for component in vertex:
        raw = multiply(multiply(left, component), conjugate(right))
        assert all(c % 4 == 0 for c in raw)
        result.append(tuple(c // 4 for c in raw))
    return tuple(result)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


@cache
def overlap(a, b):
    a0, a1 = a
    b0, b1 = b
    return Poly.from_list(
        [dot(a1, b1), dot(a0, b1) + dot(a1, b0), dot(a0, b0)],
        T,
        domain=QQ,
    )


@cache
def real_roots(polynomial):
    if polynomial.is_zero:
        raise ValueError("zero polynomial has an interval of roots")
    roots = []
    for factor, _ in polynomial.primitive()[1].monic().factor_list()[1]:
        for (low, high), _ in factor.intervals(eps=Rational(1, 10**7)):
            if 0 <= low <= high <= 1:
                roots.append((factor, low, high))
            else:
                assert high < 0 or low > 1
    return tuple(roots)


@cache
def sign_at(polynomial, root):
    factor, low, high = root
    residue = polynomial.rem(factor)
    if residue.is_zero:
        return 0
    while residue.count_roots(low, high):
        low, high = factor.refine_root(low, high, steps=2)
    return sign(residue.eval((low + high) / 2))


def acute(overlap_numerator, root):
    return sign_at(overlap_numerator, root) == sign_at(SCALE - overlap_numerator, root) == 1


def junction(first, middle, last):
    return SCALE * overlap(first, last) - overlap(first, middle) * overlap(middle, last)


def normalized_coefficients(factor):
    return tuple(int(c) for c in factor.clear_denoms()[1].primitive()[1].all_coeffs())


def endpoint_key(vertex, factor):
    constants, slopes = vertex
    return tuple(Poly(a + b * T, T, domain=QQ).rem(factor) for a, b in zip(constants, slopes))


def certify_seam_interval(turns):
    # Machin's identity with alternating rational bounds for each arctangent.
    def bounds(x):
        terms = [(-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(9)]
        return sum(terms[:8]), sum(terms)

    lo5, hi5 = bounds(Rational(1, 5))
    lo239, hi239 = bounds(Rational(1, 239))
    pi_lower, pi_upper = 16 * lo5 - 4 * hi239, 16 * hi5 - 4 * lo239
    inverse_root_lower, inverse_root_upper = Rational(707106, 10**6), Rational(707107, 10**6)
    assert inverse_root_lower**2 < Rational(1, 2) < inverse_root_upper**2
    alpha_lower = pi_lower * (1 - inverse_root_upper) / 2
    alpha_upper = pi_upper * (1 - inverse_root_lower) / 2
    assert Rational(46, 100) < alpha_lower < alpha_upper < Rational(461, 1000)

    lower, upper = Rational(4955, 10**4), Rational(4956, 10**4)
    sine_lower = alpha_lower - alpha_lower**3 / 6 + alpha_lower**5 / 120 - alpha_lower**7 / 5040
    cosine_upper = 1 - alpha_lower**2 / 2 + alpha_lower**4 / 24
    sine_upper = alpha_upper - alpha_upper**3 / 6 + alpha_upper**5 / 120
    cosine_lower = 1 - alpha_upper**2 / 2 + alpha_upper**4 / 24 - alpha_upper**6 / 720
    assert lower < sine_lower / cosine_upper < sine_upper / cosine_lower < upper
    # The entire collar is detached from the angular turn values.
    collar_lower, collar_upper = Rational(46, 100), Rational(51, 100)
    assert all(high < collar_lower or low > collar_upper for _, low, high in turns)
    print("The horizontal seam has 0.4955 < tan(alpha) < 0.4956. "
          "No literal acute turn has 46/100 <= tan(alpha) <= 51/100.")
    return lower, upper


def certify_corner_margin(seam_interval):
    t_lo, t_hi = seam_interval

    @cache
    def bound(polynomial):
        lower = upper = Rational(0)
        for coefficient in polynomial.all_coeffs():
            products = (lower*t_lo, lower*t_hi, upper*t_lo, upper*t_hi)
            lower, upper = min(products) + coefficient, max(products) + coefficient
        return lower, upper

    def is_positive(polynomial):
        lower, upper = bound(polynomial)
        assert lower > 0 or upper <= 0
        return lower > 0

    scale_upper = bound(SCALE)[1]
    acute_words = 0
    for first in LETTERS:
        middle = act(first, START)
        h = overlap(START, middle)
        if not (is_positive(h) and is_positive(SCALE-h)):
            continue
        for second in LETTERS:
            end = act(second, middle)
            j = overlap(middle, end)
            if not (is_positive(j) and is_positive(SCALE-j)):
                continue
            lower, upper = bound(junction(START, middle, end))
            assert lower > scale_upper**2 / 100 or upper < -scale_upper**2 / 100
            acute_words += 1
    assert acute_words == 2304
    print("All 2304 acute two-letter words at the horizontal seam have |corner cosine| > 1/100.")


def unsigned_key(signed):
    first_nonzero = next(component for component in signed if not component.is_zero)
    return signed if first_nonzero.LC() > 0 else tuple(-component for component in signed)


def rotate_fibre_quarter_turn(signed):
    real, i, j, k = signed
    return (-i, real, k, -j)


def hopf_key(vertex, factor):
    constants, slopes = vertex

    def pair(a, b):
        return multiply(multiply(a, AXIS), conjugate(b))

    constant = pair(constants, constants)
    slope = tuple(a + b for a, b in zip(pair(constants, slopes), pair(slopes, constants)))
    quadratic = pair(slopes, slopes)
    return tuple(
        Poly(a + b * T + c * T**2, T, domain=QQ).rem(factor)
        for a, b, c in zip(constant[1:], slope[1:], quadratic[1:])
    )


def calculate():
    turns = defaultdict(list)
    identities = Counter()
    relations = set()
    for g1 in LETTERS:
        middle = act(g1, START)
        first_cosine = overlap(START, middle)
        for g2 in LETTERS:
            end = act(g2, middle)
            second_cosine = overlap(middle, end)
            equation = junction(START, middle, end)
            if equation.is_zero:
                assert first_cosine in (0, SCALE, -SCALE) or second_cosine in (0, SCALE, -SCALE)
                identities["nonacute"] += 1
                continue
            relations.add(equation.monic())
            for root in real_roots(equation.monic()):
                if acute(first_cosine, root) and acute(second_cosine, root):
                    turns[root].append((g1, g2, middle, end))

    print(f"All {len(LETTERS)**2} ordered literal pairs checked. {len(relations)} nonzero relations.")
    print(f"Identically right pair words have a nonacute leg in all {identities['nonacute']} cases.")
    print(f"Strict one-turn phases: {len(turns)}")
    double_turns = 0
    phases_with_two_turns = 0
    shared = Counter()
    equal_clock = Counter()
    hopf_pair_count = 0
    endpoint_views = {
        "signed": endpoint_key,
        "projective": lambda vertex, factor: unsigned_key(endpoint_key(vertex, factor)),
        "Hopf i": hopf_key,
    }
    for root, words in sorted(turns.items(), key=lambda item: sum(item[0][1:])):
        factor, low, high = root
        one_turn_endpoints = {name: defaultdict(set) for name in endpoint_views}
        one_turn_hopf_fibres = defaultdict(Counter)
        one_turn_legs = defaultdict(set)
        for _, _, middle, end in words:
            clock = (SCALE**2 * overlap(START, end)).rem(factor)
            for name, key in endpoint_views.items():
                one_turn_endpoints[name][key(end, factor)].add(clock)
            one_turn_hopf_fibres[hopf_key(end, factor)][endpoint_key(end, factor)] += 1
            one_turn_legs[hopf_key(end, factor)].add((overlap(START, middle), overlap(middle, end)))
        phase_two_turns, phase_shared = 0, Counter()
        hopf_clock_ratios = set()
        for _, _, middle, corner in words:
            prefix = overlap(START, middle) * overlap(middle, corner)
            for third in LETTERS:
                end = act(third, corner)
                last_cosine = overlap(corner, end)
                if not junction(middle, corner, end).rem(factor).is_zero or not acute(last_cosine, root):
                    continue
                phase_two_turns += 1
                clock = (prefix * last_cosine).rem(factor)
                for name, key in endpoint_views.items():
                    clocks = one_turn_endpoints[name].get(key(end, factor))
                    if clocks:
                        shared[name] += 1
                        phase_shared[name] += 1
                        if clock in clocks:
                            equal_clock[name] += 1
                        if name == "Hopf i":
                            rotated = unsigned_key(rotate_fibre_quarter_turn(endpoint_key(end, factor)))
                            fibre = one_turn_hopf_fibres[key(end, factor)]
                            assert all(unsigned_key(other) == rotated for other in fibre)
                            hopf_pair_count += sum(fibre.values())
                            inverse_clock = clock.invert(factor)
                            ratios = {(other * inverse_clock).rem(factor) for other in clocks}
                            assert len(ratios) == 1
                            ratio = ratios.pop()
                            hopf_clock_ratios.add(ratio)
                            extra = (SCALE * ratio.invert(factor)).rem(factor)
                            three_numerators = Counter(leg.rem(factor) for leg in
                                                       (overlap(START, middle), overlap(middle, corner), last_cosine))
                            for legs in one_turn_legs[key(end, factor)]:
                                two_numerators = Counter(leg.rem(factor) for leg in legs)
                                two_numerators[extra] += 1
                                assert three_numerators == two_numerators
        phases_with_two_turns += bool(phase_two_turns)
        double_turns += phase_two_turns
        print(f"  {normalized_coefficients(factor)}, t in [{low}, {high}]: "
              f"{len(words)} one-turn, {phase_two_turns} two-turn words. "
              f"Shared: {dict(phase_shared)}.")
        for ratio in sorted(hopf_clock_ratios, key=str):
            minimum = Rational(2)
            assert sign_at(ratio - minimum, root) == 1
            assert (ratio**3 - 2*ratio**2 - ratio - 2).rem(factor).is_zero
            print(f"    One-turn product divided by two-turn product: {ratio.as_expr()} > {minimum}")
    print(f"Two-turn phases: {phases_with_two_turns}. Two-turn words: {double_turns}.")
    for name in endpoint_views:
        print(f"{name} - endpoint matches: {shared[name]}. With equal log clock: {equal_clock[name]}.")
    assert (len(turns), phases_with_two_turns, double_turns) == (8, 4, 80)
    assert shared == {"Hopf i": 32} and not equal_clock
    assert hopf_pair_count == 128
    print("All 128 matching Hopf pairs differ by right multiplication by i or -i.")
    print("Every matching Hopf pair has the same two leg cosines with multiplicity, "
          "plus one leg cosine 1/rho for the two-turn path.")
    certify_corner_margin(certify_seam_interval(turns))
    return turns, phases_with_two_turns, double_turns, shared, equal_clock


if __name__ == "__main__":
    calculate()
