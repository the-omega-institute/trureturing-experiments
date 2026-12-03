"""Independent Arb replay of the degree-105 Wilson dual and its exponential tail bound."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, isqrt

from flint import acb, arb, ctx


RADIUS_SQUARED = 867
CUTOFF = 105
LAST_REPLAYED_WINDING = 2048
FLOOR = Fraction("0.068674")
COMPARISONS = (
    (-1, -8, Fraction("0.09842425062")),
    (1, -3, Fraction("0.07891318210")),
    (1, -2, Fraction("0.14083802372")),
    (1, -1, Fraction("0.03966768135")),
)
DUAL = tuple(map(Fraction, (
    "-0.01198210623", "-0.00116425477", "-0.00624742343", "-0.00197606174",
)))


def ball(rational):
    value = Fraction(rational)
    return arb(value.numerator) / value.denominator


def require(condition, claim):
    if not condition:
        raise ArithmeticError(claim)


def dot(first, second):
    return sum(x * y for x, y in zip(first, second, strict=True))


def determinant(first, second, third):
    return sum(
        first[i] * (second[j] * third[k] - second[k] * third[j])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )


def compose(first, second):
    a, b = first
    c, d = second
    return a * c - RADIUS_SQUARED * b * d, a * d + b * c


def unit(phase):
    z = acb(phase[0], phase[1] * arb(RADIUS_SQUARED).sqrt())
    return z / abs(z)


def clocked_faces():
    outer = sorted(set(permutations((1, 5, 29))))
    inner = sorted(set(permutations((13, 13, 23))))
    shell = {
        site for site in product(range(isqrt(RADIUS_SQUARED) + 1), repeat=3)
        if dot(site, site) == RADIUS_SQUARED
    }
    sites = outer + inner + sorted(shell.difference(outer, inner))
    pole = (17, 17, 17)
    tuned = {(1, 5, 29), (5, 29, 1), (29, 1, 5)}
    require(len(sites) == 19 and pole in shell, "19-point shell")

    edges = {}
    for i, j in combinations(range(len(sites)), 2):
        x, y = sites[i], sites[j]
        length = 2 * (RADIUS_SQUARED - dot(x, y))
        if length > 804:
            continue
        real = RADIUS_SQUARED * (RADIUS_SQUARED + dot(pole, x) + dot(x, y) + dot(y, pole))
        imag = -determinant(pole, x, y)
        sign = -1 if length == 200 else 1
        soft = int(pole in (x, y) and (x in tuned or y in tuned))
        edges[i, j] = length, sign * real, sign * imag, soft
    require(len(edges) == 135, "shell edge count")

    faces = Counter()
    soft_counts = Counter()
    reference_faces = Counter()
    for i, j, k in combinations(range(len(sites)), 3):
        cycle = ((i, j), (j, k), (i, k))
        if any(edge not in edges for edge in cycle):
            continue
        chords, real, imag, soft = zip(*(edges[edge] for edge in cycle), strict=True)
        frequency = tuple(
            int(chords[0] == d) + int(chords[1] == d) - int(chords[2] == d)
            for d in (724, 804)
        )
        a, b = compose(compose((real[0], imag[0]), (real[1], imag[1])), (real[2], -imag[2]))
        if frequency < (0, 0):
            frequency = tuple(-n for n in frequency)
            b = -b
        divisor = gcd(a, b)
        require(divisor > 0 and sum(soft) in (0, 1), "face unit and affine deficit")
        phase = a // divisor, b // divisor
        faces[frequency, phase, sum(soft)] += 1
        soft_counts[frequency] += sum(soft)
        if sorted(chords) == [32, 724, 804]:
            require(frequency == (1, -1), "flavor face frequency")
            reference_faces[phase] += 1
    counts = Counter()
    for (frequency, _, _), count in faces.items():
        counts[frequency] += count
    require(counts == {(0, 0): 433, (1, 0): 42, (0, 1): 42, (1, -1): 12}, "all face counts")
    require(soft_counts == {(0, 0): 21, (1, 0): 3, (0, 1): 3, (1, -1): 0}, "soft face counts")
    require(sum(reference_faces.values()) == 6, "six reference flavor faces")
    require(all(reference_faces[a, -b] == count for (a, b), count in reference_faces.items()),
            "exact conjugation of the reference phases")
    flavor_amplitude = sum(count * unit(phase).real for phase, count in reference_faces.items()) / 6
    require(flavor_amplitude > 0, "reference readout is a positive multiple of the cosine")
    modes = [(frequency, unit(phase), soft, count) for (frequency, phase, soft), count in faces.items()
             if frequency != (0, 0)]
    return modes, counts, soft_counts


def reference_target():
    height = acb.zeta_zero(11661).imag
    require(acb.zeta_zero(1).imag > 14, "first native height")
    short_angle, long_angle = [(1 - ball(Fraction(d, 2 * RADIUS_SQUARED))).acos()
                               for d in (724, 804)]
    reference_gap = acb(0, height * (short_angle - long_angle)).exp().arg()
    require(ball("0.1496557638107688") < reference_gap < ball("0.1496557638107690"),
            "numbered-zero flavor angle")
    x = ball("-0.01046")
    return x, x + reference_gap


def dual_rows(modes, target):
    rivals = [(ball(Fraction(x, 56)), ball(Fraction(y, 56))) for x, y, _ in COMPARISONS]
    target_units = [unit_phase * acb(0, dot(freq, target)).exp()
                    for freq, unit_phase, _, _ in modes]
    rival_units = [[unit_phase * acb(0, dot(freq, rival)).exp() for rival in rivals]
                   for freq, unit_phase, _, _ in modes]
    comparison_weights = [ball(weight) for _, _, weight in COMPARISONS]
    comparison_sum = sum(comparison_weights)
    bare_dual, soft_dual = DUAL[:2], DUAL[2:]
    dual_factors = [ball(dot(freq, bare_dual) + soft * dot(freq, soft_dual))
                    for freq, _, soft, _ in modes]
    rows = [arb(0)]
    for winding in range(1, LAST_REPLAYED_WINDING + 1):
        row = arb(int(winding == CUTOFF))
        for (_, _, _, count), base, other, direction in zip(
            modes, target_units, rival_units, dual_factors, strict=True
        ):
            at_target = base ** winding
            gap = sum(weight * (phase ** winding).real
                      for weight, phase in zip(comparison_weights, other, strict=True))
            row += count * (gap - comparison_sum * at_target.real
                            - winding * direction * at_target.imag)
        rows.append(row)
    return rows


def harmonic(number):
    return sum(Fraction(1, k) for k in range(1, number + 1))


def tail_sum(rows, constant, linear, ratio, harmonic_weighted):
    # s(k) equals 1 or 105/k. Past the last replayed k it is decreasing.
    def scale(k):
        return Fraction(CUTOFF, k) if harmonic_weighted else Fraction(1)

    prefix = sum(ball(scale(k)) * (rows[k] - ball(FLOOR)) for k in range(1, CUTOFF + 1))
    finite = sum(
        ball(scale(k) * ratio ** (k - CUTOFF)) * arb(0).max(ball(FLOOR) - rows[k])
        for k in range(CUTOFF + 1, LAST_REPLAYED_WINDING + 1)
    )
    start = LAST_REPLAYED_WINDING + 1
    mass = ratio ** (start - CUTOFF) / (1 - ratio)
    moment = mass * (start + ratio / (1 - ratio))
    remainder = scale(start) * ((FLOOR + constant) * mass + linear * moment)
    return prefix, finite, remainder


def main():
    ctx.prec, ctx.threads = 256, 1
    modes, counts, soft_counts = clocked_faces()
    target = reference_target()
    rows = dual_rows(modes, target)
    prefix_minimum = min(rows[1:CUTOFF + 1], key=lambda value: value.lower())
    require(all(row > ball("0.0686743023139") for row in rows[1:CUTOFF + 1])
            and rows[32] < ball("0.0686743023141"), "strict original certificate and minimum enclosure")
    require(all(row > rows[32] for q, row in enumerate(rows[1:CUTOFF + 1], start=1) if q != 32),
            "minimum is at k=32")
    flat = Fraction(1, CUTOFF)
    harmonic_endpoint = flat / harmonic(CUTOFF)
    require(harmonic_endpoint < flat < FLOOR, "both sharp finite-cutoff caps")
    print("105-dual minimum at k=32:", prefix_minimum.str(16))
    print("Sharp prefix caps:", ball(flat).str(13), ball(harmonic_endpoint).str(13))
    print("Reference target:", *(coordinate.str(19) for coordinate in target))

    active = ((1, 0), (0, 1), (1, -1))
    constant = 2 * sum(counts[f] for f in active) * sum(w for _, _, w in COMPARISONS)
    linear = sum(counts[f] * abs(dot(f, DUAL[:2])) + soft_counts[f] * abs(dot(f, DUAL[2:]))
                 for f in active)
    print("All-order affine bound, |D(k)| <= A+B*k after 105:", str(constant), str(linear))
    for ratio, harmonic_weighted, prefix_floor, penalty_cap in (
        (Fraction("0.96"), False, 466, 455),
        (Fraction("0.99"), True, 1496, 839),
    ):
        prefix, finite, remainder = tail_sum(rows, constant, linear, ratio, harmonic_weighted)
        penalty = finite + ball(remainder)
        require(prefix > prefix_floor and penalty < penalty_cap and prefix - penalty > 1,
                "prefix excess dominates the complete tail deficit by more than one")
        print("ratio, harmonic scaling, prefix excess, tail deficit upper, remainder upper:",
              str(ratio), harmonic_weighted, prefix.str(14), penalty.upper().str(14),
              ball(remainder).upper().str(14))


if __name__ == "__main__":
    main()
