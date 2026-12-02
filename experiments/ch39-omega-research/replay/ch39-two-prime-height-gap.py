"""Directed bounds for the two unrotated prime phases on the original difference clock."""

from fractions import Fraction
from itertools import product
from math import ceil, floor

from flint import arb, ctx, fmpz_mat

ctx.prec = 240
PI = arb.pi()
HEIGHT = 10**10
ANGLE_LOW = arb("6.790266e-9")
ANGLE_HIGH = arb("6.790273e-9")
SMALL_ERROR = arb("0.001")
MASS = 2 * 10**16
LAMBDA = arb(10**9) / MASS
TEMPERATURE = arb(29) / 21
PRIME_LOGS = [arb(p).log() for p in (2, 3)]
D = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
FREQUENCIES = [4 * log_p / D for log_p in PRIME_LOGS]


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def continued_fraction_bound():
    first, second = [2 * log_p - D for log_p in PRIME_LOGS]
    ratio = first / second
    require(0 < ratio < 1 and second > 0, "positive clock rates")
    q_bound = (second * HEIGHT + 2 * SMALL_ERROR) / PI
    require(6816758908 < q_bound < 6816758909, "upper denominator cutoff")

    previous, current = (0, 1), (1, 0)
    complete_quotient = ratio
    for _ in range(28):
        digit = int(complete_quotient.floor().unique_fmpz())
        previous, current = current, tuple(
            digit * c + p for c, p in zip(current, previous)
        )
        complete_quotient = 1 / (complete_quotient - digit)
    a, b = previous
    next_a, next_b = current
    require(previous == (3288873229, 5293240501), "last convergent")
    require(current == (7182685954, 11560094157), "next convergent")
    require(b <= 6816758908 < next_b, "cutoff between convergents")
    require(abs(a * next_b - b * next_a) == 1, "unimodular pair")
    error = b * ratio - a
    next_error = next_b * ratio - next_a
    require(error * next_error < 0, "opposite convergent residual signs")
    require(abs(error) > arb("8.55244694e-11"), "convergent residual")
    require(PI * abs(error) / (2 * (1 + ratio)) > arb("8.28586e-11"),
            "continued-fraction phase bound")
    print("CF: q <= 6816758908; |q0*x-p0| > 8.55244694e-11; epsilon > 8.28586e-11")


def coordinate_ranges(basis, transform, radius, k_max, height_weight):
    inverse = (transform * basis).inv()
    ranges = []
    for column in range(3):
        height, first, second = [Fraction(str(inverse[row, column])) for row in range(3)]
        end = height * k_max * height_weight
        spread = radius * (abs(first) + abs(second))
        ranges.append(range(ceil(min(0, end) - spread), floor(max(0, end) + spread) + 1))
    return ranges


def losses_and_minimum():
    require(D > 0 and 2 * ANGLE_HIGH < 1 and SMALL_ERROR < PI, "clock branches")
    require(2 < FREQUENCIES[0] < FREQUENCIES[1], "frequency ordering")
    k_max = int((D * HEIGHT / (2 * PI) + ANGLE_HIGH).floor().unique_fmpz())
    require(k_max == 88612071, "clock winding cutoff")
    require(D * HEIGHT / (2 * PI) + ANGLE_HIGH > k_max, "winding bound margin")

    scale = 10**23
    height_weight = 10**12
    rounded = (4979809100329684890482108, 7892810684772508303393083)
    for frequency, integer in zip(FREQUENCIES, rounded):
        require(abs(scale * frequency - integer) < arb(1) / 2, "frequency rounding")
    radius = 63715571576133668653
    require(
        scale * (2 * SMALL_ERROR / PI + FREQUENCIES[1] * ANGLE_HIGH) + arb(k_max) / 2 < radius,
        "integer residual enclosure",
    )

    basis = fmpz_mat([[height_weight, *rounded], [0, -scale, 0], [0, 0, -scale]])
    transform = fmpz_mat([
        [-882977, -43970569, -69691703],
        [19283742, 960293539, 1522029249],
        [5795086, 288584220, 457395167],
    ])
    require(abs(transform.det()) == 1, "unimodular basis change")
    ranges = coordinate_ranges(basis, transform, radius, k_max, height_weight)
    require(ranges == [range(-6, 5), range(-1, 6), range(-3, 4)], "coordinate box")
    best = (32639868, 1625403117, 2576202989)
    cos_sum_floor = arb("2.81858e-7")
    box = ANGLE_LOW.union(ANGLE_HIGH)
    count = 0
    for coordinates in product(*ranges):
        k, n2, n3 = map(int, (fmpz_mat([list(coordinates)]) * transform).entries())
        if not (0 <= k <= k_max and n2 % 4 == n3 % 4 and n2 % 2 == 1):
            continue
        if any(abs(k * freq - n * scale) > radius for freq, n in zip(rounded, (n2, n3))):
            continue
        count += 1
        sign = n2 % 4 - 2
        errors = [
            PI / 2 * (freq * k - n - (freq - 2) * sign * box)
            for freq, n in zip(FREQUENCIES, (n2, n3))
        ]
        require(all(abs(error) < PI for error in errors), "principal arc")
        cos_sum = sum(2 * (error / 2).sin() ** 2 for error in errors)
        require(cos_sum > cos_sum_floor, "sum of the two cosine losses")
        if (k, n2, n3) == best:
            require(sign == -1 and errors[0] < errors[1] < 0, "minimizer branch and sign")
        else:
            require(any(abs(error) > arb("0.0006349") for error in errors),
                    "bound on every competing triple")
    require(count == 20, "surviving triples")
    require(2 * (SMALL_ERROR / 2).sin() ** 2 > cos_sum_floor, "large-error cosine loss")

    k, n2, n3 = best
    d = -ANGLE_HIGH
    gamma = 2 * PI * (k - d) / D
    require(0 < gamma < HEIGHT, "feasible continuous height")
    require(arb("3683456150.94532829225286") < gamma < arb("3683456150.94532829225287"),
            "minimizing height interval")
    arcs = []
    for log_p, n in zip(PRIME_LOGS, (n2, n3)):
        require((n - 1) % 4 == 0, "endpoint phase winding")
        winding = (n - 1) // 4
        arcs.append(abs(gamma * log_p + PI * d - PI / 2 - 2 * PI * winding))
    require(arcs[1] < arcs[0], "endpoint maximum")
    require(arb("0.00063297180844681") < arcs[0] < arb("0.00063297180844683"),
            "minimum phase interval")
    print("Clock lattice: 539 integer coordinates, 20 triples")
    print("min epsilon in (0.00063297180844681, 0.00063297180844683) rad")
    print("minimizer: d = -6.790273e-9 cycles; gamma in "
          "(3683456150.94532829225286, 3683456150.94532829225287)")
    return cos_sum_floor


def main():
    continued_fraction_bound()
    cos_sum_floor = losses_and_minimum()
    require(PI * ANGLE_HIGH < PI / 2, "monotone sine on the angular window")
    s_min = 2 * (PI * ANGLE_LOW).sin() / (TEMPERATURE * LAMBDA)
    require(s_min > arb("0.61789964884404"), "lower thermal exponent")
    energy_scale = MASS**4 * TEMPERATURE * LAMBDA**2
    coarse_energy_bound = (
        energy_scale * (1 - arb("-1.22").exp()) / 38 * (arb("8.28586e-11") / PI) ** 2
    )
    require(coarse_energy_bound > arb("7.12e27"), "continued-fraction energy bound")
    energy_bound = energy_scale * (1 - (-2 * s_min).exp()) * cos_sum_floor / 76
    require(energy_bound > arb("1.4532e42"), "clock-lattice energy bound")
    print("Phase-relaxation energy cost > 1.4532e42 GeV^4")


if __name__ == "__main__":
    main()
