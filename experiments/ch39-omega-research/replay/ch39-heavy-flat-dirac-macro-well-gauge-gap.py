"""Check the short Wilson well exclusion with rational arithmetic only."""

from fractions import Fraction as F
from itertools import product


# Fixed inputs of 9c024373 and 32a07d2, in the order Q, U, D, L, E.
FAMILY = ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1))
SCALARS = (10, 9, 9, 15, 9, 2, 1)
GAUGE = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
TOP_MAX = F("0.8659")
C_TOP = (F(17, 10), F(3, 2), F(2))
SM_B = (F(41, 10), F(-19, 6), F(-7))
SM_MATRIX = (
    (F(199, 50), F(27, 10), F(44, 5)),
    (F(9, 10), F(35, 6), F(12)),
    (F(11, 10), F(9, 2), F(-26)),
)
PI_LO, PI_HI = F("3.14159"), F("3.14160")
TIME_CAP = F("27.64")
HEAT_MIN = F(400)
ANGLE_LO, ANGLE_HI = F("0.065"), F("0.095")
DIRAC_GAP = F("0.48")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exp_sum(x, degree):
    term = total = F(1)
    for k in range(1, degree + 1):
        term *= x / k
        total += term
    return total, term


def exp_lower(x):
    require(x >= 0, "lower Taylor bound domain")
    return exp_sum(x, 128)[0]


def exp_upper_small(x):
    require(0 <= x <= 1, "upper Taylor bound domain")
    total, term = exp_sum(x, 20)
    return total + term * (x / 21) / (1 - x / 22)


def theta_upper(time):
    ratio = 1 / exp_lower(F(time))
    cube = sum(ratio ** (sum(x*x for x in n) + sum(n)**2)
               for n in product((-1, 0, 1), repeat=4))
    line = (1 + ratio) / (1 - ratio)
    return cube + 4 * (2 * ratio**4 / (1 - ratio)) * line**3


def minimum_circle_distance(left, right):
    first = left.numerator // left.denominator
    last = right.numerator // right.denominator
    if first != last:
        return F(0)
    return min(left - first, first + 1 - right)


def weight_bounds():
    theta_five = F("1.025")
    require(theta_upper(5) < theta_five, "periodic trace at heat time 5")
    require(exp_upper_small(3 * DIRAC_GAP / 4) * theta_upper(3) < 2 - DIRAC_GAP,
            "disjoint C5 Gram gap coefficient")
    require(4 * ((1 + 1/exp_lower(F(100))) / (1 - 1/exp_lower(F(100))))**4 < 5,
            "flat Dirac trace prefactor")
    heavy_cap = F("1e-40")
    require(5/exp_lower(F(100)) < heavy_cap, "flat Dirac heat cap")

    scalar_caps = tuple(map(F, (".037", "1e-22", "2e-6", "1e-12", "1e-50")))
    dirac_caps = tuple(map(F, ("1e-12", ".28", "1e-7", ".0007", "4.1")))
    scalar_rates, dirac_rates = [], []
    for (charge, _, _), scalar, dirac in zip(FAMILY, scalar_caps, dirac_caps, strict=True):
        left, right = sorted((charge * ANGLE_LO, charge * ANGLE_HI))
        scalar_rate = 2 * minimum_circle_distance(left, right)**2
        dirac_rate = DIRAC_GAP * minimum_circle_distance(left + F(1, 2), right + F(1, 2))**2
        for rate, prefactor, cap in ((scalar_rate, theta_five, scalar),
                                     (dirac_rate, 4 * theta_five, dirac)):
            require(prefactor / exp_lower((HEAT_MIN - 5) * rate) <= cap, "terminal heat cap")
        scalar_rates.append(scalar_rate)
        dirac_rates.append(dirac_rate)
    require(dirac_rates[-1] == 0 and ANGLE_LO < F(1, 12) < ANGLE_HI,
            "E half-role cancellation lies inside the well")
    return scalar_caps, dirac_caps, scalar_rates, dirac_rates, heavy_cap


def group_coefficients(rep, count, is_dirac):
    q, weak, color = rep
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0, F(4, 3) if color == 3 else 0)
    index = (casimir[0] * weak * color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    adjoint = (0, 2, 3)
    one = F(4 if is_dirac else 1, 3)
    two = F(20 if is_dirac else 2, 3)
    beta = tuple(count * one * ti for ti in index)
    matrix = tuple(tuple(count * ti * (4 * cj + (two * adjoint[i] if i == j else 0))
                         for j, cj in enumerate(casimir)) for i, ti in enumerate(index))
    return beta, matrix


def sectors():
    sc, dc, sr, dr, heavy = weight_bounds()
    terms = []
    for rep, count, cap, rate in zip((*FAMILY, FAMILY[0], FAMILY[1]), SCALARS,
                                     (*sc, sc[0], sc[1]), (*sr, sr[0], sr[1]), strict=True):
        terms.append((group_coefficients(rep, count, False), cap, rate))
    for rep, cap, rate in zip(FAMILY, dc, dr, strict=True):
        terms.append((group_coefficients(rep, 1, True), cap, rate))
    terms.append((group_coefficients(FAMILY[-1], 80, True), heavy, F(0)))
    return terms


def certify():
    def atan_partial(q, degree):
        return sum(F((-1)**k, (2*k + 1) * q**(2*k + 1)) for k in range(degree + 1))

    require(PI_LO < 16*atan_partial(5, 5) - 4*atan_partial(239, 0)
            < 16*atan_partial(5, 4) - 4*atan_partial(239, 1) < PI_HI, "Machin pi bounds")
    require(exp_lower(TIME_CAP) > 10**12, "physical time horizon")
    require(TOP_MAX**2 * exp_upper_small(F("0.28")) < 1, "initial log top bound")

    terms = sectors()
    a0_lower = tuple(4*PI_LO/g**2 for g in GAUGE)
    require(a0_lower[0] > 57 and a0_lower[1] > 30 and a0_lower[2] > 11, "initial gauge floors")
    require(4*PI_HI/GAUGE[2]**2 < F("11.25"), "initial color upper bound")

    # These derivative bounds apply until the first potential tube exit.
    beta_upper = tuple(b + sum(cap*sb[i] for (sb, _), cap, _ in terms)
                       for i, b in enumerate(SM_B))
    positive_row = tuple(sum(max(0, entry) for entry in row)
                         + sum(cap*sum(mat[i]) for (_, mat), cap, _ in terms)
                         for i, row in enumerate(SM_MATRIX))
    slopes = tuple(-b/(2*(PI_LO if b >= 0 else PI_HI)) - row/(80*PI_LO**2)
                   for b, row in zip(beta_upper, positive_row, strict=True))
    require(slopes[0] > -F(13, 10) and slopes[1] > 0 and slopes[2] > 1,
            "gauge lower derivative bounds")
    require(a0_lower[0] - F(13, 10)*TIME_CAP > 10, "hypercharge above the lower wall")
    color_slope = 7/(2*PI_LO) + 26/(80*PI_LO**2) + C_TOP[2]/(32*PI_LO**3)
    require(color_slope < F("1.17"), "color upper derivative bound")

    # Upper bound for the integral of 9/2 - 32*pi/A3 using two midpoint bounds.
    def top_numerator(t):
        return F(9, 2) - 32*PI_LO/(F("11.25") + F("1.17")*t)

    top_integral = TIME_CAP/2 * sum(top_numerator(w*TIME_CAP) for w in (F(1, 4), F(3, 4)))
    log_top_cap = -F("0.28") + max(0, top_integral)/(8*PI_LO**2)
    require(log_top_cap < -F("0.09"), "log top below the upper wall")

    sm_difference = tuple(a-b for a, b in zip(SM_MATRIX[1], SM_MATRIX[2], strict=True))
    require(SM_B[1]-SM_B[2] == F(23, 6) and sm_difference == (F(-1, 5), F(4, 3), F(38)),
            "projected SM coefficients")
    require(C_TOP[1]-C_TOP[2] == -F(1, 2), "projected top feedback")
    log_cap = F("1.26")
    require(exp_lower(log_cap) > 1 + TIME_CAP/11, "integrated inverse color bound")
    budget = TIME_CAP*(F(23, 6)/(2*PI_LO) + F(1, 2)/(32*PI_LO**3))
    budget += (F(4, 3)*TIME_CAP/30 + 38*log_cap)/(8*PI_LO**2)
    matter_loss = F(0)
    for (beta, matrix), cap, rate in terms:
        b = max(0, beta[1]-beta[2])
        row = sum(max(0, u-v) for u, v in zip(matrix[1], matrix[2], strict=True))
        loss_per_weight = b/(2*PI_LO) + row/(80*PI_LO**2)
        if loss_per_weight:
            require(rate > 0, "only sectors with a positive gap can lower D23")
            matter_loss += cap/(2*HEAT_MIN*rate) * loss_per_weight
    require(matter_loss < F("0.003"), "whole-window matter loss")
    difference_initial = 4*PI_LO*(1/GAUGE[1]**2 - 1/GAUGE[2]**2)
    require(difference_initial > F("19.64"), "initial D23")
    require(difference_initial - budget - matter_loss > F("2.13"), "strict D23 lower bound")

    print("Uniform on both closed wells 0.065 <= |d| <= 0.095, including |d| = 1/12.")
    print("From 1 TeV to 10^15 GeV, for the entire initial top band:")
    print("  A1 > 10, A2 > 30, A3 > 11 + t, log(y_t^2) < -0.09.")
    print("  Adverse extra matter contribution to D23 < 0.003.")
    print("  A2 - A3 > 2.13, so the inverse-coupling spread exceeds 0.001.")


if __name__ == "__main__":
    certify()
