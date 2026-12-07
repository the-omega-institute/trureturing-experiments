import cmath
from math import gamma, pi


WAVE = complex(1 / 2, 1)
CROSS_LEFT = complex(2 / 5, 1 / 6)
CROSS_RIGHT = CROSS_LEFT
SHIFT = complex(1 / 4, 1 / 3)
WAVE_BRANCH = 0.7
CROSS_BRANCH_LEFT = 0.14
CROSS_BRANCH_RIGHT = 0.14
SHIFT_BRANCH = 0.028
FREE_SHIFT = -3.0


def threshold_inverse(coupling, branch):
    wave = WAVE + WAVE_BRANCH * branch
    cross_left = CROSS_LEFT + CROSS_BRANCH_LEFT * branch
    cross_right = CROSS_RIGHT + CROSS_BRANCH_RIGHT * branch
    shift = FREE_SHIFT - coupling * (SHIFT + SHIFT_BRANCH * branch)
    return 1 / (-coupling * wave - coupling**2 * cross_left * cross_right / shift)


def exact_branch_coefficient(coupling):
    shift = FREE_SHIFT - coupling * SHIFT
    branch_gradient = WAVE_BRANCH + coupling * (
        CROSS_BRANCH_LEFT * CROSS_RIGHT + CROSS_LEFT * CROSS_BRANCH_RIGHT
    ) / shift
    branch_gradient += coupling**2 * CROSS_LEFT * CROSS_RIGHT * SHIFT_BRANCH / shift**2
    return coupling * branch_gradient * threshold_inverse(coupling, 0)**2


def endpoint_fixture(time, coefficient):
    # Exact integrals after multiplying the two threshold monomials by exp(-|x|).
    left = (1 - 1j * time)**(-2.5)
    right = 1j * (1 + 1j * time)**(-2.5)
    return coefficient * gamma(2.5) * (left + right) / (2 * pi)


def main():
    coupling = 0.01
    coefficient = exact_branch_coefficient(coupling)
    step = 1e-4
    numerical = (threshold_inverse(coupling, step) - threshold_inverse(coupling, -step)) / (2 * step)
    assert abs(numerical - coefficient) < 1e-6
    limit_coefficient = WAVE_BRANCH / WAVE**2
    assert abs(1e-5 * exact_branch_coefficient(1e-5) - limit_coefficient) < 1e-6

    asymptotic = gamma(2.5) * cmath.exp(1.25j * pi) * coefficient / pi
    errors = []
    for time in (100, 200, 400):
        scaled = time**2.5 * endpoint_fixture(time, coefficient)
        errors.append(abs(scaled / asymptotic - 1))
    assert errors[2] < errors[1] < errors[0]
    assert errors[-1] < 1e-4
    print("Schur inverse branch coefficient:", coefficient)
    print("Positive-time endpoint coefficient:", asymptotic)


if __name__ == "__main__":
    main()
