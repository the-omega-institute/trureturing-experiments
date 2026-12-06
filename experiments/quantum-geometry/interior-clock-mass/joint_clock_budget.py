"""Two-hold shared-source feasibility from independent clock resource limits."""

from fractions import Fraction as F
from math import acos, isclose, sqrt
from random import Random

from clock_noise_response import holds, moments


def marginal_ok(u, v, budget):
    """Order-two [0,2] moment conditions, including unused budget at q=0."""
    return budget >= 0 and 0 <= v <= 2 * u and u * u <= budget * v


def jointly_feasible(clock_a, clock_b, response):
    """Exact for rational inputs (U_i, V_i, B_i) and half phase curvature D."""
    if not all(marginal_ok(*clock) for clock in (clock_a, clock_b)):
        return False
    ua, va, ba = clock_a
    ub, vb, bb = clock_b
    if va == 0 or vb == 0:
        return response == 0
    d2 = response * response
    wa, wb = 2 * ua - va, 2 * ub - vb
    if d2 > va * wb or d2 > vb * wa:
        return False
    # Scale the squared interval comparison by (va*vb)^2 to keep integer inputs exact.
    left2 = d2 * (ua * vb - ub * va) ** 2
    ra2 = (ba * va - ua * ua) * (va * wb - d2) * vb ** 2
    rb2 = (bb * vb - ub * ub) * (vb * wa - d2) * va ** 2
    gap = left2 - ra2 - rb2
    return gap <= 0 or gap * gap <= 4 * ra2 * rb2


def measured(modes):
    """Recover both loss moments and the signed cross response from holds 0,1,2."""
    _, angle = holds([(w, fa * fb, n) for w, fa, fb, n in modes], 2, -0.31)
    clocks = []
    for axis in (1, 2):
        single = [(m[0], m[axis] ** 2, m[3]) for m in modes]
        loss, _ = holds(single, 2, 0)
        c0, c1 = moments(loss, angle)
        clocks.append((c0, c0 - c1.real, sum(a * (2*n + 1) for _, a, n in single)))
    return clocks, c1.imag


def run():
    a, b = (F(1, 2), F(1, 4)), (F(3, 2), F(9, 4))
    for sign in (-1, 1):
        d = F(sign, 4)
        assert not jointly_feasible((*a, 1), (*b, 1), d)
        assert jointly_feasible((*a, 1), (*b, 1), F(0))
        assert not jointly_feasible((*a, F(101, 100)), (*b, F(101, 100)), d)
        assert jointly_feasible((*a, 1), (*b, F(15, 13)), d)
        assert not jointly_feasible((*a, 1), (*b, F(15, 13) - F(1, 10**8)), d)

        for modes, budgets in [
            ([(acos(1/2), 1, sign*sqrt(1/3), 0),
              (acos(-5/8), 0, sqrt(32/39), 0)], (1, 15/13)),
            ([(acos(0), sqrt(1/8), sign*sqrt(1/2), 0),
              (acos(2/3), sqrt(9/8), 0, 0),
              (acos(-3/4), 0, sqrt(4/7), 0)], (5/4, 15/14)),
        ]:
            clocks, curvature = measured(modes)
            assert isclose(curvature, d, abs_tol=1e-13)
            for obs, want in zip(clocks, [(*a, budgets[0]), (*b, budgets[1])]):
                assert all(isclose(x, y, abs_tol=1e-13) for x, y in zip(obs, want))

    # At a budget below the marginal minimum even zero cross curvature fails.
    assert not jointly_feasible((*a, F(9, 10)), (*b, 2), F(0))
    assert jointly_feasible((0, 0, 0), (*b, 1), F(0))
    assert not jointly_feasible((0, 0, 2), (*b, 1), F(1, 100))
    assert jointly_feasible((1, 2, 1), (*b, 1), F(0))
    assert not jointly_feasible((1, 2, 1), (*b, 1), F(1, 100))
    delta = 2 / (3 + sqrt(13)) ** 2
    assert jointly_feasible((*a, 1+delta+1e-9), (*b, 1+delta+1e-9), F(1, 4))
    assert not jointly_feasible((*a, 1+delta-1e-9), (*b, 1+delta-1e-9), F(1, 4))

    # Simultaneous errors of 0.001 on all reported moments, signed D, and budgets.
    eps = F(1, 1000)
    cap = F(101, 100) + eps
    ua, va = a
    ub, vb = b
    left = (F(1, 4)-eps)*((ua-eps)/(va+eps)-(ub+eps)/(vb-eps))
    ra2 = (cap-(ua-eps)**2/(va+eps))*(2*(ub+eps)-(vb-eps))
    rb2 = (cap-(ub-eps)**2/(vb+eps))*(2*(ua+eps)-(va-eps))
    assert left > F(32, 100)
    assert ra2 < F(13, 100)**2 and rb2 < F(11, 100)**2

    rng = Random(1260)
    for _ in range(120):
        modes = [(rng.uniform(.1, 6.1), rng.uniform(-1, 1), rng.uniform(-1, 1),
                  rng.uniform(0, 3)) for _ in range(4)]
        clocks, response = measured(modes)
        assert jointly_feasible(*clocks, response)
    print(f"Both signs pass the two-mode and three-mode replays. At |D|=1/4, "
          f"pinned A requires B_B>=15/13; equal excess={delta:.9f}.")
    print("The simultaneous 0.001 error box is excluded; 120 thermal controls pass.")


if __name__ == "__main__":
    run()
