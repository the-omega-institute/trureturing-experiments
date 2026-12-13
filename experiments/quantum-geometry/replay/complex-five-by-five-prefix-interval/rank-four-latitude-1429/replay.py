from hashlib import sha256
from itertools import combinations
from math import comb, factorial
import json

import sympy as s

Q = s.Rational
M = Q(1429, 500)
Y = (Q(147, 500), Q(153, 500))
CENTER = Q(3, 10)
GAMMA = Q(1403, 903)


def budget(y):
    return Q(25, 24) * (Q(71, 125)**2-y*y)


def multiplier(y):
    return Q(1, 54) + Q(5, 108)*(M-y)


def defect(x):
    return 2*sum(a*b for a, b in combinations(x, 2))-4*sum(x)+6


def minor_derivatives():
    h = s.symbols("h:4", positive=True)
    perturbation = s.Matrix(5, 5, s.symbols("a:25"))
    diagonal = s.diag(*h, 0)
    product = s.prod(h)
    for i in range(5):
        for j in range(5):
            rows = [r for r in range(5) if r != i]
            cols = [r for r in range(5) if r != j]
            base = diagonal.extract(rows, cols)
            step = perturbation.extract(rows, cols)
            derivative = 0
            for c in range(4):
                term = base.copy()
                term[:, c] = step[:, c]
                derivative += term.det()
            if i == j == 4:
                expected = sum(product/h[r]*perturbation[r, r] for r in range(4))
            elif i == j:
                expected = product/h[i]*perturbation[4, 4]
            elif max(i, j) == 4:
                expected = (-1)**(i+j+1)*product/h[min(i, j)]*perturbation[j, i]
            else:
                expected = 0
            assert s.expand(derivative-expected) == 0
    terms = []
    for c in range(5):
        term = diagonal.copy()
        term[:, c] = perturbation[:, c]
        terms.append(term.det())
    assert sum(terms) == product*perturbation[4, 4]
    t = Q(1, 6)
    assert all(25*v == 1+24*t**i for i, v in enumerate((1, Q(1, 5), Q(1, 15))))
    weights = [24*t**(4-i)*(1-t)**i*Q(6*factorial(i), factorial(3+i))
               for i in range(5)]
    assert weights == [Q(1, 54), Q(5, 216), Q(5, 108), Q(25, 216), Q(125, 378)]
    assert 2*(2*weights[1])/(5*Y[0]) < Q(5, 6)
    return {"symbolic_derivatives": 26, "pure_degree_weights_before_gamma": weights}


def latitude():
    b = s.Symbol("b", real=True)
    vertices = [s.expand(defect([1]*j+[b]*(5-j))) for j in range(6)]
    assert vertices == [20*b*b-20*b+6, 12*b*b-8*b+2, 6*b*b,
                        2*b*b+4*b, 4*b+2, 6]
    for j in range(6):
        x = [1]*j+[0]*(5-j)
        assert defect(x) >= 2*comb(j, 4)-4*comb(j, 5)
    assert Q(19, 100)**2 < budget(Y[1])/6 < budget(Y[0])/6 < Q(21, 100)**2
    # At reciprocal sum 2+3/b, the j=3 packet uses 2*b/(3-b).
    assert 4*(2*Q(19, 100)/(3-Q(19, 100))) > budget(Y[0])
    assert min(Q(2, 3), 1, 2, 6) > budget(Y[0])
    # The equality packets for both scalar optimizations are within the trace window.
    assert M-Y[0] < 2+3*Q(19, 100) < 2+3*Q(21, 100) < M+Y[0]
    assert -Q(25, 6)*Y[0] + Q(5, 54)*budget(Y[0]) < 0
    cutoff = Q(403, 2000)
    cube_gap_center = min(v.subs(b, cutoff) for v in map(s.sympify, vertices))-budget(CENTER)
    cube_gap_lower = min(v.subs(b, cutoff) for v in map(s.sympify, vertices))-budget(Y[0])
    assert cube_gap_center > 0 > cube_gap_lower
    assert GAMMA == 2-4*cutoff/(1+4*cutoff)
    original = budget(CENTER)/(2+GAMMA*multiplier(CENTER))
    assert original == Q(39386151, 359663950)

    def ceilings(y):
        b0 = s.sqrt(budget(y)/6)
        weak = 2-4*b0/(1+4*b0)
        sharp = 2-4*b0/(2*b0+3)
        return {"B": budget(y), "optimal_cube_f_guard": b0,
                "f_only_gamma": weak, "sharp_F_over_e4": sharp,
                "f_only_ceiling": s.radsimp(budget(y)/(2+weak*multiplier(y))),
                "ceiling": s.radsimp(budget(y)/(2+sharp*multiplier(y)))}

    endpoints = {str(y): ceilings(y) for y in (Y[0], CENTER, Y[1])}
    uniform = endpoints[str(Y[0])]["ceiling"]
    frozen_uniform = budget(Y[0])/(2+GAMMA*multiplier(Y[0]))
    assert frozen_uniform == Q(159958323, 1438936400)
    assert endpoints[str(Y[0])]["sharp_F_over_e4"] > GAMMA
    assert s.expand(uniform-(214078027991+14584609*s.sqrt(59047))/1982957760000) == 0
    for numerator, sign in ((109746174300, 1), (109746174301, -1)):
        rational = Q(numerator, 10**12)
        # Squaring compares positive numbers and gives a directed rational enclosure.
        threshold = (rational*1982957760000-214078027991)/14584609
        assert threshold > 0 and sign*(59047-threshold**2) > 0
    assert Q(53, 500) < endpoints[str(Y[1])]["ceiling"] <= uniform < Q(11, 100)
    assert M-Y[0] < 2+2*s.sqrt(Q(53, 500)) < 2+2*s.sqrt(Q(11, 100)) < M+Y[0]
    return {"range": Y, "original_center_ceiling": original, "cube_gap_at_center": cube_gap_center,
            "cube_gap_at_lower_endpoint": cube_gap_lower, "directed_decimal_upper": "0.109746174301",
            "fixed_gamma_uniform_ceiling": frozen_uniform, "values": endpoints}



def determinant_slope():
    gamma_lower = 2 - 4 * Q(21, 100) / (2 * Q(21, 100) + 3)
    h_lower = Q(1, 54) + Q(5, 108) * (Q(1429, 500) - Q(153, 500))
    diagonal_cost = 2 + gamma_lower * h_lower
    slope_cost = 2 * 5 * gamma_lower / 216
    budget_upper = Q(25, 24) * (Q(71, 125)**2 - Q(147, 500)**2)
    assert gamma_lower == Q(100, 57)
    assert diagonal_cost == Q(383, 171)
    assert slope_cost == Q(250, 3078)
    assert budget_upper == Q(59047, 240000)

    slope_bound = Q(517, 5000)
    assert slope_bound > Q(1, 2)**4
    assert diagonal_cost - slope_cost / 2 > 0
    assert slope_bound**3 > Q(9, 50)**4
    assert diagonal_cost * slope_bound + slope_cost * Q(9, 50) > budget_upper
    return slope_bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    receipt = json.dumps({"minors": minor_derivatives(), "latitude": latitude(),
                          "squared_determinant_slope_strict_upper": determinant_slope()},
                         indent=2, sort_keys=True, default=str) + "\n"
    assert sha256(receipt.encode()).hexdigest() == "4cc170d6afc5d049f2ebe755ff2b35b4b83e750520ac1740c8460a3d5aed23aa", "Unexpected exact receipt"
    print("Verified the central rank-four ceiling and determinant slope bound.")
