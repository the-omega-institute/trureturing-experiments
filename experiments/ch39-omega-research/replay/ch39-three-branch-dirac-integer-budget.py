#!/usr/bin/env python3
"""Rational certificate for the Dirac charge budget on all three short-line branches."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

# (6Y, color times weak dimension, massless copies, massive copies).
FIELDS = (
    (1, 6, 2, 10), (-4, 3, 1, 9), (2, 3, 0, 9),
    (-3, 2, 0, 15), (6, 1, 0, 9),
)
BUDGET = 36
ANGLE = F("93.49e-9")
BETA = F(10**9, 2*10**16)

# Certified open intervals for 10^9*d, negative then positive within each branch.
# The low/middle inputs come from 6ac4813ce and the outer inputs from 32a07d22.
SIGNED_ANGLE_BOXES = (
    ((17407131733, "-2.221625", "-2.221624"),
     (11261467729, "2.210681", "2.210682")),
    ((9246927185, "-6.815135", "-6.815133"),
     (8533062591, "6.812833", "6.812835")),
    ((1665780304, "-93.3795355399", "-93.3795355397"),
     (2852211511, "93.4152325953", "93.4152325955")),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def tail(j):
    return F(40, j**2) + F(10, j**4)


def small_shell_lower():
    """Recheck the finite lower bound in 8c908aef using 9030 representatives."""
    counts = Counter()
    characters = Counter()
    diameters = Counter()
    for w in product(range(-6, 7), repeat=4):
        j = max(0, *w) - min(0, *w)
        if not 0 < j <= 6:
            continue
        length = 5*sum(x*x for x in w) - sum(w)**2
        require(2*length >= 5*j*j and 4*length <= 25*j*j,
                "diameter bounds")
        counts[length] += 1
        characters[length] += (w[2]-w[3])**2
        diameters[j] += 1
    for j in range(1, 7):
        require(diameters[j] == 20*j**3 + 10*j, "shell count")
    require(sum(counts.values()) == 9030, "J=6 count")
    for length, count in counts.items():
        require(10*characters[length] == length*count, "permutation average")
    finite = sum(F(125*count, 2*length**3) for length, count in counts.items())
    require(F("21.36958882") < finite < F("21.36958883"), "J=6 moment")
    return F(21)


def representation_budgets():
    # Color triality t and weak parity s satisfy 3 | d3*t and 2 | d2*s
    # by the two center determinants. The quotient requires q+2*t+3*s = 0 mod 6.
    for d3, d2, t, s in product(range(6), range(6), range(3), range(2)):
        if d3*t % 3 == 0 and d2*s % 2 == 0:
            q = (-2*t - 3*s) % 6
            require(d3*d2*q*q % 6 == 0, "standard-model quotient trace residue")

    # Direct integer trace check on the four exterior powers of the fundamental.
    hypercharge = (-2, -2, -2, 3, 3)
    coroot = (1, -1, 0, 0, 0)
    for rank, index in enumerate((1, 3, 3, 1), start=1):
        q_weights = [sum(weights) for weights in combinations(hypercharge, rank)]
        h_weights = [sum(weights) for weights in combinations(coroot, rank)]
        require(sum(h_weights) == 0 and sum(h*h for h in h_weights) == 2*index,
                f"exterior power {rank} normalized Dynkin index")
        require(sum(q_weights) == 0 and sum(q*q for q in q_weights) == 30*index,
                f"exterior power {rank} integral hypercharge trace")

    return tuple(step*(BUDGET//step + 1) for step in (6, 30))


def check_angle_boxes():
    # Entire full-top continuous boxes and the outer tolerance window.
    for lo, hi in (("2.230", "2.241"), ("6.817", "6.833"), ("93.38", "93.45"),
                   ("93.325", "93.49")):
        require(0 < F(lo)/10**9 <= F(hi)/10**9 <= ANGLE, "branch angle window")

    ordinals = set()
    for negative, positive in SIGNED_ANGLE_BOXES:
        for sign, (ordinal, lo, hi) in ((-1, negative), (1, positive)):
            left, right = F(lo)/10**9, F(hi)/10**9
            require(-ANGLE <= left < right <= ANGLE and min(sign*left, sign*right) > 0,
                    f"signed finite angle at ordinal {ordinal}")
            ordinals.add(ordinal)
    require(len(ordinals) == 6, "six distinct finite ordinals")


def main():
    light = sum(d*l*q*q for q, d, l, _ in FIELDS)
    heavy = sum(d*h*q*q for q, d, _, h in FIELDS)
    fermion = 8*sum(d*q*q for q, d, _, _ in FIELDS)
    w2 = sum((8+l+h)*d*q*q for q, d, l, h in FIELDS)
    w4 = sum((8+l+h)*d*q**4 for q, d, l, h in FIELDS)
    require((light, heavy, fermion, w2, w4) == (60, 1194, 960, 2214, 40518),
            "original field moments")
    # For integer D >= 1 and q, D*q*q <= 36 forces q*q <= 36.
    w2 += 8*BUDGET
    w4 += 8*BUDGET**2
    require((w2, w4) == (2502, 50886), "uniform augmented moments")
    s_lower = small_shell_lower()
    # Elementary upper bounds: pi < 22/7, sqrt(5) < 9/4,
    # log(10**6) < 14 (e > 2.7), zeta(3) <= 1 + 1/8 + integral_2^inf x^-3 dx.
    require(F(22, 7)**2 < 10 and F(9, 4)**2 > 5, "constant bounds")
    require(sum(F(1, n) for n in (1, 1, 2, 6, 24, 120)) > F(27, 10),
            "exponential series lower bound")
    require(F(27, 10)**14 > 10**6, "logarithm bound")

    j = 1000
    tail_ratio = tail(j)/s_lower
    # q_* <= (5/4)*j^2 from using the midpoint as the center of the five coordinates.
    epsilon = BETA**2 * 10 * F(5, 4)*j*j/3
    mass_loss = heavy*(tail_ratio + epsilon)
    require(tail_ratio < F("1.905e-6"), "relative mass tail")
    require(epsilon < F("1.042e-8"), "finite mass attenuation")
    require(mass_loss < F("0.002287"), "mass curvature loss in kS units")

    # Divide the near/far Hessian variation of 0b7f81b9 by kS.
    # Finite fourth moment only. Beyond K use the second-moment tail.
    k_cutoff = 10**6
    near = 40*ANGLE**2*w4*8*(20*(1+14)+10*F(5, 4))/s_lower
    far = 2*w2*tail(k_cutoff)/s_lower
    angular_loss = near + far
    require(angular_loss < F("0.000002128"), "angular loss in kS units")
    margin = light + heavy - fermion - 8*BUDGET - mass_loss - angular_loss
    require(margin > F("5.9977"), "positive uniform curvature")
    # k=3/(2 sqrt(5) pi^6) > 1/1500.
    k_lower = F(1, 1500)
    require(F(3, 2)/(F(9, 4)*10**3) == k_lower, "k lower bound")
    curvature_lower = F("0.0839")
    require(k_lower*s_lower*margin > curvature_lower, "absolute curvature")

    check_angle_boxes()
    quotient_budget, su5_budget = representation_budgets()
    require((quotient_budget, su5_budget) == (42, 60), "refined necessary budgets")

    # Four-dimensional Dirac contribution (GUT-normalized hypercharge).
    coefficient = F(4, 3)*F(3, 5)/36
    require(coefficient == F(1, 45), "one complete Dirac level")
    require((BUDGET+1)*coefficient == F(37, 45), "necessary beta trace cost")
    require((quotient_budget*coefficient, su5_budget*coefficient) == (F(14, 15), F(4, 3)),
            "refined necessary beta trace costs")

    print("S_6 > 21; mass tail/S < 1.905e-6; finite attenuation < 1.042e-8")
    print("mass loss / (k*S) < 0.002287; angular loss / (k*S) < 0.000002128")
    print("W2 <= 2502; W4 <= 50886; F''(d)/(k*S) > 5.9977")
    print("F''(d) > 0.0839 and sign(d)*F'(d) > 0.0839*abs(d) for 0 < abs(d) <= 93.49e-9")
    print("All three branches: stationary nonzero short line requires sum(D*q^2) >= 37")
    print("Complete four-dimensional Dirac layer per added tower: delta b1 >= 37/45")
    print(f"SM Z6 quotient: budget >= {quotient_budget}, delta b1 >= {quotient_budget*coefficient}")
    print(f"Complete SU(5): budget >= {su5_budget}, delta b1 >= {su5_budget*coefficient}")
    print("Six signed ordinal angle boxes are nonzero and inside the curvature window.")


if __name__ == "__main__":
    main()
