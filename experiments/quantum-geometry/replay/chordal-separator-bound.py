#!/usr/bin/env python3
"""Replay the rational certificate for C = 1249/625 in Appendix E.8.1.7.

Run with Python 3. Every inequality is tested with Fraction arithmetic.
Decimal approximations of the margins are printed for readability.
The geometric and spectral arguments are given in the appendix.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import factorial


C = Q(1249, 625)
H, U, V = Q(".65"), Q(".784824"), Q(".7851")
PI_LO, PI_HI = Q("3.14"), Q(22, 7)
K_LO, K_HI = Q(".7071067811865"), Q(".7071067811866")
A_LO, A_HI = (2 * K_LO - 1) / 3, (2 * K_HI - 1) / 3

# The two parameter sets in the appendix, with their ordered rotation rows.
# Every terminating decimal is represented by its exact rational value.
LOWER = dict(
    epsilon=Q("-.00021"),
    m=Q(".002405"),
    T=Q(".0048"),
    M=Q(".0132"),
    B0=Q("5.911"),
    J=Q("1.130"),
    WT=Q(".367"),
    WM=Q(".402"),
    Pstar=Q(".1001"),
    rows=(
        (Q(".0048"), Q(".0052"), Q(".93983")),
        (Q(".0052"), Q(".0068"), Q(".93472")),
        (Q(".0068"), Q(".0118"), Q(".91985")),
        (Q(".0118"), Q(".0132"), Q(".89819")),
    ),
)

UPPER = dict(
    epsilon=Q(".00063"),
    m=Q(".00186"),
    T=Q(".0042"),
    M=Q(".016"),
    B0=Q("5.9"),
    J=Q("1.142"),
    WT=Q(".372"),
    WM=Q(".414"),
    Pstar=Q(".0985"),
    rows=(
        (Q(".0042"), Q(".0051"), Q(".93209")),
        (Q(".0051"), Q(".0087"), Q(".92139")),
        (Q(".0087"), Q(".016"), Q(".89968")),
    ),
)


def cosine(x, last):
    """Taylor lower bound for last=7, upper bound for last=6."""
    assert 0 <= x < Q("1.6") and last in (6, 7)
    # The ratio of successive absolute terms decreases with the index.
    assert x * x < (2 * last + 1) * (2 * last + 2)
    return sum((-1)**j * x**(2*j) / factorial(2*j)
               for j in range(last + 1))


def sine(x, last):
    """Taylor lower bound for last=7, upper bound for last=6."""
    assert 0 <= x < Q("1.6") and last in (6, 7)
    assert x * x < (2 * last + 2) * (2 * last + 3)
    return sum((-1)**j * x**(2*j + 1) / factorial(2*j + 1)
               for j in range(last + 1))


def d2(a):
    return 1 - 2*a - 3*a*a


def decimal_text(value):
    """Display only. All certificate decisions have already been made."""
    with localcontext() as context:
        context.prec = 15
        return format(Decimal(value.numerator) / Decimal(value.denominator),
                      ".10E")


def coverage():
    # Exact rational bounds for k0 = 1/sqrt(2).
    assert 0 < K_LO < K_HI < 1
    assert 2*K_LO**2 < 1 < 2*K_HI**2
    assert 0 < A_LO < A_HI

    # Defect intervals and small-defect sine comparison.
    assert 1 < C < 2 and 0 < H < U < V < Q(".8")
    assert (C + 1)*H < 3 < PI_LO
    assert C*H < Q(3, 2) < PI_LO/2
    assert C*V < PI_LO/2
    assert max(C*V, (C + 1)*H/2) < Q("1.6")
    p = sine(C*H, 7)
    q = sine((C + 1)*H/2, 6)
    assert p > 0 and q > 0
    sine_margin = 3*p*p - 4*q*q
    assert sine_margin > 0

    # Uniform bounds on A(E) and D(A(E)) for H <= E <= U.
    k_left = cosine(U, 7)
    k_right = cosine(U, 6)
    m_right = cosine(C*U, 6)
    assert 0 < k_left < k_right < 1
    assert 0 < cosine(C*U, 7) < m_right < LOWER["m"]
    assert 0 < cosine(C*H, 6) < Q(".3")
    assert 2 - 1 - Q(".3") > 0
    a_min = A_LO + 2*(K_LO - cosine(H, 6))/9
    a_left = A_LO + 2*(K_LO - k_right)/9
    a_right = A_HI + 2*(K_HI - k_left)/9
    assert 0 < a_min < a_left < a_right < Q(".14")
    assert 0 < Q(2, 3) < Q(".8") < Q(".86")
    assert Q(".8")**2 < d2(a_right) < d2(a_min) < Q(".86")**2
    assert 1 - (1 + 3*Q(".14"))*Q(".3")/Q(".8") > 0

    # Delta(E) is increasing, and its upper bound at U is negative.
    assert sine(H, 7) > Q(".6")
    derivative_margin = Q(2, 3)*Q(".6") - 2*(Q(".86") - Q(2, 3))
    assert derivative_margin > 0
    d_right = Q(".81667")
    assert d_right > Q(2, 3)
    assert 0 < d2(a_left) < d_right**2
    delta_upper = 1 + a_right + (d_right - Q(2, 3))*m_right \
        - 2*(1 + k_left)/3
    assert delta_upper < Q("-1.65e-7")

    # The two separator intervals join at V, with the hemisphere
    # construction covering every defect from pi/4 + epsilon onward.
    assert LOWER["epsilon"] < 0 < UPPER["epsilon"]
    k_margin = cosine(V, 7) - (K_HI - LOWER["epsilon"])
    lower_join = LOWER["m"] - m_right
    upper_join = UPPER["m"] - cosine(C*V, 6)
    assert k_margin > 0 and lower_join > 0 and upper_join > 0
    epsilon = UPPER["epsilon"]
    assert V < PI_LO/4 + epsilon
    assert PI_HI/4 + epsilon < Q(".8")
    hemisphere_margin = C*epsilon - (2 - C)*PI_HI/4
    assert hemisphere_margin > 0

    print("C =", C)
    print("Small-defect sine margin =", decimal_text(sine_margin))
    print("Delta derivative lower bound =", decimal_text(derivative_margin))
    print("Delta(U) upper bound =", decimal_text(delta_upper))
    print("Lower separator cosine margin =", decimal_text(k_margin))
    print("Radius joins at U and V =",
          decimal_text(lower_join), decimal_text(upper_join))
    print("Hemisphere join margin =", decimal_text(hemisphere_margin))


def separator(label, epsilon, m, T, M, B0, J, WT, WM, Pstar, rows):
    a_left = A_LO + 2*epsilon/9
    a_right = A_HI + 2*epsilon/9
    assert 0 < m < T < M < 1
    assert B0 > 0 and J > 0 and Pstar > 0

    # Two predecessors: their spherical midpoint is well-defined.
    midpoint_angle_bound = Q(".8") + PI_HI/2
    assert 0 < midpoint_angle_bound < PI_LO
    assert 1 - midpoint_angle_bound**2/8 > M

    # Monotonicity used in (1), and the weight coefficient in (3).
    assert 0 < a_left < a_right < Q(".14")
    assert 0 < Q(".8") < Q(".817")
    assert Q(".8")**2 < d2(a_right) < d2(a_left) < Q(".817")**2
    assert 1 - (1 + 3*a_right)*M/Q(".8") > 0
    assert 2 - K_HI + epsilon - m > Q("1.29") > 0

    def F(t):
        return Q(".817")*t + 8*epsilon/9 - 2*m/3

    def S(t):
        return Q(1, 3) + F(t)/Q("1.29")

    # At t=0 inequality (3) is already impossible. The subsequent
    # exclusion also controls every feasible t <= T.
    assert F(0) < 0 < F(T) < F(M)
    for t, W in ((T, WT), (M, WM)):
        assert Q(1, 3) < W < Q(1, 2)
        assert S(t) > Q(1, 3)
        assert (W - Q(1, 3))**2 > 2*(S(t) - Q(1, 3))/3
    assert Q(1, 2) - WT + WT**2 - S(T)/2 > Pstar
    edge_margin = 2*(M - m)*Pstar - F(T)
    assert edge_margin > 0

    # Negativity of center inner products.
    N = WM**2 - (1 - WM)**2/2
    assert N < 0
    assert M**2 + (1 - M**2)*2*N < 0

    # Axial-component and small-projection exclusion bounds.
    K1 = K_LO - epsilon - 2*M
    assert 0 < K1 < 1
    assert 0 < 4*(1 - K1) < J**2
    K_M = K_LO - epsilon - J*M
    K_T = K_LO - epsilon - J*T
    assert 0 < K_M < K_T
    exclusion_margin = 12*K_T**2 - B0
    assert exclusion_margin > 0

    # Each row covers its closed interval. Check signs before squaring
    # the child-face inequality that contains the square root.
    print(label, "F(0) =", decimal_text(F(0)))
    print(label, "edge margin =", decimal_text(edge_margin))
    print(label, "exclusion margin =", decimal_text(exclusion_margin))
    end = T
    apertures = []
    rotations = []
    for index, (l, r, c) in enumerate(rows, 1):
        assert 0 < T <= l == end < r <= M
        assert 0 < c < 1 and 4*c*c > 3
        assert 0 < m/l < 1
        K = K_LO - epsilon - J*r
        D0 = 5 + 5*c - B0
        assert K > 0 and D0 > 0
        assert c*(1 + c) > 0
        aperture = 4*c**3 - 3*c - m/l
        rotation = 16*K**2*c*(1 + c) - D0**2
        assert aperture > 0 and rotation > 0
        apertures.append(aperture)
        rotations.append(rotation)
        end = r
        print(label, "row", index, "aperture =", decimal_text(aperture),
              "rotation =", decimal_text(rotation))

    assert end == M
    print(label, "minimum aperture =", decimal_text(min(apertures)))
    print(label, "minimum rotation =", decimal_text(min(rotations)))


def main():
    if not __debug__:
        raise RuntimeError("Run this certificate without Python -O or -OO.")
    coverage()
    separator("[U,V]", **LOWER)
    separator("[V,pi/4+.00063]", **UPPER)
    print("PASS: all rational inequalities for both tables.")


if __name__ == "__main__":
    main()
