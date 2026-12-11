"""Exact finite assembly and conditional first-harmonic diagnostics for #3220."""

from fractions import Fraction as Q
from math import ceil, floor, isqrt


def add(z, w):
    return z[0] + w[0], z[1] + w[1]


def mul(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def scale(k, z):
    return k * z[0], k * z[1]


def conj(z):
    return z[0], -z[1]


def norm2(z):
    return z[0] ** 2 + z[1] ** 2


ONE = (Q(1), Q(0))
I = (Q(0), Q(1))


def lattice_cases():
    for radius in map(Q, ["3", "63/8", "16", "17", "256", "4097/4", "4096"]):
        squared_radius = radius**2
        outermost_row = isqrt(isqrt(ceil(radius) - 1))
        bottom = range(1, outermost_row + 1)
        assert outermost_row**4 < radius <= (outermost_row + 1)**4
        for inclusive in (True, False):
            # Upper bound on the integer squared norm of an admissible mode.
            squared_cap = floor(squared_radius) if inclusive else ceil(squared_radius) - 1
            row_sizes = []
            boundary_modes = 0
            for h in bottom:
                cap = squared_cap - h**2
                transverse_count = sum(
                    2 * isqrt(cap - m**2) + 1
                    for m in range(-isqrt(cap), isqrt(cap) + 1)
                )
                row_sizes.append(2 * transverse_count)
                if inclusive and squared_radius.denominator == 1:
                    # Count the admitted shell using the strict disk as a cross-check.
                    inner = cap - 1
                    strict_count = sum(
                        2 * isqrt(inner - m**2) + 1
                        for m in range(-isqrt(inner), isqrt(inner) + 1)
                    )
                    boundary_modes += 2 * (transverse_count - strict_count)
            if radius <= 17:
                r = radius.numerator // radius.denominator
                brute_sizes = [
                    sum(
                        norm < squared_radius or (inclusive and norm == squared_radius)
                        for sign in (-1, 1)
                        for m in range(-r, r + 1)
                        for k in range(-r, r + 1)
                        for norm in ((sign * h) ** 2 + m**2 + k**2,)
                    )
                    for h in bottom
                ]
                assert row_sizes == brute_sizes
            print(
                f"R={radius} {'inclusive' if inclusive else 'strict'} "
                f"rows={len(bottom)} signed modes={sum(row_sizes)} "
                f"first row={row_sizes[0]} last row={row_sizes[-1]} "
                f"axes={2 * len(bottom)} boundary={boundary_modes}"
            )
    for radius in (4096, 65536, 1048576):
        assert 1 + (radius // 2) ** 2 < radius**2 < 1 + radius**2
    print("inherited crossover samples: M=R/2 strictly interior and M=R exterior, h=1")


def assembly_case(gauge, gamma):
    # Rational test states in the same coefficient algebra as the model.
    c = mul(gauge, scale(Q(5, 4), ONE))
    d = mul(gauge, scale(Q(3, 4), I))
    assert norm2(c) - norm2(d) == 1
    b_star = scale(-gamma / 2, I)
    a_star = add(ONE, scale(-1, b_star))
    assert norm2(a_star) - norm2(b_star) == 1
    assert add(a_star, b_star) == ONE
    assert add(mul(scale(-1, I), a_star), mul(I, b_star)) == (gamma, Q(-1))

    A = add(mul(conj(c), a_star), scale(-1, mul(conj(d), b_star)))
    B = add(scale(-1, mul(d, a_star)), mul(c, b_star))
    assert add(mul(c, A), mul(conj(d), B)) == a_star
    assert add(mul(d, A), mul(conj(c), B)) == b_star
    assert norm2(A) - norm2(B) == 1
    cross = mul(A, conj(B))
    cd = mul(c, d)
    phase = (Q(5, 13), Q(12, 13))
    assert mul(mul(c, phase), mul(d, conj(phase))) == cd
    expanded = add(
        scale(-norm2(a_star) - norm2(b_star), conj(cd)),
        add(
            mul(mul(conj(c), conj(c)), mul(a_star, conj(b_star))),
            mul(mul(conj(d), conj(d)), mul(b_star, conj(a_star))),
        ),
    )
    assert cross == expanded
    U = add(c, d)
    U_optical = mul(I, add(d, scale(-1, c)))
    # U and U_optical here are the physical optical state scaled by sqrt(2).
    assert scale(Q(1, 4), add(mul(U, U), mul(U_optical, U_optical))) == cd

    v, v_T = (Q(1, 2), Q(0)), (Q(2, 3), Q(-1))
    q_L, e_scale, profile = Q(7, 3), Q(11, 5), Q(9, 7)
    assert add(mul(v, conj(v_T)), scale(-1, mul(v_T, conj(v)))) == I
    u = add(mul(A, v), mul(B, conj(v)))
    u_T = add(mul(A, v_T), mul(B, conj(v_T)))
    diagonal = e_scale * (norm2(v_T) + q_L * norm2(v))
    C = scale(e_scale, add(mul(v_T, v_T), scale(q_L, mul(v, v))))
    energy = e_scale * (norm2(u_T) + q_L * norm2(u))
    assert energy - profile == (
        diagonal - profile + 2 * norm2(B) * diagonal + 2 * mul(cross, C)[0]
    )
    # An exactly current-preserving pure phase derivative at one parameter value.
    # A_p = i*k*A/2 and B_p = -i*k*B/2 while the slice forms are held fixed.
    k = Q(-7, 2)
    A_p = mul(scale(k / 2, I), A)
    B_p = mul(scale(-k / 2, I), B)
    u_p = add(mul(A_p, v), mul(B_p, conj(v)))
    u_Tp = add(mul(A_p, v_T), mul(B_p, conj(v_T)))
    derivative = 2 * e_scale * (mul(u_Tp, conj(u_T))[0] + q_L * mul(u_p, conj(u))[0])
    assert derivative == 2 * mul(mul(scale(k, I), cross), C)[0]
    return derivative


def atan_bounds(x):
    lower = sum((-1) ** n * x ** (2 * n + 1) / (2 * n + 1) for n in range(12))
    return lower, lower + x**25 / 25


def sinh_bounds(x):
    term = x
    lower = term
    for n in range(1, 12):
        term *= x**2 / ((2 * n) * (2 * n + 1))
        lower += term
    next_term = term * x**2 / (24 * 25)
    ratio_bound = x**2 / (26 * 27)
    assert ratio_bound < 1
    return lower, lower + next_term / (1 - ratio_bound)


def harmonic_check():
    # Machin's identity and alternating-series remainders give rational bounds.
    atan5_lo, atan5_hi = atan_bounds(Q(1, 5))
    atan239_lo, atan239_hi = atan_bounds(Q(1, 239))
    pi_lo = 16 * atan5_lo - 4 * atan239_hi
    pi_hi = 16 * atan5_hi - 4 * atan239_lo
    a, p = Q(4, 9), Q(3, 2)
    sinh_lo, _ = sinh_bounds(pi_lo * a)
    _, sinh_hi = sinh_bounds(pi_hi * a)
    disk_over_pi = Q(81, 97), Q(36, 97)
    assert mul(disk_over_pi, (Q(1), -a)) == ONE
    # Factor -i from exp(-i*pi/2) combines with the derivative factor -2*i.
    # The mixed energy and the signed row count each contribute a factor of two.
    assert scale(4, mul(scale(-2, I), scale(-1, I))) == scale(-8, ONE)
    # Uses the conditional formula and the gamma modulus identity.
    # Squared modulus of the e^(i*theta) coefficient, at p=3/2.
    factor = 4 * a**2 / (p**4 * (1 + a**2))
    lower = factor * (pi_lo / sinh_hi) ** 2
    upper = factor * (pi_hi / sinh_lo) ** 2
    digits = 10**9
    lo = floor(lower * digits)
    hi = ceil(upper * digits)
    assert 0 < lo < hi
    print(f"h=1 disk factor divided by pi: {disk_over_pi[0]} + i*{disk_over_pi[1]}")
    print(f"conditional |[exp(i*theta)] P_1(theta,3/2)|^2 in ({lo}/{digits},{hi}/{digits})")


def main():
    lattice_cases()
    derivatives = [
        assembly_case(gauge, gamma)
        for gauge in (ONE, (Q(3, 5), Q(4, 5)))
        for gamma in (Q(0), Q(2, 7), Q(-2, 7))
    ]
    assert all(derivatives)
    print("exact inverse, current, optical product, energy and pure phase derivative: 6 cases")
    print("exact phase derivatives:", ", ".join(map(str, derivatives)))
    harmonic_check()


if __name__ == "__main__":
    main()
