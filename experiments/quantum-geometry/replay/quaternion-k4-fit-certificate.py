"""Rational endpoint and face-stress inequalities for E.8.1.15."""
from fractions import Fraction as F
from math import factorial


def atan_sum(x, terms):
    return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(terms))


def cosine_sum(x, terms):
    return sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(terms))


def check_high_defect_endpoint():
    # Machin's identity and adjacent alternating sums enclose pi.
    pi_low, pi_high = F(314159, 100000), F(314160, 100000)
    assert pi_low < 16*atan_sum(F(1, 5), 8) - 4*atan_sum(F(1, 239), 9)
    assert 16*atan_sum(F(1, 5), 9) - 4*atan_sum(F(1, 239), 8) < pi_high

    # Arguments are multiples of pi in [0, 5/8], where cosine decreases.
    def cosine_interval(low, high):
        return cosine_sum(pi_high*high, 8), cosine_sum(pi_low*low, 9)

    beta_low, beta_high = F(60817, 100000), F(60818, 100000)
    low_cos = cosine_interval(beta_low/2, beta_low/2)[0]
    high_cos = cosine_interval(beta_high/2, beta_high/2)[1]
    assert low_cos > 0 and low_cos**2 > F(1, 3) > high_cos**2

    endpoint = F(5, 8)
    x_low, _ = cosine_interval(endpoint, endpoint)
    t_low, t_high = cosine_interval(endpoint*beta_low, endpoint*beta_high)
    assert -1 < x_low < 0 and 0 < t_low <= t_high < F(2, 5)
    # P_x(t) is decreasing in x and increasing in t on this range.
    assert (4 + x_low)*t_high**2 + (1 - x_low)*t_high - 1 < 0
    print("High-defect polynomial at 5*pi/8 verified.")


def check_face_stress_bound():
    trace_floor = -F(2, 5)
    t_low, t_high = F(11, 30), F(7, 12)
    # cos(5*pi/8) = -sqrt(2-sqrt(2))/2 and t < 1/sqrt(3).
    assert F(34, 25)**2 < 2
    assert (4 + trace_floor)*t_low**2 + (1 - trace_floor)*t_low - 1 < 0
    assert F(1, 3) < t_high**2
    # tau = 1 + nu/6 bounds the total of the half-chords.
    assert 1 + F(3, 20)*F(4, 3)**2/6 == F(47, 45)
    assert F(3, 20)*F(47, 45)**2 < F(1, 6)
    tau_max = 1 + F(1, 36)
    c_max = F(4, 27)
    assert c_max*tau_max**2 < F(1, 2)
    assert tau_max**2/2 < F(3, 5) and c_max*tau_max**4 < 1
    assert 1-t_high**2 > F(4, 5)**2
    assert 6*t_low*(4 - 2*F(3, 5)) > 3/F(4, 5)
    # On each closed nu interval use the larger tau and larger C.
    count = 0
    for t in (t_low, t_high):
        s2 = 1 - t*t
        for i in range(32):
            nu_lo, nu_hi = F(i, 192), F(i+1, 192)
            tau = 1 + nu_hi/6
            c = c_max*(1 - 6*nu_lo)
            u = tau**2*(F(1, 3) + nu_hi)
            det_squared = c*tau**4*(1 - c*tau**2)
            gap = trace_floor - (4*t**3 - 3*t) - 2*t*s2*u
            assert gap > 0 and gap**2 > s2**3*det_squared, (t, i)
            count += 1
    print(f"Face-stress inequality verified on 32 closed intervals at two endpoints ({count} checks).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the rational inequalities are checked.")
    check_high_defect_endpoint()
    check_face_stress_bound()
