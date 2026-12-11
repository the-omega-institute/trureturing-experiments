"""Replay exact quantities for the #3069 oblique extension."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def check_signed_sum():
    # Rational geometry of a slice and two nonzero transverse components.
    a, b, L = F(3, 5), F(7, 4), F(8, 7)
    v = b * a**2
    beta = b / a
    for R in (F(2), F(13, 4), F(17, 4)):
        square = R**2
        bound = isqrt(square.numerator // square.denominator)
        modes = [n for n in product(range(-bound, bound + 1), repeat=3)
                 if 0 < sum(i*i for i in n) <= square]
        for p1, p2, p3 in ((2, 3, -4), (-2, 3, -4), (0, 3, -4), (2, 0, 0)):
            kt_sq = (p1 / b)**2 + (p2*p2 + p3*p3) / a**2
            raw_factor = p1*p1 + (p2*p2 + p3*p3) * beta**2
            assert kt_sq * b**2 == raw_factor
            w = ((p2*p2 + p3*p3) / a**2) / kt_sq
            for plane in (False, True):
                direct = longitudinal = gradient_L = gradient_T = F(0)
                for i, j, k in modes:
                    if (i == 0) != plane:
                        continue
                    K_sq = j*j + k*k
                    # Independent test weights for the kinetic and gradient sums.
                    gradient_weight = F(1 + i*i, 1 + K_sq)
                    kinetic_weight = F(1 + K_sq, 1 + i*i)
                    q_L = (v / L)**2 * i*i / b**2
                    q_T = (v / L)**2 * K_sq / a**2
                    projection = p1*i / b**2 + (p2*j + p3*k) / a**2
                    direct += kinetic_weight + gradient_weight * (v / L)**2 * projection**2 / kt_sq
                    longitudinal += kinetic_weight + gradient_weight * q_L
                    gradient_L += gradient_weight * q_L
                    gradient_T += gradient_weight * q_T
                assert direct == longitudinal + w * (gradient_T / 2 - gradient_L)
                if plane:
                    assert gradient_L == 0
                # Exact endpoint plane cancellation for arbitrarily large plane sums.
                for endpoint_plane in (F(0), F(10)**30):
                    assert (direct + endpoint_plane) - endpoint_plane == direct
    for R in (F(8), F(69, 8), F(123, 10), F(256)):
        positive = R // 2 + (-R // 4) + 1
        signed = 2 * (R // 4) + 1
        assert F(1, 2)**2 * 2 + F(1, 4)**2 == F(9, 16) < 1
        assert positive >= R/8 and signed >= R/4
        assert positive**2 * signed >= R**3/256
    print("PASS exact signed oblique sums by sector, raw factor and fixed-slice box")


def check_window_and_profiles():
    ell_max = F(1, 12)
    alpha = ell_max / (1 - ell_max/2)
    growth = F(1, 4)
    drop = 1 - growth
    assert alpha == F(2, 23)
    assert drop * F(2, 3) / ell_max == 6
    assert alpha - 1 == -F(21, 23) < -F(1, 5)
    assert alpha - 1 + 2*growth == -F(19, 46)
    beta_decay = drop * (1/ell_max - F(3, 2))
    assert beta_decay == F(63, 8)
    assert -beta_decay + 3 + growth < 0 and -beta_decay + 2*growth < 0

    # F_L and F coefficients in units pi, at Z and 1/Z respectively.
    squares = []
    for order in (0, 1):
        c_order = F(1, 4) - order**2
        imaginary_a1 = c_order / 2
        a2 = -c_order * (2 + c_order) / 8
        squares.append((F(1, 2), (imaginary_a1**2 + 2*a2) / 2))
    assert squares == [(F(1, 2), -F(1, 16)), (F(1, 2), F(3, 16))]
    # Integrals in units pi^2. Linear moment and logarithmic coefficient.
    I_L = (2 * (F(1, 2) - F(1, 4)) * squares[0][0], 2 * squares[0][1])
    I = (sum(a for a, _ in squares)/2, 2 * sum(b for _, b in squares))
    assert I_L == (F(1, 4), -F(1, 8))
    assert I == (F(1, 2), F(1, 4))
    for w in (F(0), F(1, 5), F(3, 4), F(1)):
        assert (I[0] - w*I_L[0], I[1] - w*I_L[1]) == (
            (1 - w/2)/2, (1 + w/2)/4)

    for ell in (ell_max, F(1, 23), F(1, 512)):
        d, nu = 2-ell, 1-3*ell/2
        L = 1 / nu
        J_sq = F(2, 3) * (L*L - 1)
        assert 0 < J_sq <= F(10, 49)
        assert J_sq/(L+1) == L*ell
        assert d-nu == 1+ell/2
        slope = F(1, 2) * (1/d - 1/(d+2*nu))
        assert 2*d*slope == 2*nu/(d+2*nu)
        assert 2*d*slope - F(1, 2) == -ell/(d+2*nu) < 0
        assert d*d/(2*(d-nu)**2) > 1
    # A lower bound for the transverse factor on the whole charge interval.
    assert (2-ell_max)**2/(2*(1+ell_max/2)**2) == F(1058, 625) > 1
    print("PASS exact angular coefficients, uniform error powers and degenerating control")


def check_weak_charge():
    for j in (2, 3, 10):
        R, ell, A_R = j**8, F(1, j**9), j
        assert 0 < ell <= F(1, 12) and 1 <= A_R**4 <= R
        # Verify x^ell via exponents. Constructing x would be unnecessary.
        assert (-16*j**9) * ell == -16 and A_R*ell/R == F(1, j**16)
        assert ell*R == F(1, j) and A_R*ell*R == 1
    lambda_zero = 1 / F(3, 2)**2  # g(1) at L=S=1, A=3
    assert lambda_zero == F(4, 9)
    assert F(1, 2) * (1-F(3, 4)/2) == F(5, 16)  # in units pi^2
    for s in (F(0), F(1, 4), F(1, 2), F(1)):
        t_sq = s*(s+2)/3
        W = 1+s
        assert W*W == 1+3*t_sq
        w = 3*t_sq/(1+3*t_sq)
        B_sq = (W/(1+W))**2
        coefficient = B_sq * (1-w/2) * lambda_zero / 2
        assert coefficient == B_sq * (1 + 1/W**2) / 9
        if s == 0:
            assert (B_sq, coefficient) == (F(1, 4), F(1, 18))
        elif s == 1:
            assert w == F(3, 4)
            assert (B_sq, coefficient) == (F(4, 9), F(5, 81))
    print("PASS weak charge: matched 5 pi^2/16; weighted baseline 4/9 + 5 pi/81")
    print("PASS weak charge: fixed-s affine profile and iterated constants 1/4, 1/4 + pi/18")


def check_fixed_charge():
    ell, A_power = F(1, 12), F(1, 8)
    nu = 1-3*ell/2
    L, d = 1/nu, 2-ell
    transverse_d = d-nu
    assert (L, d, nu, transverse_d) == (F(8, 7), F(23, 12), F(7, 8), F(25, 24))
    assert (-F(21, 2))*ell == A_power-1 and 12*ell == 1
    assert 0 < A_power <= F(1, 4)
    assert -F(21, 2) * nu == -F(147, 16)  # decay power of beta at fixed charge
    assert (1-F(1, 2)) / 2 == F(1, 4)  # matched, in units pi^2
    axial = ell/(2*L*d*d)
    transverse = ell/(4*L*transverse_d**2)
    assert (axial, transverse, transverse/axial) == (F(21, 2116), F(21, 1250), F(1058, 625))
    assert ell/transverse_d == F(2, 25) and ell/d == F(1, 23)
    assert 4*ell/(3*L*d*d) == F(14, 529)
    assert 4*ell/(3*L*transverse_d**2) == F(56, 625)
    print("PASS fixed charge: matched pi^2/4; weighted 21 pi/1250 versus 21 pi/2116")
    print("PASS fixed charge: profile powers 2/25 and 1/23; endpoints 14/529 and 56/625")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with python3 -IB to enable assertions.")
    check_signed_sum()
    check_window_and_profiles()
    check_weak_charge()
    check_fixed_charge()
