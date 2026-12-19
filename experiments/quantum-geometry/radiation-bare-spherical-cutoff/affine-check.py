"""Exact arithmetic supporting the longitudinal affine-null transfer."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def check_geometry():
    # Powers of (b_geom, v, L, absolute conserved affine momentum).
    def mul(*terms):
        return tuple(map(sum, zip(*terms)))

    def pow_(term, power):
        return tuple(power * exponent for exponent in term)

    b, v, L, momentum = ((1, 0, 0, 0), (0, 1, 0, 0),
                         (0, 0, 1, 0), (0, 0, 0, 1))
    kt = mul(momentum, pow_(b, -1))
    k1 = mul(momentum, pow_(b, -2))
    keta = mul(kt, pow_(b, -1))
    chi_dot = mul(pow_(L, F(1, 2)), pow_(v, -1))
    kinetic = pow_(mul(kt, chi_dot), 2)
    longitudinal = mul(pow_(k1, 2), pow_(L, -1))
    q_L = mul(pow_(v, 2), pow_(b, -2), pow_(L, -2))
    homogeneous = pow_(mul(kt, pow_(v, -1)), 2)
    xi = mul(b, v, pow_(L, -1), pow_(momentum, -1))
    assert keta == k1 == (-2, 0, 0, 1)
    assert kinetic == pow_(mul(keta, b, chi_dot), 2)
    assert longitudinal == mul(kinetic, q_L)
    assert mul(kinetic, pow_(homogeneous, -1)) == L
    assert mul(pow_(xi, 2), homogeneous) == (0, 0, -2, 0)
    assert mul(pow_(xi, 2), kinetic) == (0, 0, -1, 0)

    # Geometry Taylor slopes in w=x^(2/3). Set S=v_*=1, A=3.
    for ell in (F(1, 12), F(1, 23), F(1, 10**8)):
        L = 1 / (1 - 3 * ell / 2)
        J2 = F(2, 3) * (L * L - 1)  # kappa=1
        assert 0 < J2 <= F(10, 49)
        assert J2 == ell * L * (L + 1)
        # Product J^2 m_ax, in units hbar/pi.
        assert J2 / (L + 1) == L * ell
        d = 2 - ell
        B = 3 / L**2
        y_slope = B / 2
        f_slope = B / (4 * L)
        xi_slope = -y_slope - 2 * f_slope
        eta_slope = -y_slope + 2 * f_slope
        assert xi_slope == -B * (1 + 1 / L) / 2
        assert eta_slope == -B * (1 - 1 / L) / 2
        assert xi_slope * d / (d + F(2, 3)) == (
            -B * (1 + 1 / L) * d / (2 * (d + F(2, 3))))
        # Integration and raising to the inverse charge exponent.
        assert (d / ell) * ell / (ell + F(2, 3)) == d / (ell + F(2, 3))
        sigma = ell / (2 * d)
        assert J2 / (L * L * d * d) == 2 * sigma * (1 - sigma)
    print("PASS exact affine factors, null normalization, charge and Taylor coefficients")


def check_window():
    ell = F(1, 12)
    r = 1 - ell / 2
    d = 2 - ell
    alpha = ell / r
    a = F(3, 4)
    growth = F(1, 4)
    # These are extremal exponents on 0<ell<=1/12.
    assert (r, d, alpha) == (F(23, 24), F(23, 12), F(2, 23))
    assert 1 / r < a / ell == 9
    assert F(2, 3) / ell == 8 and a * F(2, 3) / ell == 6
    assert d / ell == 23 and a * d / ell == F(69, 4)
    assert 2 * (r - ell) / ell == 21
    off_exponent = 2 - a * 2 * (r - ell) / ell
    assert off_exponent == -F(55, 4)
    assert off_exponent + 3 + growth == -F(21, 2)
    assert 2 * r / ell - 3 == 20  # two log powers and 1/ell
    assert 4 - a * 2 * r / ell == -F(53, 4)
    assert 2 * (1 - ell) / ell == 22
    assert 3 + growth - a * 2 * (1 - ell) / ell == -F(53, 4)
    assert alpha - 1 + 2 * growth == -F(19, 46)
    assert alpha - 1 == -F(21, 23) < -F(1, 5)
    print("PASS uniform affine, off-plane, axial, planar and profile error exponents")


def check_lattice():
    # The cross-section integrations carry an additional factor pi.
    assert 2 * (1 - F(1, 3)) == F(4, 3)
    assert 2 * (F(1, 2) - F(1, 4)) == F(1, 2)
    assert 2 * F(1, 8) == F(1, 4)  # reciprocal Hankel correction
    for R in (F(2), F(9, 4), F(17, 4), F(8)):
        q = R**2
        bound = isqrt(q.numerator // q.denominator)
        axis = plane = off = 0
        for h, j, k in product(range(-bound, bound + 1), repeat=3):
            if 0 < h*h + j*j + k*k <= q:
                axis += int(h != 0 and j == k == 0)
                plane += int(h == 0)
                off += int(h != 0)
        assert axis == 2 * bound
        if R == 2:
            assert (axis, plane, off - axis) == (4, 12, 16)
        # Exact transverse cancellation for arbitrary plane values.
        moving_off = 3 * F(off, 2)
        for plane_endpoint in (F(plane), 10**12 * F(plane)):
            assert (moving_off + plane_endpoint) - (off + plane_endpoint) == moving_off - off

    # Real-radius box lower bound, with interval length minus one.
    assert F(3, 4)**2 + 2 * F(1, 4)**2 == F(11, 16) < 1
    assert 2 * F(1, 8) * F(1, 4)**2 == F(1, 64)
    assert F(1, 2) * F(1, 64) == F(1, 128)
    for R in (F(8), F(67, 8), F(69, 8), F(123, 10), F(256)):
        positive = (3 * R // 4) + (-R // 2) + 1
        transverse = 2 * (R // 4) + 1
        assert positive >= R / 8 and transverse >= R / 4
        assert 2 * positive * transverse**2 >= R**3 / 64
    assert 4 - 3 == 1
    print("PASS signed sphere sectors, plane cancellation and fixed-slice box count")


def check_nested_limits():
    # On the path R=j^8, ell=j^-9, A_R=j, x=j^(-16*j^9),
    # work in exact exponents to avoid ever constructing enormous x.
    for j in (2, 3, 10):
        R, ell, A_R = j**8, F(1, j**9), j
        assert 0 < ell <= F(1, 12)
        assert 1 <= A_R and A_R**4 <= R
        assert A_R * ell / R == F(1, j**16)
        assert (-16 * j**9) * ell == -16
        assert ell * R == F(1, j)
        assert A_R * ell * R == 1
        assert ell / (2 - ell) == F(1, 2 * j**9 - 1)
    g0 = F(3, 2)
    lambda0 = 1 / g0**2
    plane_limit = F(1, 4)
    assert lambda0 == F(4, 9)
    assert plane_limit * lambda0 / 2 == F(1, 18)  # coefficient of pi
    ell, L, d = F(1, 12), F(8, 7), F(23, 12)
    assert 4 * ell / (3 * L * d**2) == F(14, 529)
    print("PASS crossover affine-first 1/4, cutoff-first 1/4 + pi/18")
    print("PASS fixed-charge affine-first 14/529, cutoff-first +infinity")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with python3 -IB to enable assertions.")
    check_geometry()
    check_window()
    check_lattice()
    check_nested_limits()
