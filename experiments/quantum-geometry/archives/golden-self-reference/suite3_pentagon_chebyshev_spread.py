"""Integer polynomial identities, quadratic algebra, and independent Arb trig enclosures."""

from flint import arb
from sympy import Poly, QQ, ZZ, chebyshevt, chebyshevu, sqrt, symbols

from arb_common import run_suite


def evaluate():
    x, s, y = symbols("x s y")
    t5 = chebyshevt(5, x)
    u4 = chebyshevu(4, x)
    minus = 4 * x**2 - 2 * x - 1
    plus = 4 * x**2 + 2 * x - 1
    quartic_in_s = 16 * s**2 - 20 * s + 5
    spread = s * quartic_in_s**2
    for left, right, variable in (
        (t5, 16 * x**5 - 20 * x**3 + 5 * x, x),
        (u4, 16 * x**4 - 12 * x**2 + 1, x),
        (t5 + 1, (x + 1) * minus**2, x),
        (t5 - 1, (x - 1) * plus**2, x),
        (u4, minus * plus, x),
        (1 - t5**2, (1 - x**2) * u4**2, x),
        (spread.subs(s, 1 - x**2), 1 - t5**2, x),
        (16 * (1 - s)**2 - 12 * (1 - s) + 1, quartic_in_s, s),
        ((y - 1)**2 + (y - 1) - 1, y**2 - y - 1, y),
    ):
        assert Poly(left, variable, domain=ZZ) == Poly(right, variable, domain=ZZ)
    assert Poly(quartic_in_s, s, domain=ZZ).discriminant() == 16 * 5 == 80

    algebraic = QQ.algebraic_field((1 + sqrt(5)) / 2)
    one = algebraic.one
    phi = algebraic.unit
    x1 = phi / 2
    x2 = (phi - 1) / 2
    s1 = one - x1**2
    s2 = one - x2**2
    sqrt5_exact = algebraic.from_sympy(sqrt(5))
    assert s1 == ((3 * one - phi) / 4) == (5 - sqrt5_exact) / 8
    assert s2 == ((2 + phi) / 4) == (5 + sqrt5_exact) / 8
    assert s1 + s2 == 5 * one / 4
    assert s1 * s2 == 5 * one / 16
    assert s2 / s1 == phi + 1 == phi**2
    assert s1 / s2 == one / phi**2
    assert one - 2 * s1 == x2 and one - 2 * s2 == -x1
    assert 4 * x1**2 - 2 * x1 - 1 == algebraic.zero
    assert 4 * x2**2 + 2 * x2 - 1 == algebraic.zero

    phi_ball = (1 + arb(5).sqrt()) / 2
    x1_ball, x2_ball = phi_ball / 2, (phi_ball - 1) / 2
    s1_ball, s2_ball = (3 - phi_ball) / 4, (2 + phi_ball) / 4
    angle = arb.pi() / 5
    balls = {
        "x1": x1_ball, "x2": x2_ball, "s1": s1_ball, "s2": s2_ball,
        "phi^2": phi_ball**2, "s1/s2": s1_ball / s2_ball,
        "cos(pi/5)": angle.cos(), "cos(2*pi/5)": (2 * angle).cos(),
        "sin^2(pi/5)": angle.sin()**2, "sin^2(2*pi/5)": (2 * angle).sin()**2,
    }
    # The Chebyshev factorizations single out the corresponding real cosine roots.
    assert arb(1) / 2 < x1_ball < 1 and 0 < x2_ball < arb(1) / 2
    for formula, trig in (("x1", "cos(pi/5)"), ("x2", "cos(2*pi/5)"),
                          ("s1", "sin^2(pi/5)"), ("s2", "sin^2(2*pi/5)")):
        assert balls[formula].overlaps(balls[trig])

    polys = {"T5": (t5, x), "T5+1": (t5 + 1, x), "T5-1": (t5 - 1, x), "U4": (u4, x),
             "1-T5^2": (1 - t5**2, x), "S5": (spread, s), "U4(sqrt(1-s))": (quartic_in_s, s)}
    return {
        "coefficients_descending": {
            key: list(map(int, Poly(poly, variable, domain=ZZ).all_coeffs()))
            for key, (poly, variable) in polys.items()
        },
        "spread_quadratic_discriminant": 80,
        "quadratic_field_identities": {
            "x1": "phi/2", "x2": "(phi-1)/2", "s1": "(3-phi)/4 = (5-sqrt(5))/8",
            "s2": "(2+phi)/4 = (5+sqrt(5))/8", "s1+s2": "5/4", "s1*s2": "5/16",
            "s2/s1": "phi+1 = phi^2", "s1/s2": "phi^-2", "1-2*s1": "x2", "1-2*s2": "-x1",
        },
        "live_polynomial_translation": "(y-1)^2 + (y-1) - 1 = y^2-y-1",
    }, balls


if __name__ == "__main__":
    run_suite("suite3", evaluate)
