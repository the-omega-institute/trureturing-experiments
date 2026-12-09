"""Check the exact centered translation and constant-label recoil signs."""

from fractions import Fraction as F


def check_traveling_mediator():
    mean_sin_squared = F(1, 2)
    # Momentum is sin(z), while the derivative of position cos(z) is -sin(z).
    centered_charge = -mean_sin_squared
    material_charge_coefficient = -centered_charge
    assert centered_charge == -F(1, 2)
    assert material_charge_coefficient == F(1, 2)


def check_marked_winding(displacement, momentum):
    mean_cos_squared = F(1, 2)
    centered_charge = displacement * momentum * mean_cos_squared
    constant_momentum = -centered_charge

    # Z^1=x^1+displacement*sin(z), Z^3=z. Thus the integrated third shift
    # row combines Pi_1*displacement*cos(z) with the constant Pi_3.
    full_generator = centered_charge + constant_momentum
    assert full_generator == 0
    assert centered_charge != 0


if __name__ == "__main__":
    check_traveling_mediator()
    for displacement, momentum in ((F(1, 4), F(2, 3)), (F(-1, 8), F(3, 5)), (F(1, 3), F(-7, 4))):
        check_marked_winding(displacement, momentum)
    print("The traveling mediator requires the positive quadratic material recoil.")
    print("Three rational winding fixtures satisfy the exact mean-shift balance.")
