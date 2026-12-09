from fractions import Fraction as Q


IDENTITY = (1, 0, 0, 0)


def multiply(left, right):
    a, b, c, d = left
    p, q, r, s = right
    return (a*p - b*q - c*r - d*s, a*q + b*p + c*s - d*r,
            a*r - b*s + c*p + d*q, a*s + b*r - c*q + d*p)


def conjugate(quaternion):
    a, b, c, d = quaternion
    return (a, -b, -c, -d)


def return_amplitude(quaternion):
    a, b, c, d = quaternion
    # The calibrated axis is (1, 1, 0)/sqrt(2) in this test frame.
    parallel_squared = (b+c)**2 / 2
    transverse_squared = b*b+c*c+d*d - parallel_squared
    return a*a + parallel_squared/3 - 2*transverse_squared/3


def check_exact_terminal_product():
    block = (Q(1, 2),) * 4
    displacement = (Q(3, 5), Q(4, 5), 0, 0)
    twist = (Q(7, 9), Q(4, 9), Q(4, 9), 0)
    for quaternion in (block, displacement, twist):
        assert multiply(quaternion, conjugate(quaternion)) == IDENTITY

    nominal_power = displacement_power = product = IDENTITY
    for _ in range(1, 15):
        following_power = multiply(block, nominal_power)
        perturbed_block = multiply(multiply(following_power, displacement), conjugate(nominal_power))
        product = multiply(perturbed_block, product)
        nominal_power = following_power
        displacement_power = multiply(displacement, displacement_power)
        assert product == multiply(nominal_power, displacement_power)
        rotated = multiply(multiply(twist, nominal_power), conjugate(twist))
        assert return_amplitude(rotated) == return_amplitude(nominal_power)
    print('PASS: reachable terminal products and invariance under a fixed latitude twist.')


def check_gradient():
    for scalar_squared in (Q(0), Q(1, 90), Q(2, 9), Q(5, 6), Q(1)):
        remaining = 1 - scalar_squared
        axial_squared = Q(2, 3) * remaining
        transverse_squared = Q(1, 3) * remaining
        value = scalar_squared + axial_squared/3 - 2*transverse_squared/3
        squared_linear_norm = scalar_squared + axial_squared/9 + 4*transverse_squared/9
        assert value == scalar_squared
        assert squared_linear_norm-value**2 == (2+7*scalar_squared)/9 - scalar_squared**2
    print('PASS: exact return quadratic and half-turn gradient squared 2/9.')


if __name__ == '__main__':
    check_exact_terminal_product()
    check_gradient()
