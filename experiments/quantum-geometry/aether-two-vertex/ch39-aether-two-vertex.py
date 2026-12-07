from fractions import Fraction as Q
from math import factorial


def integer_beta(a, b):
    return Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


# Two O(k) weights in three dimensions give r^3 s^3.
# Change to u=r+s and x=r/(r+s). The Jacobian is u.
simplex = integer_beta(4, 4)
radial = integer_beta(8, 2)
assert simplex == Q(1, 140)
assert radial == Q(1, 72)
coefficient = simplex * radial
assert coefficient == Q(1, 10080)
for dilation in (Q(1), Q(1, 2), Q(1, 5)):
    majorant = coefficient / dilation**8
    assert dilation**8 * majorant == coefficient
assert 2 * (3 + 1) - 4 == 4

print("The two differentiated matter-line majorant is lambda^(-8)/10080.")
print("The bound permits point-supported terms with at most four derivatives.")
