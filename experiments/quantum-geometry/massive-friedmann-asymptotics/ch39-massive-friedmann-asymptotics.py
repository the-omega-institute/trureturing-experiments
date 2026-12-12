"""Exercise triangular coefficient extraction and the scaled tail barrier."""

from fractions import Fraction as Q
from math import exp, log


def mock_constraint(coefficients, degree):
    """A model with u' at degree j and matter dependence two orders later."""
    matter = {4: Q(3, 7), 5: Q(5, 9), 6: Q(-1, 11)}
    higher = sum(coefficients.get(i, 0)*coefficients.get(degree-i, 0)
                 for i in range(4, degree-3))
    return ((1-4*degree)*coefficients.get(degree, 0)
            + higher - matter.get(degree, 0)
            - Q(2, 3)*coefficients.get(degree-2, 0))


def check_triangular_recursion():
    coefficients = {}
    for degree in range(4, 13):
        coefficients[degree] = mock_constraint(coefficients, degree)/Q(4*degree-1)
        assert all(mock_constraint(coefficients, j) == 0 for j in range(4, degree+1))
    assert coefficients[4] == Q(-1, 35)
    assert coefficients[5] == Q(-5, 171)
    assert coefficients[6] == Q(127, 26565)
    print("Triangular Laurent recursion exact for nine illustrative coefficients.")


def check_boundary_barrier():
    epsilon, ray_coefficient, barrier_constant = 0.01, 2, 0.2
    for sigma in (16, 24, 64, 256, 1024):
        start = max(4, (4*epsilon*ray_coefficient*sigma*(sigma+1))**0.25)
        assert epsilon*ray_coefficient*sigma*(sigma+1)/start**4 <= 0.250000001
        for ratio in (1, 1.0001, 1.001, 1.01, 1.1, 4):
            time = start*ratio
            logarithm = sigma*log(ratio) - barrier_constant*(time*time-start*start)/epsilon**0.5
            assert exp(logarithm) <= 1
    print("The scaled boundary barrier stays below one through weight 1024.")


if __name__ == "__main__":
    check_triangular_recursion()
    check_boundary_barrier()
