"""Finite rational identity checks for the Einstein-frame magnetic DBI energy."""
from fractions import Fraction as Q
from itertools import product
import json


def manifest(k,z):
    if k == 4:
        a,b=z
        return -8*(a+b)-4*(a-b)**2
    if k == 3:
        a,=z
        return -7-4*a-4*a*a
    if k == 2:
        a,=z
        return -12-4*a*a
    return -15 if k == 1 else -16


def certify():
    grid = (Q(0),Q(1,2),Q(1))
    data = []
    for k in range(5):
        m = k//2
        for z in product(grid, repeat=m):
            slope = 8-k+2*sum(z)
            slope_derivative = 8*sum(u*(1-u) for u in z)
            coefficient = (slope-4)*(slope-12)+slope_derivative
            if coefficient != manifest(k,z):
                raise ArithmeticError((k,z))
        # Both expressions have degree at most two in each variable.
        # Equality on this unisolvent tensor grid is a polynomial identity.
        data.append(dict(wrapped_dimension=k,skew_blocks=m,degree_per_variable=2,
                         exact_interpolation_nodes=3**m,unmagnetized_factor=manifest(k,(Q(0),)*m).numerator))
    return data


if __name__ == "__main__":
    print(json.dumps(certify(),indent=2))
