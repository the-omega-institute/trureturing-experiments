"""Exact rational inputs and symmetric-power blocks for Chapter 39."""

from fractions import Fraction as Q
from math import comb, lcm

RETENTION = Q(4118, 4165)
SLOPES = (Q(21, 50), Q(1), Q(50, 21), Q(1, 2))


def input_state(slope):
    scale = 1 + slope * slope
    return (1 / scale, RETENTION * slope / scale, slope * slope / scale)


def normalized_square(state):
    a, b, d = state
    scale = a*a + 2*b*b + d*d
    return ((a*a + b*b) / scale, b * (a + d) / scale, (b*b + d*d) / scale)


INPUTS = tuple(map(input_state, SLOPES))
TARGETS = tuple(map(normalized_square, INPUTS))


def matrix(entries):
    a, b, d = entries
    return [[a, b], [b, d]]


def sector_data(copies, singlets):
    degree = copies - 2*singlets
    multiplicity = comb(copies, singlets) - (comb(copies, singlets-1) if singlets else 0)
    metric = [comb(degree, j) for j in range(degree + 1)]
    return degree, multiplicity, metric


def input_form(state, copies, singlets):
    """Matrix elements in the unnormalized Dicke basis, with multiplicity."""
    degree, multiplicity, metric = sector_data(copies, singlets)
    a, b, d = state
    scale = multiplicity * (a*d - b*b)**singlets

    def entry(row, col):
        return scale * metric[row] * sum(
            comb(row, overlap) * comb(degree-row, col-overlap)
            * a**(degree-row-col+overlap) * b**(row+col-2*overlap) * d**overlap
            for overlap in range(max(0, row+col-degree), min(row, col)+1)
        )

    return [[entry(i, j) for j in range(degree + 1)] for i in range(degree + 1)]


def integer_form(state, copies, singlets):
    """Return the Dicke form as an integer matrix over one denominator."""
    degree, multiplicity, metric = sector_data(copies, singlets)
    denom = lcm(*(q.denominator for q in state))
    a, b, d = [int(q * denom) for q in state]
    factor = multiplicity * (a*d - b*b)**singlets
    polynomial = [metric[j] * a**(degree-j) * b**j for j in range(degree+1)]
    columns = []
    for i in range(degree+1):
        columns.append([factor * metric[i] * p for p in polynomial])
        if i == degree:
            break
        quotient = []
        previous = 0
        for p in polynomial[:-1]:
            previous, remainder = divmod(p - b*previous, a)
            if remainder:
                raise ArithmeticError("non-exact polynomial division")
            quotient.append(previous)
        polynomial = [b*u + d*v for u, v in zip(quotient+[0], [0]+quotient, strict=True)]
    return list(map(list, zip(*columns, strict=True))), denom**copies
