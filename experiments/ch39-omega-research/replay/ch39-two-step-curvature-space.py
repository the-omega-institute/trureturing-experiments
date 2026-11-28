"""Exact rank of the relaxed curvature map for a fixed scalar-heavy example."""

from itertools import combinations
from sympy import GF
from sympy.polys.matrices import DomainMatrix


def verify(prime, root):
    field = GF(prime)
    imaginary = next(i for i in range(1, prime) if i*i % prime == prime-1)
    masses = {1: field(2), -1: field(3)}
    gradients = {1: (1, 2, 4, 8), -1: (-2, 3, 1, 5)}

    def jet(site, degree):
        return [field((imaginary*n)**degree * pow(root, (2*site*n) % 5, prime))
                for n in range(-6, 7)]

    def difference(site, degree):
        return [a-masses[site]*b for a, b in zip(jet(site, degree), jet(0, degree))]

    def matrix(rows):
        return DomainMatrix(rows, (len(rows), len(rows[0])), field)

    centers = (0, 1, -1, 2, -2)
    # Five zeros, five first derivatives, the two second-derivative contrasts
    # and the central second derivative uniquely specify the restricted scalar.
    rows = [jet(site, 0) for site in centers] + [jet(site, 1) for site in centers]
    rows += [difference(site, 2) for site in masses] + [jet(0, 2)]
    third = matrix([difference(site, 3) for site in masses]) * matrix(rows).inv()
    responses = third.to_list()

    # Common heavy slopes occupy input slots 8 and 9. Slot 12 can vary by circle.
    output = []
    for line, pair in enumerate(combinations(range(5), 2)):
        w = [2-5*int(i in pair) for i in range(4)]
        for site, response in zip(masses, responses):
            slope = field(sum(a*b for a, b in zip(w, gradients[site])))
            local = [field.zero]*10
            local[line] = response[12]-3*slope
            output.append([response[8], response[9], *local])
    assert matrix(output).rank() == 12
    print(prime, "relaxed 20 by 12 curvature response has rank 12")


if __name__ == "__main__":
    verify(101, 95)
    verify(181, 59)
