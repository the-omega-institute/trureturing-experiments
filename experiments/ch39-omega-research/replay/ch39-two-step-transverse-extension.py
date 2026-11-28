"""Exact Fourier restriction ranks and cubic jets invisible on center circles."""
from itertools import combinations, product
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ, expand, symbols


def directed(i, j):
    return tuple(int(a == i)-int(a == j) for a in range(5))


def main():
    zero = (0,)*5
    units = [tuple(sign*int(i == j) for i in range(5))
             for j in range(5) for sign in (-1, 1)]
    words = [zero, *units]
    frequencies = sorted({tuple(x+y for x, y in zip(v, w))
                          for v, w in product(words, repeat=2)})
    assert len(frequencies) == 61
    rows = []
    for pair in combinations(range(5), 2):
        direction = [-3 if i in pair else 2 for i in range(5)]
        degrees = [sum(x*y for x,y in zip(f, direction)) for f in frequencies]
        for n in range(-6, 7):
            rows.append([int(k == n) for k in degrees])
    restriction = DomainMatrix.from_list(rows, ZZ)
    assert restriction.rank() == 55
    ranks = {}
    for charge in range(-2, 3):
        columns = [i for i, f in enumerate(frequencies) if (sum(f)-charge) % 5 == 0]
        ranks[charge] = restriction.extract(range(len(rows)), columns).rank()
    assert ranks == {-2: 15, -1: 5, 0: 15, 1: 5, 2: 15}
    cycles = []
    for i, j in combinations(range(1, 5), 2):
        arc = [(0,i), (i,j), (j,0)]
        # A common 2i factor is cleared from the Fourier coefficients of sine.
        coeffs = {directed(a,b): 1 for a,b in arc}
        coeffs.update({directed(b,a): -1 for a,b in arc})
        cycles.append([coeffs.get(f, 0) for f in frequencies])
    basis = DomainMatrix.from_list(cycles, ZZ)
    assert basis.rank() == 6
    assert (restriction*basis.transpose()).is_zero_matrix
    # The x_i^2 x_j terms for edges of the triangle basis recover its weight.
    # Taking i,j away from vertex 0 isolates the unique oriented edge (i,j).
    edges = list(combinations(range(1, 5), 2))
    cubic = [[sum(a*f[i]**2*f[j] for a,f in zip(cycle, frequencies))
              for i,j in edges] for cycle in cycles]
    assert abs(DomainMatrix.from_list(cubic, ZZ).det()) == 2**6
    # With z=exp(it), the neutral and charged quadratic lifts have the
    # independent residual harmonics 1 and exp(-it) times the common double zero.
    z = symbols("z", nonzero=True)
    split = z**-3-z**2
    conjugate = z**3-z**-2
    neutral = 2-z**5-z**-5
    assert expand(split*conjugate-neutral) == 0
    assert expand(split**2+z**-1*neutral) == 0
    for pair in combinations(range(5), 2):
        w = [2-5*int(i in pair) for i in range(5)]
        restricted = [z**degree for degree in w]
        for component, degree in zip(restricted, w):
            assert expand(5*component-sum(restricted)+split*degree) == 0
    print("circle restrictions: 55/61; six circulation jets have full cubic rank")


if __name__ == "__main__":
    main()
