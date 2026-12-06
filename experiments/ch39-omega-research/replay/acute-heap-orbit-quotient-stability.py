"""Exact small-block inverse bounds for noisy orbit laws, marginals and contact moments."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import fmpq_mat

source = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, dot, det, mul, probe = (source[name] for name in ("apply", "dot", "det", "mul", "probe"))


def unbox(matrix):
    return [[Fraction(int(value.numerator), int(value.denominator))
             for value in (matrix[i, j] for j in range(matrix.ncols()))]
            for i in range(matrix.nrows())]


def multiply(left, right):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def squared_frobenius(matrix):
    return sum(x*x for row in matrix for x in row)


def pseudo_inverse(matrix):
    """Full column rank, at most two columns."""
    transpose = matrix.transpose()
    return (transpose * matrix).inv() * transpose


fiber_histogram = Counter()
block_histogram = Counter()
max_quotient_orbit_squared = Fraction()
max_orbit_squared = Fraction()
max_marginal_squared = Fraction()
max_moment_squared = Fraction()
max_combined_squared = Fraction()

for gate in source["gates"]:
    r = apply(gate, probe)
    states = [(apply(u, probe), apply(v, probe), clock)
              for u, v, clock in source["acute_edges"](gate)]
    groups = defaultdict(list)
    vertex_rows = {}
    vertices = []
    contact = []
    for col, (u, v, clock) in enumerate(states):
        groups[clock, dot(probe, v), dot(u, r), det((probe, u, v, r))].append(col)
        vertices.append(tuple(vertex_rows.setdefault(key, len(vertex_rows))
                              for key in ((0, u), (1, v))))
        t = Fraction(dot(mul(u, (0, 1, 0, 0)), v), 310)
        contact.append((t*t, t**4))

    fibers = list(groups.values())
    fiber_histogram.update(map(len, fibers))
    assert all(len(fiber) <= 2 for fiber in fibers)
    pairs = [fiber for fiber in fibers if len(fiber) == 2]
    assert len(pairs) in (0, 3, 6)
    block_histogram[len(pairs)] += 1

    # Q is the uniform split of each orbit total. W = L B, where L
    # records both marginals and B assigns (+1,-1) within each size-two orbit.
    w = [[int(row in vertices[a]) - int(row in vertices[b]) for a, b in pairs]
         for row in range(len(vertex_rows))]
    m_q = [[sum(contact[col][power] for col in fiber)/len(fiber)
            for fiber in fibers] for power in range(2)]
    m_b = [[contact[a][power]-contact[b][power] for a, b in pairs]
           for power in range(2)]

    if not pairs:
        max_quotient_orbit_squared = max(max_quotient_orbit_squared, 1)
        max_orbit_squared = max(max_orbit_squared, 1)
        max_combined_squared = max(max_combined_squared, 1)
        continue

    W = fmpq_mat(w)
    G = W.transpose()*W
    G2 = G*G
    assert G2*G - 8*G2 + 12*G == fmpq_mat(len(pairs), len(pairs))
    assert W.rref()[1] == 2*len(pairs)//3
    # On eigenvalues 0, 2 and 6 the polynomial below is the reciprocal,
    # with zero sent to zero. Thus H is the pseudoinverse of W.
    H = ((13*G-2*G2)*W.transpose()/36)
    h = unbox(H)
    h_lq = [[sum(row[position] for col in fiber for position in vertices[col])/len(fiber)
             for fiber in fibers] for row in h]
    assert H * W * H == H

    # Columns of C span ker W and have disjoint support on three pairs.
    basis = source["primitive_kernel_basis"](w, len(pairs))
    assert len(basis) == len(pairs)//3
    assert all(len(col) == 3 and all(abs(x) == 1 for x in col.values())
               for col in basis)
    assert len(set().union(*(set(col) for col in basis))) == len(pairs)
    c = [[col.get(i, 0) for col in basis] for i in range(len(pairs))]
    assert W*fmpq_mat(c) == fmpq_mat(W.nrows(), len(basis))

    # K recovers kernel coordinates from the moment remainder.
    m_c = multiply(m_b, c)
    K = pseudo_inverse(fmpq_mat([[str(x) for x in row] for row in m_c]))
    k = unbox(K)
    m_lift_l = multiply(m_b, h)
    m_lift_o = [[x-y for x, y in zip(a, b)]
                for a, b in zip(m_q, multiply(m_b, h_lq))]

    # The orbit lift, marginal lift and kernel correction land in
    # mutually orthogonal spaces within each input block.
    quotient_orbit_squared = 1 + 2*squared_frobenius(h_lq)
    orbit_squared = quotient_orbit_squared + 6*squared_frobenius(multiply(k, m_lift_o))
    marginal_squared = 1 + 6*squared_frobenius(multiply(k, m_lift_l))
    moment_squared = 6*squared_frobenius(k)
    max_quotient_orbit_squared = max(max_quotient_orbit_squared, quotient_orbit_squared)
    max_orbit_squared = max(max_orbit_squared, orbit_squared)
    max_marginal_squared = max(max_marginal_squared, marginal_squared)
    max_moment_squared = max(max_moment_squared, moment_squared)
    max_combined_squared = max(max_combined_squared,
                                orbit_squared + marginal_squared + moment_squared)

assert fiber_histogram == {1: 27120, 2: 96}
assert block_histogram == {0: 36, 3: 24, 6: 4}
assert max_quotient_orbit_squared == 17
assert max_orbit_squared < 494**2
assert max_marginal_squared < 32**2
assert max_moment_squared == Fraction(1428125, 432) < 58**2
assert max_combined_squared < 497**2
print("Orbit class sizes", dict(sorted(fiber_histogram.items())))
print("Pair counts per terminal", dict(sorted(block_histogram.items())))
for name, bound in [
    ("quotient orbit", max_quotient_orbit_squared), ("orbit", max_orbit_squared),
    ("marginals", max_marginal_squared), ("moments", max_moment_squared),
    ("all data", max_combined_squared),
]:
    print(name, "maximum squared norm bound", bound, "approximate norm", float(bound)**0.5)
