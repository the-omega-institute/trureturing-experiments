"""Exact seven-weight index and local-anomaly certificate from a894fdacc.

The frozen input is the Schur inertia in two publicly committed documents.
No numerical eigensolver, peer file, or third-party Python package is used.
"""

from fractions import Fraction
from itertools import combinations_with_replacement, product
import json


BASE = "a894fdacc011df9cf55f87a26db9990242e087b6"
SOURCES = {
    "ch39-sm-five-index-image.md": "814e3dc60a69aa9e135746c2bf53d47954e0e755b13e343bd7357f5cb3b3f8ad",
    "ch39-real34-five-representation-indices.md": "b800a4f5ba32aad18027784dafb5ecb59f7473275693ae80a76fda91d0b0f085",
    "ch39-sm-clock38-representation-indices.md": "1e8d7bbd11ceeb84a1e14fabe881574b09c306bdf39085368da6198ba20bd0ff",
    "ch39-real34-equivariant-anomaly.md": "5dba422a972ed6d63da1631ca2fca4a12f4079f1a126a75a0f095367e2247ff6",
}
INERTIAS = {
    34: ((521, 515), (518, 518), (521, 515)),
    38: ((521, 515), (520, 516), (518, 518)),
}
# Order: Q_up, Q_down, L_neutral, L_charged, u^c, d^c, e^c.
LABELS = ("Q_up", "Q_down", "L_neutral", "L_charged", "u^c", "d^c", "e^c")
Q = (1, 1, -3, -3, -4, 2, 6)
W = (1, -1, 1, -1, 0, 0, 0)
RANKS = (3, 3, 1, 1, 3, 3, 1)
COLOR_SIGNS = (1, 1, 0, 0, -1, -1, 0)
EM = tuple((q + 3*w)//2 for q, w in zip(Q, W))  # 3 Q_em
# Roots in the (l,n) basis, with m=-3l-n. The L doublet is N*, M*.
ROOTS = ((-2, -1), (1, 1), (0, -1), (3, 1), (2, 0), (-1, 0), (-3, 0))
# Matrix columns are g, a=half(l^2), p=half(n^2), r=l.n.
IMAGE = tuple((1, x*x, y*y, x*y) for x, y in ROOTS)


def emit(**values):
    print(json.dumps(values, sort_keys=True, ensure_ascii=True))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def indices(g, a, p, r):
    return tuple(dot(row, (g, a, p, r)) for row in IMAGE)


def totals(counts):
    up, down, neutral, charged, u, d, e = counts
    return (3*(up+down), neutral+charged, 3*u, 3*d, e)


def five_residuals(counts):
    quark, lepton, u, d, e = totals(counts)
    return (e-u+d, quark-3*lepton-4*u+2*d+6*e)


def inverse(counts):
    up, down, neutral, charged, u, d, e = counts
    g = e-3*u+3*d
    a = d-g
    p = neutral-g
    r = down-g-a-p
    return (g, a, p, r)


def rank(rows):
    matrix = [list(map(Fraction, row)) for row in rows]
    pivot = 0
    for column in range(len(matrix[0])):
        source = next((i for i in range(pivot, len(matrix)) if matrix[i][column]), None)
        if source is None:
            continue
        matrix[pivot], matrix[source] = matrix[source], matrix[pivot]
        value = matrix[pivot][column]
        matrix[pivot] = [v/value for v in matrix[pivot]]
        for i in range(pivot+1, len(matrix)):
            factor = matrix[i][column]
            matrix[i] = [a-factor*b for a,b in zip(matrix[i], matrix[pivot])]
        pivot += 1
    return pivot


def color_weights(sign):
    if sign == 0:
        return ((0, 0),)
    return tuple((sign*x, sign*y) for x,y in ((1, 0), (-1, 1), (0, -1)))


def weight_groups(full):
    groups = []
    for q,w,e,sign in zip(Q,W,EM,COLOR_SIGNS):
        prefix = (q,w) if full else (e,)
        groups.append(tuple(prefix + color for color in color_weights(sign)))
    return groups


def anomaly_rows(groups):
    dimension = len(groups[0][0])
    monomials = [(i,) for i in range(dimension)]
    monomials += list(combinations_with_replacement(range(dimension), 3))
    rows = []
    for monomial in monomials:
        row = []
        for group in groups:
            total = 0
            for weight in group:
                value = 1
                for i in monomial:
                    value *= weight[i]
                total += value
            row.append(total)
        rows.append(tuple(row))
    return rows


def minimal_residuals(counts):
    a,b,p,c,u,d,e = counts
    return (a+b-u-d, 2*a-b-2*u+d,
            3*(2*(a-u)-(b-d)-(c-e)),
            3*(8*(a-u)-(b-d)-9*(c-e)))


def verify_anomalies():
    assert EM == (2,-1,0,-3,-2,1,3)
    assert tuple(map(len, weight_groups(True))) == RANKS
    minimal = anomaly_rows(weight_groups(False))
    full = anomaly_rows(weight_groups(True))
    # All Cartan monomials capture the invariant Lie-algebra anomaly tensors.
    # These ranks and null vectors verify the integral kernels stated in the proof.
    pairs = ((1,0,0,0,1,0,0), (0,1,0,0,0,1,0),
             (0,0,0,1,0,0,1), (0,0,1,0,0,0,0))
    assert rank(minimal) == 3
    assert all(dot(row, v) == 0 for row in minimal for v in pairs)
    assert rank(full) == 6
    assert all(sum(row) == 0 for row in full)
    independent = ((1,1,0,0,-1,-1,0), (2,-1,0,0,-2,1,0),
                   (6,-3,0,-3,-6,3,3), (24,-3,0,-27,-24,3,27))
    assert rank(independent) == rank(minimal) == rank(minimal+list(independent))
    assert rank(IMAGE) == 4
    columns = tuple(zip(*IMAGE))
    restricted = [tuple(dot(row, column) for column in columns) for row in minimal]
    assert rank(restricted) == 2
    assert all(row[:2] == (0,0) for row in restricted)
    restricted_full = [tuple(dot(row, column) for column in columns) for row in full]
    assert rank(restricted_full) == 3
    assert all(row[0] == 0 for row in restricted_full)
    assert minimal_residuals(indices(0,0,1,0)) == (2,1,0,-6)
    assert minimal_residuals(indices(0,0,0,1))[:2] == (3,3)
    emit(em_charges=EM, cartan_anomaly_ranks={"color_em":rank(minimal),"full":rank(full)},
         image_anomaly_ranks={"color_em":rank(restricted),"full":rank(restricted_full)},
         color_em_direction=indices(0,1,0,0), full_direction=indices(1,0,0,0))


def cup(left, right):
    # Integral basis (dx12,dx13,dx14,dx23,dx24,dx34), orientation dx1234.
    return (left[0]*right[5]+left[5]*right[0]
            -left[1]*right[4]-left[4]*right[1]
            +left[2]*right[3]+left[3]*right[2])


def half_square(vector):
    square = cup(vector, vector)
    assert square % 2 == 0
    return square//2


def linear_combination(x, y, l, n):
    return tuple(x*li+y*ni for li,ni in zip(l,n))


def realize(a, p, r):
    l = (1,0,0,0,0,a)
    n = (0,1,0,0,-p,r)
    m = linear_combination(-3,-1,l,n)
    assert (half_square(l),half_square(n),cup(l,n)) == (a,p,r)
    assert all(3*li+mi+ni == 0 for li,mi,ni in zip(l,m,n))
    evaluated = tuple(half_square(linear_combination(x,y,l,n)) for x,y in ROOTS)
    assert evaluated == indices(0,a,p,r)
    return l,m,n


def verify_image():
    assert IMAGE == ((1,4,1,2),(1,1,1,1),(1,0,1,0),(1,9,1,3),
                     (1,4,0,0),(1,1,0,0),(1,9,0,0))
    # Checking every parameter basis vector proves the linear identities.
    for j in range(4):
        parameter = tuple(int(i==j) for i in range(4))
        counts = indices(*parameter)
        assert inverse(counts) == parameter
        assert five_residuals(counts) == (parameter[0],0)
        g,a,p,r = parameter
        # Match the general five-index formula with a_old=9a,b_old=6a,c_old=-3r-2p.
        old_a,old_b,old_c = 9*a,6*a,-3*r-2*p
        expected = (6*g+3*old_a-2*old_b-3*old_c,2*g+old_a-old_c,
                    3*g+2*old_a-old_b,3*g+old_a-old_b,g+old_a)
        assert totals(counts) == expected
    for a,p,r in product(range(-3,4),repeat=3):
        realize(a,p,r)
    target = (3,)*7
    assert inverse(target) == (3,0,0,0)
    assert indices(*inverse(target)) == target
    assert five_residuals(target) == (3,0)
    emit(image=IMAGE, parameter_order=["g","a","p","r"],
         t4_examples={"anomaly_free": {"classes_l_m_n":realize(1,0,0),"indices":indices(0,1,0,0)},
                      "microscopic_only": {"classes_l_m_n":realize(1,1,0),"indices":indices(0,1,1,0)}},
         three_family={"indices":target,"totals":totals(target),"required_g":inverse(target)[0]})


def verify_quotients():
    # Work in units of 1/6 for the two cover-circle angles; color center is Z3.
    # On V and W the phases in units of 1/6 are 2*c-2*q, 3*q+w, 3*q-w.
    kernel = [(c,q,w) for c,q,w in product(range(3),range(6),range(6))
              if all(x%6==0 for x in (2*c-2*q,3*q+w,3*q-w))]
    assert kernel == sorted((j%3,j,3*j%6) for j in range(6))
    # The faithful EM circle in units of 1/3 acts by (z^-1 A,z^3,1).
    em_kernel = [(c,z) for c,z in product(range(3),repeat=2) if (c-z)%3==0]
    assert em_kernel == [(0,0),(1,1),(2,2)]
    emit(cover_kernel_Z6=kernel, em_kernel_Z3=em_kernel)


def verify_observations():
    expected = {34:(3,0,3,0,0,3,3),38:(3,0,3,2,2,3,0)}
    expected_residuals = {34:(12,36),38:(3,-12)}
    for number,inertias in INERTIAS.items():
        assert all(negative+positive == 1036 for negative,positive in inertias)
        line_indices = (0,*(negative-518 for negative,positive in inertias))
        powers = tuple((q+w)//2 for q,w in zip(Q,W))
        assert powers == (1,0,-1,-2,-2,1,3)
        counts = tuple(line_indices[abs(k)] for k in powers)
        assert counts == expected[number]
        assert five_residuals(counts) == expected_residuals[number]
        assert indices(*inverse(counts)) != counts
        emit(rh_zero=number, line_indices=line_indices, counts=counts, totals=totals(counts),
             five_residuals_Delta_D=five_residuals(counts), color_em_residuals=minimal_residuals(counts))
    # The colored real-34 witness has unequal color copies. Sum its fifteen lines
    # once, with the public color labels in the order -25,0,25.
    colored_groups = ((0,3,0),(0,0,0),(3,),(0,),(0,0,3),(0,3,0),(3,))
    colored_totals = (sum(colored_groups[0]+colored_groups[1]),
                      sum(colored_groups[2]+colored_groups[3]),
                      sum(colored_groups[4]),sum(colored_groups[5]),sum(colored_groups[6]))
    linear = sum(sum(group)*e for group,e in zip(colored_groups,EM))
    cubic = sum(sum(group)*e**3 for group,e in zip(colored_groups,EM))
    assert colored_totals == (3,3,3,3,3)
    assert (linear,cubic) == (12,84)
    emit(rh_zero=34, noncentral_color_groups=colored_groups, totals=colored_totals,
         em_linear_cubic_3Q=[linear,cubic])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    emit(public_commit=BASE, source_sha256=SOURCES, order=LABELS)
    verify_quotients()
    verify_image()
    verify_anomalies()
    verify_observations()
