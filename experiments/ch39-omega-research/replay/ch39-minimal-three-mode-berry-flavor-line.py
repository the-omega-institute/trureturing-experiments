#!/usr/bin/env python3
"""Exact certificate and evaluable three-band Hamiltonians on a four-torus."""

import json
from fractions import Fraction
from itertools import combinations, product
from math import comb, cos, sin, sqrt


PIN = "930dabf77e6c694a2ffb4a6ee7de72c26f4c93aa"
PLANES = tuple(combinations(range(1, 5), 2))
WEIGHTS = ("Q+", "Q-", "L+", "L-", "u^c", "d^c", "e^c")
FOURIER_ORDER = 17
FOURIER_COEFFICIENTS = tuple(Fraction(comb(2*j, j), 4**j)
                             for j in range(FOURIER_ORDER + 1))


def two_band_factor(x, y, fourier):
    dx, dy, dz = sin(x), sin(y), cos(x) + cos(y) - 1
    norm_squared = dx*dx + dy*dy + dz*dz
    if fourier:
        argument = 1 - norm_squared / 9
        scale = 0.0
        for coefficient in reversed(FOURIER_COEFFICIENTS):
            scale = scale * argument + float(coefficient)
        scale /= 3
    else:
        scale = 1 / sqrt(norm_squared)
    off_diagonal = -scale * complex(dx, -dy) / 2
    return ((0.5 - scale*dz/2, off_diagonal),
            (off_diagonal.conjugate(), 0.5 + scale*dz/2))


def three_band_hamiltonian(angles, *, fourier=False):
    """Return the 3x3 matrix in the orthonormal symmetric tensor basis."""
    k1, k2, k3, k4 = angles
    left = two_band_factor(k1, k2, fourier)
    right = two_band_factor(3*k3, k4, fourier)
    # Tensor basis 00, 01, 10, 11. Compress and reverse the sign to isolate
    # the lowest band. Each group is the support of a normalized basis vector.
    groups = ((0,), (1, 2), (3,))
    return tuple(tuple(-sum(left[i//2][j//2] * right[i%2][j%2]
                            for i in rows for j in columns)
                       / sqrt(len(rows) * len(columns))
                       for columns in groups) for rows in groups)


def degree_at_poles(winding):
    # sin(winding*x)=0 at 2*abs(winding) angular-grid points. Their cosines
    # alternate. At a pole, normalization divides the determinant by dz^2.
    signs = {"north": [], "south": []}
    for j, k in product(range(2*abs(winding)), range(2)):
        cx, cy = (-1)**j, (-1)**k
        dz = -1 + cx + cy
        jacobian = Fraction(winding * cx * cy, dz*dz)
        if dz > 0:
            signs["north"].append(1 if jacobian > 0 else -1)
        else:
            # Coordinates nx,ny have the opposite orientation at the south pole.
            signs["south"].append(-1 if jacobian > 0 else 1)
    assert sum(signs["north"]) == sum(signs["south"]) == winding
    return signs


def verify_chern_degrees():
    poles = {m: degree_at_poles(m) for m in (1, 3, -1, -3)}
    # The two components of each local eigenframe on the equator are
    # monomials (coefficient, power of exp(i*phi)). On overlaps u_S=g*u_N.
    frames = {
        "lower": (((-1, -1), (1, 0)), ((1, 0), (-1, 1))),
        "upper": (((1, 0), (1, 1)), ((1, -1), (1, 0))),
    }
    chern = {}
    for band, (north, south) in frames.items():
        transition = tuple((cs*cn, ps-pn)
                           for (cn, pn), (cs, ps) in zip(north, south))
        assert transition[0] == transition[1]
        # With c1=iF/(2*pi) and a positively oriented north-cap boundary,
        # the Chern number is the exponent of g times the degree of d/|d|.
        chern[band] = tuple(transition[0][1] * sum(poles[m]["north"])
                            for m in (1, 3))
    assert chern == {"lower": (1, 3), "upper": (-1, -3)}

    # An independent count for the compressed map at [0:1:0]. Its two
    # inverse branches on CP1 x CP1 have complex Jacobians det -1 and +1.
    # Each complex det has positive real Jacobian determinant. Lower lines
    # at the north and south poles of d/|d| are [0:1] and [1:0], respectively.
    branches = (("south", "north", -1), ("north", "south", 1))
    projective_degree = sum(cx*cy*det**2 for left, right, det in branches
                            for cx, cy in product(poles[1][left], poles[3][right]))
    assert projective_degree == 6
    return {"pole_signs": poles, "chern_on_T2_factors": chern,
            "compressed_map_degree_at_0_1_0": projective_degree}


def cup(left, right):
    total = 0
    for (ij, a), (kl, b) in product(zip(PLANES, left), zip(PLANES, right)):
        order = ij + kl
        if len(set(order)) == 4:
            inversions = sum(i > j for i, j in combinations(order, 2))
            total += (-1)**inversions * a*b
    return total


def half_square(form):
    number, remainder = divmod(cup(form, form), 2)
    assert remainder == 0
    return number


def gauge_weights():
    # V=A^-1 and the two weak defining weights W+=(A R), W-=(A^2 R^-1).
    v = (-1, 0)
    w_plus, w_minus = (1, 1), (2, -1)
    return (tuple(a+b for a, b in zip(v, w_plus)),
            tuple(a+b for a, b in zip(v, w_minus)),
            tuple(-a for a in w_minus), tuple(-a for a in w_plus),
            tuple(2*a for a in v), tuple(-a for a in v),
            tuple(a+b for a, b in zip(w_plus, w_minus)))


def solve_target(weights):
    # Solve for (A^2/2,R^2/2,B^2/2,AR,AB,RB) over Q by row reduction.
    rows = [list(map(Fraction, (a*a, r*r, z*z, a*r, a*z, r*z, 3)))
            for a, r, z in weights]
    for column in range(6):
        pivot = next(i for i in range(column, len(rows)) if rows[i][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        rows[column] = [value / rows[column][column] for value in rows[column]]
        for i, row in enumerate(rows):
            if i != column:
                rows[i] = [a - row[column]*b for a, b in zip(row, rows[column])]
    assert rows[6] == [0]*7
    assert all(value.denominator == 1 for *_, value in rows[:6])
    return tuple(int(row[-1]) for row in rows[:6])


def verify_indices(chern, projective_degree):
    z = (chern[0], 0, 0, 0, 0, chern[1])
    a, r = (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)
    classes = (a, r, z)
    gram = tuple(tuple(cup(x, y) for y in classes) for x in classes)
    c12, c13, c14, c23, c24, c34 = z
    pfaffian = c12*c34 - c13*c24 + c14*c23
    assert 2*pfaffian == gram[2][2] == projective_degree
    assert gram == ((0, 0, 0), (0, 0, 0), (0, 0, 6))

    gauge = gauge_weights()
    charges = tuple(a_weight + 2*r_weight for a_weight, r_weight in gauge)
    hypercharge6 = (1, 1, -3, -3, -4, 2, 6)
    weak2 = (1, -1, 1, -1, 0, 0, 0)
    assert tuple(2*q for q in charges) == tuple(y+3*w for y, w in zip(hypercharge6, weak2))
    assert charges == (2, -1, 0, -3, -2, 1, 3)

    indices = {}
    for epsilon in (1, -1):
        weights = tuple((*pair, 1 if i < 4 else epsilon) for i, pair in enumerate(gauge))
        solution = solve_target(weights)
        assert solution == (0, 0, 3, 0, 0, 0)
        values = tuple(half_square(tuple(sum(c*x for c, x in zip(weight, column))
                                         for column in zip(*classes))) for weight in weights)
        assert values == (3,)*7
        indices[epsilon] = {"unique_gram_parameters": solution, "per_color_indices": values}
    return {"basis": PLANES, "classes_A_R_B": classes, "cup_gram": gram,
            "pfaffian_B": pfaffian, "weights": WEIGHTS, "charges_3Qem": charges,
            "indices_by_singlet_twist_sign": indices}


def verify_projection_connection():
    # Rational normalized frames in one real slice of C^2, with imaginary
    # first derivatives. The all-complex identities are proved in the note.
    frames = tuple(tuple(Fraction(coordinate, 5) for coordinate in pair)
                   for pair in ((5, 0), (0, 5), (3, 4), (-4, 3)))
    cases = 0
    for u, v in product(frames, repeat=2):
        x = tuple(a*b for a, b in product(u, v))
        projected = (x[0], (x[1]+x[2])/2, (x[1]+x[2])/2, x[3])
        b = sum(p*p for p in projected)
        overlap = sum(a*c for a, c in zip(u, v))
        assert b == (1+overlap**2)/2 == 1 - (u[0]*v[1]-u[1]*v[0])**2/2
        assert Fraction(1, 2) <= b <= 1
        # Use imaginary jets du=i*du_coeff and dv=i*dv_coeff so that db=0.
        for du, dv in ((u, v), ((-u[1], u[0]), (0, 0))):
            jet = tuple(du[j]*v[k] + u[j]*dv[k] for j, k in product(range(2), repeat=2))
            berry = sum(p*d for p, d in zip(projected, jet)) / b
            tensor_berry = sum(a*d for a, d in zip(x, jet))
            overlap_jet = sum(a*d for a, d in zip(v, du)) + sum(a*d for a, d in zip(u, dv))
            assert berry == (tensor_berry + overlap*overlap_jet)/(2*b)
            if du == u and dv == v:
                assert berry == tensor_berry == 2
            if u == frames[0] and v == frames[2] and dv == (0, 0):
                assert (tensor_berry, berry) == (0, Fraction(6, 17))
            cases += 1
    return {"compression_gap": "1/2", "exact_connection_jet_checks": cases,
            "example_berry_minus_tensor_connection_over_i": "6/17"}


def verify_fourier_bound():
    assert FOURIER_COEFFICIENTS[0] == 1
    for j, coefficient in enumerate(FOURIER_COEFFICIENTS[1:], 1):
        assert coefficient == FOURIER_COEFFICIENTS[j-1]*Fraction(2*j-1, 2*j)
    # Monotonicity of the binomial coefficients bounds the relative tail
    # by x^(N+1). Each approximate factor is a positive contraction, so
    # the two half-size projector errors add under tensoring and compression.
    error = Fraction(8, 9)**(FOURIER_ORDER+1)
    assert error < Fraction(1, 8)
    gap = Fraction(1, 2) - 2*error
    assert gap > Fraction(1, 4)
    # |d|^2 = 1 + 2*(1-cos(x))*(1-cos(y)). Multiplication by d adds
    # at most one fundamental harmonic in each angle.
    frequency_bounds = tuple(m*(FOURIER_ORDER+1) for m in (1, 1, 3, 1))
    return {"order": FOURIER_ORDER, "abs_Fourier_frequency_bounds": frequency_bounds,
            "operator_norm_error_upper_bound": str(error), "gap_lower_bound": str(gap)}


def main():
    topology = verify_chern_degrees()
    indices = verify_indices(topology["chern_on_T2_factors"]["lower"],
                             topology["compressed_map_degree_at_0_1_0"])
    print(json.dumps({"input_commit": PIN, "topology": topology, "index_check": indices,
                      "projection_and_connection": verify_projection_connection(),
                      "finite_fourier": verify_fourier_bound()}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
