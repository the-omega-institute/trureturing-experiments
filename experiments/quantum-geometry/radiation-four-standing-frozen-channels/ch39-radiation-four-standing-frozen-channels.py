"""Replay the actual four-mode frozen critical Weyl rows and channel corrections."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from json import loads
from math import comb, prod
from pathlib import Path
from runpy import run_path

import mpmath as mp

THRESHOLD_SHA = "4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925"
ROOT_SHA = "0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a"


def real(value):
    value = Fraction(value)
    return mp.mpf(value.numerator)/value.denominator


def derivative(poly, coordinate):
    out = {}
    for powers, value in poly.items():
        if powers[coordinate]:
            target = list(powers)
            target[coordinate] -= 1
            out[tuple(target)] = powers[coordinate]*value
    return out


def pullback(poly, matrix):
    terms = defaultdict(mp.mpf)
    for powers, value in poly.items():
        row = {(0,)*8: value}
        for i, degree in enumerate(powers):
            linear = [(j, matrix[i, j]) for j in range(8) if matrix[i, j]]
            for _ in range(degree):
                next_row = defaultdict(mp.mpf)
                for (key, coefficient), (j, factor) in product(row.items(), linear):
                    target = list(key)
                    target[j] += 1
                    next_row[tuple(target)] += coefficient*factor
                row = next_row
        for key, coefficient in row.items():
            terms[key] += coefficient
    return terms


def symplectic(pairs):
    J = mp.zeros(2*pairs)
    for i in range(pairs):
        J[2*i, 2*i+1] = 1
        J[2*i+1, 2*i] = -1
    return J


def canonical_rotation(ray):
    """Use a complex orthonormal frame for a number-preserving real chart."""
    first = mp.matrix([mp.mpc(ray[2*i], ray[2*i+1]) for i in range(4)])
    vectors = [first/mp.norm(first)]
    for i in range(4):
        vector = mp.matrix([int(i == j) for j in range(4)])
        for basis in vectors:
            vector -= basis*(basis.H*vector)[0]
        if mp.norm(vector) > mp.mpf("1e-35"):
            vectors.append(vector/mp.norm(vector))
    assert len(vectors) == 4
    S = mp.zeros(8)
    for i, j in product(range(4), repeat=2):
        z = vectors[j][i]
        S[2*i, 2*j] = S[2*i+1, 2*j+1] = z.real
        S[2*i, 2*j+1] = -z.imag
        S[2*i+1, 2*j] = z.imag
    return S


def negative_hessian(poly):
    # Evaluate the 7x7 projective Hessian of -P4 along the first axis.
    powers = (2,)+(0,)*7
    return -mp.matrix([
        [derivative(derivative(poly, i), j).get(powers, 0)/2 for j in range(1, 8)]
        for i in range(1, 8)
    ])


def physical_rows(cubic, quartic, root, sign_vector):
    s, *projective = root
    X, t = s**4, s**2
    z = [mp.mpf(1), *projective]
    z = [value*sign if i%2 == 0 else s*value*sign
         for i, (value, sign) in enumerate(zip(z, sign_vector))]
    sound = 1/mp.sqrt(3)
    volume = (2*mp.pi)**3
    alpha = mp.sqrt(2/volume)/(3*sound)
    amplitudes = mp.zeros(8)
    free = {}
    for i in range(4):
        omega = (i+1)*sound
        d = alpha*mp.sqrt(omega)
        b = 1/(omega*t)
        amplitudes[2*i, 2*i], amplitudes[2*i, 2*i+1] = -2*d*b, d
        amplitudes[2*i+1, 2*i], amplitudes[2*i+1, 2*i+1] = 3*d*b, -3*d
        for axis in (2*i, 2*i+1):
            powers = [0]*8
            powers[axis] = 2
            free[tuple(powers)] = omega/2

    def row(table):
        return {m: volume*sum(real(c)*X**k for k, c in enumerate(values))
                for m, values in table.items()}

    f3, f4 = row(cubic), row(quartic)
    S = canonical_rotation(mp.lu_solve(amplitudes, mp.matrix(z)))
    P4 = pullback(f4, amplitudes*S)
    B = negative_hessian(P4)
    assert min(mp.eigsy(B, eigvals_only=True)) > 0
    c = mp.lu_solve(B[1:, 1:], B[1:, 0])
    shear = mp.eye(8)
    for i in range(6):
        shear[i+2, 1] = -c[i]
        shear[0, i+2] = -(c.T*symplectic(3))[i]
    S = S*shear
    J = symplectic(4)
    assert mp.norm(S.T*J*S-J) < mp.mpf("1e-70")
    P3, P4 = pullback(f3, amplitudes*S), pullback(f4, amplitudes*S)
    B = negative_hessian(P4)
    assert mp.norm(B[1:, 0]) < mp.mpf("1e-44"), mp.norm(B[1:, 0])
    # The numerical ray uses the midpoint of the upstream exact root enclosure.
    forbidden = max(abs(value) for terms, value in P4.items() if terms[0] >= 3)
    assert forbidden < mp.mpf("1e-44")
    P4 = {m: c for m, c in P4.items() if m[0] < 3}
    P4 = {m: c for m, c in P4.items() if not (m[0] == 2 and m[1] == 1 and sum(m) == 4 and sum(m[2:]) == 1)}
    assert B[0, 0] > 0 and P3[(3,)+(0,)*7] > 0
    metric = (S.T*S)**-1

    def laplacian(p):
        terms = defaultdict(mp.mpf)
        for i, j in product(range(8), repeat=2):
            for m, value in derivative(derivative(p, i), j).items():
                terms[m] += metric[i, j]*value
        return terms

    # P4 from the exact critical model has the vanishing rows projected
    # to zero above. This changes their numerical midpoint residual only.
    L4 = laplacian(P4)
    rows = defaultdict(mp.mpf)
    pieces = (P4, P3, pullback(free, S), L4, laplacian(P3), laplacian(L4))
    for piece, factor in zip(pieces, (1, 1, 1, -mp.mpf(1)/4, -mp.mpf(1)/4, mp.mpf(1)/32)):
        for m, value in piece.items():
            rows[m] += factor*value
    return rows, B[0, 0], forbidden


def falling(power, order):
    return prod(power-j for j in range(order))


def rephase(rows, a, sign):
    zero = (0,)*6
    index = lambda x, eta: (x, eta)+zero
    s = sign*mp.sqrt(rows[index(3, 0)]/a)
    b = (rows[index(1, 3)]*s*s+rows[index(2, 1)])/(2*a)

    # Left polynomial in y and D_y representing the rephased D_x.
    D_x = {(1, 0): s, (0, 0): b, (-1, 1): mp.mpf(1)/2, (-2, 0): mp.j/4}

    def multiply(first, second):
        out = defaultdict(mp.mpc)
        for (a, m), c in first.items():
            for (b, n), d in second.items():
                for j in range(m+1):
                    out[(a+b-j, m+n-j)] += (
                        c*d*comb(m, j)*(-mp.j)**j*falling(b, j))
        return out

    powers = [{(0, 0): mp.mpf(1)}]
    for _ in range(4):
        powers.append(multiply(D_x, powers[-1]))
    left = defaultdict(mp.mpc)
    for (j, k, *normal), coefficient in rows.items():
        normal = tuple(normal)
        for l in range(k+1):
            factor = coefficient*comb(k, l)*(-mp.j/2)**l*falling(j, l)
            for (exponent, order), weight in powers[k-l].items():
                left[(exponent+2*(j-l), order, normal)] += factor*weight
    out = defaultdict(mp.mpf)
    error = mp.mpf("1e-55")
    for order in reversed(range(5)):
        for (exponent, m, normal), value in list(left.items()):
            if m != order:
                continue
            assert abs(value.imag) < error
            out[(exponent, order, normal)] += value.real
            for j in range(1, order+1):
                left[(exponent-j, order-j, normal)] -= (
                    value.real*comb(order, j)*(-mp.j)**j*falling(exponent, j)/2)
    for (exponent, order, normal), value in out.items():
        assert exponent <= [4, 4, 2, 0, -2][order] or abs(value) < error
        if exponent == 4 and order == 0:
            assert sum(normal) <= 2 or abs(value) < error
        if exponent in (3,4) and order == 1:
            assert normal == zero or abs(value) < error
    assert abs(out[(4, 1, zero)]+a*s) < error
    assert abs(out[(2, 2, zero)]+a/4) < error
    affine = max(abs(value) for (exponent, order, normal), value in out.items()
                 if exponent == 4 and order == 0 and sum(normal) == 1)
    assert affine > mp.mpf("1e-12")
    return s, affine


def finite_compensation():
    """Test the resonant 2x2 compression and full noncommuting corrections."""
    L = mp.diag([2, 2, -1, 3])
    L1 = mp.matrix([[1, 3, 0, 1], [3, 1, 1, 2], [0, 1, -2, 4], [1, 2, 4, 0]])
    L2 = mp.matrix([[2, 5, 1, 6], [5, 4, 0, 2], [1, 0, 7, 3], [6, 2, 3, -1]])
    G2 = mp.matrix([[0, 1, 0, 0], [1, -1, 0, -1], [0, 0, 2, 0], [0, -1, 0, 2]])
    g1, d2 = mp.mpf(3)/7, -mp.mpf(2)/9
    A = L-2*mp.eye(4)
    for g, branch in product((-mp.mpf(5)/4, mp.mpf(5)/4), (-1, 1)):
        beta = -2/g
        nu = 1+3*branch
        gamma = -(nu+g1*beta)/g
        phi = mp.matrix([1, branch, 0, 0])/mp.sqrt(2)
        K = L1+(g1*beta+g*gamma)*mp.eye(4)
        M = L2+beta*G2+(d2*beta**2+g1*(gamma+mp.j/2))*mp.eye(4)
        perpendicular = mp.matrix([0, 0, -((K*phi)[2])/(-3), -(K*phi)[3]])
        compression = K[:2, :2]+mp.j*g*mp.eye(2)
        projected = -mp.lu_solve(compression, (K*perpendicular+M*phi)[:2])
        v1 = mp.matrix([*projected, perpendicular[2], perpendicular[3]])
        residual = (K+mp.j*g*mp.eye(4))*v1+M*phi
        v2 = mp.matrix([0, 0, residual[2]/3, -residual[3]])
        assert max(mp.norm(A*phi), mp.norm(A*v1+K*phi),
                   mp.norm(A*v2+residual)) < mp.mpf("1e-70")


def main():
    mp.mp.dps = 85
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    name = "radiation-four-standing-threshold"
    parser.add_argument("--threshold", type=Path, default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--root-seed", type=Path, default=sibling/name/"root-seed.json")
    parser.add_argument("--two", type=Path, default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    args = parser.parse_args()
    assert sha256(args.threshold.read_bytes()).hexdigest() == THRESHOLD_SHA
    assert sha256(args.root_seed.read_bytes()).hexdigest() == ROOT_SHA
    threshold = run_path(str(args.threshold))
    assert sha256(args.two.read_bytes()).hexdigest() == threshold["PINS"]["two"][1]
    two = run_path(str(args.two))
    cubic, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    root = list(map(mp.mpf, loads(args.root_seed.read_text())["center"]))
    for axis, parity in enumerate(((1,)*8, threshold["ODD_TRANSLATION"]), 1):
        full, a, error = physical_rows(cubic, quartic, root, parity)
        for sign in (-1, 1):
            slope, affine = rephase(full, a, sign)
            print("ray", axis, "slope", mp.nstr(slope, 10), "affine coefficient max",
                  mp.nstr(affine, 10), "midpoint quartic row error", mp.nstr(error, 5))
    finite_compensation()
    print("resonant channel correction checks", 4)


if __name__ == "__main__":
    main()
