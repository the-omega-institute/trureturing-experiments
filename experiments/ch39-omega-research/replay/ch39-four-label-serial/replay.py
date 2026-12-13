"""Exact verification of the four-label certificate at K*."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
from pathlib import Path
import json
import sys

import numpy as np
from sympy import I, Matrix, Rational, eye, kronecker_product as kron, sqrt, zeros

X = range(4)
N = 16
H = (-30, 64, 64, 66)
AXES = list(combinations(range(N), 2))
U_SCALE = 10**30
M_SCALE = 10**17
INV_SCALE = 10**14
RADIUS = Q(1, 10**21)
GRAM_GAP = Q(1, 2_000_000)
UPPER_16 = np.triu_indices(16)
UPPER_4 = np.triu_indices(4)
UPPER_12 = np.triu_indices(12)
TP_ROWS = [(j, x, y) for j in range(3) for x in X for y in range(x, 4)
           if (x, y) != (3, 3)]
# These one-per-trace-pair coefficients have both indices off the support of vec(H).
OMIT_FOR_TP = {(4*x+a, 4*y+a) for x in X for y in range(x, 4)
               for a in [next(a for a in X if a not in (x, y))]}
MATCH_ROWS = [(a, b) for a in range(1, 16) for b in range(a, 16)
              if (a, b) not in OMIT_FOR_TP]


def exact_id(n):
    result = np.zeros((n, n), dtype=object)
    result[np.diag_indices(n)] = 1
    return result


def max_abs(a):
    return int(max(abs(a).flat))


def row_sum_norm(a):
    return int(max(abs(a).sum(axis=1)))


def rounded_inverse(a, denominator, rectangular=False):
    """Floating point proposes integers. The caller checks the residual exactly."""
    values = a.astype(float) / denominator
    inverse = np.linalg.pinv(values, rcond=1e-12) if rectangular else np.linalg.inv(values)
    return np.array([[int(round(float(v) * INV_SCALE)) for v in row]
                     for row in inverse], dtype=object)


def physical_target():
    paulis = (Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]),
              Matrix([[1, 0], [0, -1]]))
    coefficients = (Rational(6, 41), Rational(6, 41), Rational(23, 164))
    phi = Matrix([1, 0, 0, 1]) / sqrt(2)
    bell = Matrix.hstack(kron(paulis[1], eye(2))*phi,
                         *(-I*kron(paulis[1], pauli)*phi for pauli in paulis))
    assert bell.H * bell == eye(4)
    left = [(bell.H*kron(pauli, eye(2))*bell).expand() for pauli in paulis]
    right = [(bell.H*kron(eye(2), pauli)*bell).expand() for pauli in paulis]
    target = zeros(16)
    for x, y in product(X, repeat=2):
        unit = eye(4)[:, x] * eye(4)[:, y].T
        value = eye(4) * Rational(int(x == y), 4)
        for k, l, r in zip(coefficients, left, right):
            bracket = r*unit-unit*r
            value -= (k/4)*(l*bracket-bracket*l)
        target[4*x:4*x+4, 4*y:4*y+4] = value.expand()
    h = Matrix([H[a] if x == a else 0 for x, a in product(X, repeat=2)])
    assert target == target.T and target*h == zeros(16, 1)
    assert all(sum(target[4*x+a, 4*y+a] for a in X) == int(x == y)
               for x, y in product(X, repeat=2))
    assert target[0, 0] == Rational(153, 328)
    cubic = h.applyfunc(lambda v: v**3)
    assert (cubic.T*target*cubic)[0] == Rational(187374182400, 41)
    scaled = target * 328
    assert all(value.is_Integer for value in scaled)
    return np.array([[int(v) for v in row] for row in scaled.tolist()], dtype=object)


def initial_basis(skew):
    walsh = zeros(N)
    for x, s, z in product(X, repeat=3):
        walsh[4*x+(x^s), 4*s+z] = Rational((-1)**((x & z).bit_count()), 2)
    assert walsh.T*walsh == eye(N)
    mat = zeros(N)
    for (a, b), integer in zip(AXES, skew):
        mat[a, b] = Rational(integer, U_SCALE)
        mat[b, a] = -mat[a, b]
    # Rational Cayley base, followed by downward rounding for the arithmetic bounds.
    exact = (2*(eye(N)-mat).inv()-eye(N))*walsh
    return np.array([[int((v*U_SCALE).floor()) for v in row]
                     for row in exact.tolist()], dtype=object)


def ptrace(m, x, y):
    return sum(m[4*x+a, 4*y+a] for a in X)


def verify_encoder(projections, axes):
    den = U_SCALE**2
    f = np.array([ptrace(projections[j], x, y)-int(x == y)*den
                  for j, x, y in TP_ROWS], dtype=object)
    columns = []
    for a, b in axes:
        k = np.zeros((16, 16), dtype=object)
        k[a, b], k[b, a] = 1, -1
        derivatives = [2*(k @ e - e @ k) for e in projections]
        columns.append([ptrace(derivatives[j], x, y) for j, x, y in TP_ROWS])
    derivative = np.array(columns, dtype=object).T
    inv = rounded_inverse(derivative, den)
    inv_norm = Q(row_sum_norm(inv), INV_SCALE)
    defect = Q(row_sum_norm(exact_id(27)*(den*INV_SCALE)-inv@derivative), den*INV_SCALE)
    # Rounded-U perturbation and derivative variation across the whole cube.
    contraction = defect + inv_norm * (Q(21000, U_SCALE) + 40000*RADIUS)
    displacement = Q(max_abs(inv@f), den*INV_SCALE) + inv_norm*Q(192, U_SCALE)
    assert contraction < Q(1, 2)
    assert displacement < RADIUS/2

    # Prove weight-averaged singlet impurity > 39/100 using four positive minors tests.
    caps = (Q(27, 50), Q(59, 100), Q(73, 100), Q(58, 100))
    for proj, cap in zip(projections, caps):
        positive_limited(proj[:4, :4], den, cap-Q(1, 1000), upper=True)
    assert 54*RADIUS < Q(1, 1000)
    assert 1-sum(caps)/4 == Q(39, 100)
    return contraction, displacement


def positive_limited(entries, denominator, limit, upper=False):
    """Check strict PSD above a lower bound or strict domination by an upper bound."""
    mat = Matrix(entries.tolist())
    size = mat.rows
    gap = Rational(limit.numerator, limit.denominator)
    shifted = (gap * denominator * eye(size) - mat if upper
               else mat - gap * denominator * eye(size))
    for n in range(1, size+1):
        assert shifted[:n, :n].det(method="domain-ge") > 0


def decoder_system(uhat, partitions, projections, target):
    # Rows for the decoder reset, TP on three branches, and 110 matched entries.
    match_a, match_b = zip(*MATCH_ROWS)
    scale_h = lcm(*map(abs, H))
    inv_h = np.array([60*scale_h//H[a] for a in X], dtype=object)
    permuted = uhat.reshape(4, 4, 16).transpose(1, 0, 2).reshape(16, 16)
    t_all = permuted*np.tile(inv_h, 4)[:, None]
    den_e = U_SCALE**2
    den_t2 = (U_SCALE*scale_h)**2
    columns = []
    for j in X:
        t = t_all[:, partitions != j].T
        a, b = UPPER_12
        basis = t[a, :, None]*t[b, None, :] + t[b, :, None]*t[a, None, :]*(a != b)[:, None, None]
        base = basis[:, UPPER_16[0], UPPER_16[1]]
        tr = np.zeros((len(basis), 30), dtype=object)
        if j < 3:
            for col, (x, y) in enumerate(zip(*UPPER_4)):
                tr[:, 10*j+col] = sum(basis[:, 4*x+a, 4*y+a] for a in X)
        left = projections[j].reshape(4, 4, 4, 4).transpose(0, 2, 1, 3).reshape(16, 16)
        right = basis.reshape(-1, 4, 4, 4, 4).transpose(0, 2, 4, 1, 3).reshape(-1, 16, 16)
        composition = (right @ left.T).reshape(-1, 4, 4, 4, 4)
        composition = composition.transpose(0, 3, 1, 4, 2).reshape(-1, 16, 16)
        # Independently reproduce every matched coefficient before rounding.
        for row, col in MATCH_ROWS:
            x, aout = divmod(row, 4)
            y, bout = divmod(col, 4)
            by_indices = sum(projections[j][4*x+u, 4*y+v] * basis[:, 4*u+aout, 4*v+bout]
                             for u, v in product(X, repeat=2))
            assert np.array_equal(by_indices, composition[:, row, col])
        d = np.hstack((base*den_e, tr*den_e, composition[:, match_a, match_b]))
        columns.append((d*M_SCALE)//(den_e*den_t2))
    mhat = np.vstack(columns).T
    b = np.hstack((82*exact_id(16)[UPPER_16], np.tile(82*exact_id(4)[UPPER_4], 3),
                   target[match_a, match_b]))
    assert mhat.shape == (276, 312) and b.shape == (276,)
    return mhat, b


def verify_decoder(uhat, partitions, projections, target, gram):
    mhat, b = decoder_system(uhat, partitions, projections, target)
    inv = rounded_inverse(mhat, M_SCALE, rectangular=True)
    inv_norm = Q(row_sum_norm(inv), INV_SCALE)
    defect = Q(row_sum_norm(exact_id(276)*(M_SCALE*INV_SCALE)-mhat@inv), M_SCALE*INV_SCALE)
    # The Frobenius bound on S gives ||U(root)-Uhat||_2 < 18 RADIUS.
    eta = 312*(2400*18*RADIUS + Q(1, M_SCALE))
    true_defect = defect + eta*inv_norm
    assert true_defect < Q(1, 2)
    residual = Q(max_abs(b*M_SCALE**2 - 328*(mhat@gram)), 328*M_SCALE**2)
    residual += eta*Q(max_abs(gram), M_SCALE)
    correction = 2*inv_norm*residual
    # The canonical minimum Euclidean correction is at most sqrt(312) times this bound.
    assert 12*18*correction < GRAM_GAP
    for j in X:
        block = np.zeros((12, 12), dtype=object)
        block[UPPER_12] = gram[78*j:78*(j+1)]
        block[(UPPER_12[1], UPPER_12[0])] = block[UPPER_12]
        positive_limited(block, M_SCALE, GRAM_GAP)
    return true_defect, correction


def verify(cert):
    labels = cert["labels_by_shift_then_character"]
    skew = cert["cayley_skew_upper_integer_numerators"]
    axes = [tuple(v) for v in cert["encoder_newton_axes"]]
    gram = cert["decoder_gram_upper_integer_numerators"]
    assert len(labels) == 16 and all(type(v) is int and v in X for v in labels)
    assert [labels.count(j) for j in X] == [4]*4
    assert len(skew) == 120 and all(type(v) is int for v in skew)
    assert len(gram) == 312 and all(type(v) is int for v in gram)
    assert len(axes) == len(set(axes)) == 27 and all(a in AXES for a in axes)
    assert len(OMIT_FOR_TP) == 10 and len(MATCH_ROWS) == 110
    assert all(a % 5 != 0 and b % 5 != 0 and a % 4 == b % 4 for a, b in OMIT_FOR_TP)
    assert len({(a//4, b//4) for a, b in OMIT_FOR_TP}) == 10
    partitions = np.array(labels)
    uhat = initial_basis(skew)
    projections = [uhat[:, partitions == j] @ uhat[:, partitions == j].T for j in X]
    target = physical_target()
    contraction, displacement = verify_encoder(projections, axes)
    defect, correction = verify_decoder(uhat, partitions, projections, target,
                                             np.array(gram, dtype=object))
    bounds = {
        "encoder_contraction_inf_below": [contraction, Q(1, 10**8)],
        "encoder_initial_displacement_inf_below": [displacement, Q(1, 10**26)],
        "decoder_right_inverse_defect_inf_below": [defect, Q(1, 10**8)],
        "decoder_gram_entry_correction_below": [correction, Q(1, 10**9)],
    }
    assert all(value < upper for value, upper in bounds.values())
    return {
        "weights": ["1/4"]*4,
        "encoder_choi_ranks": [4]*4,
        "decoder_choi_ranks": [12]*4,
        "encoder_root_cube_radius": str(RADIUS),
        "decoder_gram_at_center_psd_margin_above": str(GRAM_GAP),
        "matched_entries_explicit": len(MATCH_ROWS),
        "decoder_system_dimensions": [276, 312],
        "singlet_impurity_strict_lower_bound": "39/100",
        **{name: str(upper) for name, (value, upper) in bounds.items()},
    }


if __name__ == "__main__":
    value = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    if "conclusion" in value:
        value = value["conclusion"]["construction"]["certificate"]
    print(json.dumps(verify(value), indent=2))
