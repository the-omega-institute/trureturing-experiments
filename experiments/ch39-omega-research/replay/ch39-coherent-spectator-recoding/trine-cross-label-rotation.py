"""Replay the R457 cross-label rotation of the #3719 trine lift."""

import hashlib
import json
import runpy
from functools import cache
from itertools import product
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpz_mod_poly_ctx, fq_default_ctx
from sympy import Add, Matrix, Rational as Q, diag, expand, eye, factorint, sqrt, zeros


HERE = Path(__file__).resolve().parent
BELL = range(4)
T = Q(1, 10000)
CONSTRAINT_ROWS = (
    0, 2, 1, 3, 4, 15, 9, 16, 17, 10, 11, 12, 21, 22, 26, 5, 7, 8, 18, 27,
    20, 6, 13, 28, 24, 25, 29, 36, 37, 38, 33, 34, 32, 39, 31, 35, 19, 23, 14,
    30, 40, 41,
)
PRIME = 1009
FIELD = fq_default_ctx(modulus=fmpz_mod_poly_ctx(PRIME)([-11, 0, 1]), var="w")
SQUARE_ROOTS = {x*x % PRIME: x for x in range(PRIME)}


def upper(size):
    return [(i, j) for i in range(size) for j in range(i, size)]


@cache
def radical_terms(value):
    terms = []
    for term in Add.make_args(expand(value)):
        coefficient, root = term.as_coeff_Mul()
        radicand = root**2
        assert coefficient.is_Rational and radicand.is_Integer and radicand > 0
        terms.append((coefficient, int(radicand)))
    return terms


@cache
def finite_root(radicand):
    value = FIELD.one()
    # Choose one root for each rational prime, consistently across products.
    for prime, power in factorint(radicand).items():
        assert power == 1 and prime != PRIME
        reduced = prime % PRIME
        if reduced in SQUARE_ROOTS:
            root = FIELD(SQUARE_ROOTS[reduced])
        else:
            root = FIELD([0, SQUARE_ROOTS[reduced * pow(11, -1, PRIME) % PRIME]])
        assert root**2 == FIELD(reduced)
        value *= root
    return value


def finite(value):
    return sum((FIELD(int(q.p)) * FIELD(int(q.q)).inverse() * finite_root(r)
                for q, r in radical_terms(value)), FIELD.zero())


def minor(matrix):
    rows = [[finite(value) for value in row] for row in matrix.tolist()]
    determinant = FIELD.one()
    for col in range(len(rows)):
        pivot = next(i for i in range(col, len(rows)) if not rows[i][col].is_zero())
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            determinant = -determinant
        value = rows[col][col]
        determinant *= value
        inverse = value.inverse()
        for i in range(col + 1, len(rows)):
            scale = rows[i][col] * inverse
            rows[i] = [x - scale*y for x, y in zip(rows[i], rows[col], strict=True)]
    return [int(coefficient) for coefficient in determinant.to_list()]


@cache
def ball(value):
    return sum((arb(str(q)) * arb(r).sqrt() for q, r in radical_terms(value)), arb(0))


def ball_matrix(matrix):
    return arb_mat([[ball(value) for value in row] for row in matrix.tolist()])


def digest(values, **options):
    return hashlib.sha256(json.dumps(values, **options).encode()).hexdigest()


def endpoint_and_baseline():
    source_path = HERE / "arbitrary-encoder-weights.py"
    assert hashlib.sha256(source_path.read_bytes()).hexdigest() == (
        "063bb108e92f569f2855adc413dccdcfa6e031d567f3638f56ef1dd5a42dc0d4"
    )
    source = runpy.run_path(str(source_path))
    bell = source["calibrated_bell_columns"]()
    rows = source["payload_choi"](bell)
    numerators = [[328*value for value in row] for row in rows]
    assert all(value.denominator == 1 for row in numerators for value in row)
    payload_digest = digest([[int(value) for value in row] for row in numerators], separators=(",", ":"))
    decoded_digest = digest(source["decoded_cut_outputs"](rows, bell))
    assert payload_digest == source["PAYLOAD_NUMERATORS_SHA256"]
    assert decoded_digest == source["DECODED_OUTPUTS_SHA256"]

    receipt = json.loads((HERE / "uniform-trine-kraus-lift.json").read_text())
    assert payload_digest == receipt["canonical_endpoint"]["payload_choi_numerators_sha256"]
    assert decoded_digest == receipt["canonical_endpoint"]["decoded_matrix_unit_outputs_sha256"]
    target = Matrix(rows)
    baseline = target.copy()
    endpoint_difference = receipt["full_endpoint_difference"]
    for row, col, lift, expected, difference in endpoint_difference["upper_triangle_changed_entries"]:
        assert target[row, col] == Q(expected)
        assert Q(lift) - Q(expected) == Q(difference)
        baseline[row, col] = baseline[col, row] = Q(lift)
    assert digest([[str(value) for value in row] for row in baseline.tolist()], separators=(",", ":")) == (
        "c81eedf66c0bc47243ab69b444b95ad0f4ca83c34580808daea3bc4feab49a32"
    )
    assert (target-baseline).norm()**2 == Q(endpoint_difference["frobenius_norm_squared"])
    return target, baseline, receipt["canonical_endpoint"]


def rotated_branches(seed, h):
    c, s = (1-T*T)/(1+T*T), 2*T/(1+T*T)
    assert c*c + s*s == 1
    kappa = 2*c*s*sqrt(Q(1275, 4961*3))
    encoders = [a.copy() for a, _ in seed]
    for i, j in ((0, 2), (2, 0)):
        u, v = seed[0][0][:, i], seed[1][0][:, j]
        encoders[0][:, i], encoders[1][:, j] = c*u-s*v, s*u+c*v
    branches, effects, projector_numerators = [], [], []
    for label, ((a0, b0), a) in enumerate(zip(seed, encoders, strict=True)):
        effect = (a*a.T).applyfunc(expand)
        effects.append(effect)
        assert all(sum(effect[2*r+i, 2*r+i] for i in range(2)) == Q(2, 3) for r in BELL)
        gram = (a.T*a).applyfunc(expand)
        old_gram = (a0.T*a0).applyfunc(expand)
        assert expand((a0[6, :]*old_gram.adjugate()*a0[7, :].T)[0]) == 0
        assert ball(expand(gram.det())) > 0
        projector_numerators.append(expand((a[6, :]*gram.adjugate()*a[7, :].T)[0]))
        cross = (-kappa, kappa, 0)[label]
        assert effect[6:8, 6:8] == Matrix([[Q(1, 3), cross], [cross, Q(1, 3)]])
        right = Matrix(8, 3, lambda i, k: 3*a0[i, k]/(2*h[i, i]) if i//2 == k else 0)
        assert (a0.T*h*right).applyfunc(expand) == eye(3)
        design = (a.T*h*right).applyfunc(expand)
        cosine, cross = [(c, s/2), (c, -s/2), (1, 0)][label]
        assert design == Matrix([[cosine, 0, cross], [0, 1, 0], [cross, 0, cosine]])
        assert design.det() > 0
        b = (b0 - right*design.inv()*(a.T*h*b0).applyfunc(expand)).applyfunc(expand)
        assert (a.T*h*b).applyfunc(expand) == zeros(3, 5)
        rows = ([0, 2, 1, 3, 4], [0, 2, 1, 3, 4], [0, 4, 2, 3, 5])[label]
        assert minor(b.extract(rows, range(5))) == [0, (106, 106, 779)[label]]
        branches.append((a, b))

    assert sum(effects, zeros(8)) == eye(8)
    expected = -Q(1212121200000, 410000008200000041)*sqrt(697)
    assert projector_numerators == [expected, -expected, 0]
    return branches, effects, projector_numerators


def gram_maps(branches, effects, decorations, scale):
    """Map the packed decoder Grams to reduced constraints and payload Choi entries."""
    # Unscaled Kraus (output a, input x) carries multiplicity matrix U_a U_x^T.
    indices = list(product(BELL, repeat=2))
    weights = [(decorations[a]*decorations[x].T).reshape(1, 4) for x, a in indices]
    multiplicity = Matrix.vstack(*weights)
    overlap = multiplicity*multiplicity.T
    constraints, response, products = [], [], []
    for label, (a, b) in enumerate(branches):
        contractions = [
            Matrix(16, 3, lambda i, k: (b[2*(i%4):2*(i%4)+2, l].T
                                        * a[2*(i//4):2*(i//4)+2, k])[0]).applyfunc(expand)
            for l in range(5)
        ]
        for l, m, k, n in product(range(5), range(2), range(3), range(2)):
            vectors = multiplicity[:, 2*m+n].multiply_elementwise(contractions[l][:, k])
            products.append(vectors.reshape(4, 4).T.reshape(1, 16))
        for i, j in upper(5):
            f = b[:, i]*b[:, j].T
            choi = contractions[i]*contractions[j].T
            if i != j:
                f += f.T
                choi += choi.T
            f = f.applyfunc(expand)
            marginal = sum((f[2*r:2*r+2, 2*r:2*r+2] for r in BELL), zeros(2))
            constraints.append([f[row, col] for row, col in upper(8)] + [
                marginal[row, col] if q == label else 0
                for q in range(3) for row, col in upper(2)
            ])
            choi = (scale * choi.multiply_elementwise(overlap)).applyfunc(expand)
            expected = diag(*[
                expand(2*scale*(effects[label][6:8, 6:8]*f[2*r:2*r+2, 2*r:2*r+2]).trace())
                for r in BELL
            ])
            assert choi[12:16, 12:16] == expected
            response.append(choi.reshape(256, 1))
    return Matrix(constraints).T, Matrix.hstack(*response), Matrix.vstack(*products)


def squared_norm(entries):
    return sum((value*value for value in entries), arb(0))


def bracket(value, denominator):
    center = int(Q(str(value.mid().fmpq()))*denominator)
    lo, hi = Q(center-2, denominator), Q(center+2, denominator)
    assert ball(lo) < value < ball(hi)
    return [str(lo), str(hi)]


def verify():
    target, baseline, endpoint = endpoint_and_baseline()
    lift = runpy.run_path(str(HERE / "uniform-trine-kraus-lift.py"))
    assert tuple(endpoint["bell_kernel"]) == lift["H"]
    assert endpoint["sites_ABS"] == [0, 32, 16]
    assert all(u*u.T == eye(2) for u in lift["DECORATIONS"])
    assert all((u.T*v).trace() == 2*int(i == j)
               for i, u in enumerate(lift["DECORATIONS"]) for j, v in enumerate(lift["DECORATIONS"]))
    seed = [(Matrix.hstack(*(Matrix.vstack(*z) for z in a)), Matrix.hstack(*(Matrix.vstack(*z) for z in b)))
            for _, a, b in lift["reduced_branches"]()]
    h = diag(*(entry for entry in lift["H"] for _ in range(2)))
    branches, effects, projectors = rotated_branches(seed, h)
    constraints, response, products = gram_maps(branches, effects, lift["DECORATIONS"], Q(9, 16)*lift["WEIGHT"])

    kernel = diag(*lift["H"]).reshape(16, 1)
    assert products.rows == 180 and (products*kernel).applyfunc(expand) == zeros(180, 1)
    span_det = minor(products.extract([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 15, 16], range(15)))
    assert span_det == [627, 416]
    rhs = Matrix([int(i == j) for i, j in upper(8)] + [Q(4, 3), 0, Q(4, 3)]*3)
    augmented_constraints = constraints.row_join(rhs)
    for offset, (i, j) in enumerate(upper(2)):
        reset_rows = [upper(8).index((2*r+i, 2*r+j)) for r in BELL]
        marginal_rows = [36+3*label+offset for label in range(3)]
        assert (sum((augmented_constraints[k, :] for k in reset_rows), zeros(1, 46))
                == sum((augmented_constraints[k, :] for k in marginal_rows), zeros(1, 46)))
    constraint_det = minor(constraints.extract(CONSTRAINT_ROWS, range(42)))
    assert constraint_det == [758, 670]

    target, baseline = target.reshape(256, 1), baseline.reshape(256, 1)
    delta = target-baseline
    alignment = (delta.T*response).applyfunc(expand)
    system = constraints[list(CONSTRAINT_ROWS), :].col_join(response[[0, 51], :]).col_join(alignment)
    values = rhs[list(CONSTRAINT_ROWS), :].col_join(Matrix([target[0], Q(1, 4)-T/10, delta.dot(baseline)+T/10]))
    system_det = minor(system)
    assert system_det == [67, 985]
    solution = ball_matrix(system).solve(ball_matrix(values))
    identity = [int(i == j) for _ in range(3) for i, j in upper(5)]
    assert all(abs(z-a) < ball(Q(3, 40)) for z, a in zip(solution.entries(), identity, strict=True))

    actual = (ball_matrix(response)*solution).entries()
    residual = [ball(value)-z for value, z in zip(target, actual, strict=True)]
    bell3 = [16*i+j for i, j in product(range(12, 16), repeat=2)]
    bell3_floor = sum((target[k]-Q(int(k % 17 == 0), 4))**2 for k in bell3)
    full_squared, bell3_squared = squared_norm(residual), squared_norm(residual[k] for k in bell3)
    assert bell3_floor == Q(1153, 53792)
    assert bell3_squared < ball(bell3_floor-Q(3, 500000))
    assert full_squared > ball(Q(1, 4))
    assert squared_norm(z-ball(j) for z, j in zip(actual, baseline, strict=True)) < ball(Q(1, 40000000))
    # R456's published alignment increment gives an upper bound on its descent.
    r456_drop_upper = 2*Q(2, 10**9)
    drop = T/5-Q(1, 40000000)-r456_drop_upper
    assert drop == Q(19971, 10**9)
    assert ball(delta.dot(delta)-r456_drop_upper)-full_squared > ball(drop)

    differences = []
    for k, value in enumerate(residual):
        if k == 0 or (target[k] == 0 and response[k, :] == zeros(1, 45)):
            assert value.contains(0)
        else:
            assert not value.contains(0)
            differences.append([*divmod(k, 16), *bracket(value, 10**13)])
    assert len(differences) == 55 and target[51] == Q(59, 328)
    return {
        "canonical_endpoint": endpoint,
        "cayley_parameter": str(T),
        "encoder_decoder_choi_ranks_per_label": [6, 10],
        "encoder_Bell3_projector_numerators": [str(value) for value in projectors],
        "constraint_rows": list(CONSTRAINT_ROWS),
        "determinants_in_F1009_omega_squared_11": {
            "constraint": constraint_det, "augmented": system_det, "Kraus_span": span_det,
        },
        "appended_rhs": [str(value) for value in values[-3:]],
        "decoder_gram_eigenvalue_strict_lower": "5/8",
        "matched_choi_rank": 15,
        "target_minus_witness_columns": ["row", "column", "open_lower", "open_upper"],
        "target_minus_witness": differences,
        "differing_payload_entries": len(differences),
        "equal_payload_entries": 256-len(differences),
        "J_0_0": str(target[0]),
        "J_3_3": str(Q(1, 4)-T/10),
        "J_3_3_witness_minus_target": str(Q(1, 4)-T/10-target[51]),
        "Bell3_diagonal_open_intervals": [bracket(actual[17*i], 10**13) for i in range(12, 16)],
        "Bell3_floor": str(bell3_floor),
        "Bell3_squared_residual_open_interval": bracket(bell3_squared, 10**14),
        "Bell3_squared_drop_strict_lower": "3/500000",
        "squared_difference_from_seed_strict_upper": "1/40000000",
        "seed_squared_payload_residual": str(delta.dot(delta)),
        "R456_alignment_increment_from_seed": "1/500000000",
        "R456_squared_drop_from_seed_upper": str(r456_drop_upper),
        "R457_squared_payload_residual_open_interval": bracket(full_squared, 10**14),
        "R457_vs_R456_squared_drop_strict_lower": str(drop),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    with ctx.workprec(256):
        print(json.dumps(verify(), indent=2, allow_nan=False))
