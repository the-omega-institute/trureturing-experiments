"""Replay the R458 and R459 endpoints using the landed #3723 construction."""

import hashlib
import json
import runpy
from itertools import product
from pathlib import Path

from flint import arb, arb_mat, ctx
from sympy import Matrix, Rational as Q, diag, expand, eye, zeros


HERE = Path(__file__).resolve().parent
ROTATION_PIN = "e0da806102130e9a6b374eb0bfa25315781a4cb6"
PINNED_FILES = {
    "trine-cross-label-rotation.py": "396e4434ab9388ba37a797864d572da9799b02757448ae2c96a105fbf85e829d",
    "uniform-trine-kraus-lift.py": "b7ac25eb9d28720f81ebfee6e527341d5fa7ff99d560c608d0cb777a7f98d3dc",
    "uniform-trine-kraus-lift.json": "8f8c49e678df653931335e4b918749f54051b1e64f283eab96699430fe63c209",
}
GRID = 10**35
BELL = range(4)
PAIRS = {
    "pair_0_1": ((0, 1), (1, 0)),
    "pair_1_2": ((1, 2), (2, 1)),
    "bell3": ((3, 3),),
}
SPAN_ROWS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 15, 16]


def rotate(branches, weights, first, second, reflection, t):
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    rotation = eye(8)
    x, y = slice(2*first, 2*first+2), slice(2*second, 2*second+2)
    rotation[x, x] = rotation[y, y] = c*eye(2)
    rotation[x, y], rotation[y, x] = -s*reflection, s*reflection.T
    assert (rotation.T*rotation).applyfunc(expand) == eye(8)
    decoder_rotation = weights.inv()*rotation*weights
    return [((rotation*a).applyfunc(expand), (decoder_rotation*b).applyfunc(expand))
            for a, b in branches]


def interval(value):
    floor = int((value.mid()*GRID).floor().unique_fmpz())
    lo, hi = floor-1, floor+2
    assert arb(str(Q(lo, GRID))) < value < arb(str(Q(hi, GRID)))
    return [str(lo), str(hi)]


def exact_rows(matrix, base):
    return [[{str(d): str(q) for q, d in sorted(base["radical_terms"](v)) if q}
             for v in row] for row in matrix.tolist()]


def replay_endpoint(branches, target, delta, weights, lift, base, values, rhs, q):
    effects = [(a*a.T).applyfunc(expand) for a, _ in branches]
    assert sum(effects, zeros(8)) == eye(8)
    assert all(e[2*x:2*x+2, 2*x:2*x+2].trace() == Q(2, 3)
               for e in effects for x in BELL)
    assert all((a.T*weights*b).applyfunc(expand) == zeros(3, 5) for a, b in branches)

    constraint, response, products = base["gram_maps"](
        branches, effects, lift["DECORATIONS"], Q(9, 16)*lift["WEIGHT"]
    )
    assert products.rows == 180
    assert (products*diag(*lift["H"]).reshape(16, 1)).applyfunc(expand) == zeros(180, 1)
    span_det = base["minor"](products.extract(SPAN_ROWS, range(15)))
    assert span_det == ([775, 108], [531, 65])[q]

    # The omitted decoder TP rows follow from summing the reset marginals.
    augmented = constraint.row_join(rhs)
    for offset, (i, j) in enumerate(base["upper"](2)):
        reset = [base["upper"](8).index((2*x+i, 2*x+j)) for x in BELL]
        marginals = [36+3*label+offset for label in range(3)]
        assert sum((augmented[k, :] for k in reset), zeros(1, 46)) == sum(
            (augmented[k, :] for k in marginals), zeros(1, 46)
        )
    rows = list(base["CONSTRAINT_ROWS"])
    system = constraint[rows, :].col_join(response[[0, 51], :]).col_join(
        (delta.T*response).applyfunc(expand)
    )
    right = rhs[rows, :].col_join(Matrix(values))
    gram_det = base["minor"](system)
    assert gram_det == ([153, 899], [801, 616])[q]
    grams = base["ball_matrix"](system).solve(base["ball_matrix"](right))
    minors = []
    minor_lower = (arb("9/100000"), arb("19/10000"))[q]
    for label in range(3):
        block = [[arb(0) for _ in range(5)] for _ in range(5)]
        for k, (i, j) in enumerate(base["upper"](5)):
            block[i][j] = block[j][i] = grams[15*label+k, 0] - int(i == j)*arb("2/3")
        leading = [arb_mat([row[:k] for row in block[:k]]).det() for k in range(1, 6)]
        assert all(v > minor_lower for v in leading)
        minors.append([interval(v) for v in leading])

    actual = (base["ball_matrix"](response)*grams).entries()
    errors = [base["ball"](t)-v for t, v in zip(target, actual, strict=True)]
    mismatch = []
    for k, error in enumerate(errors):
        if k == 0 or (target[k] == 0 and response[k, :] == zeros(1, 45)):
            assert error.contains(0)
            errors[k] = arb(0)
        else:
            assert not error.contains(0)
            mismatch.append([*divmod(k, 16), *interval(error)])
    assert len(mismatch) == 63
    costs = {"all": base["squared_norm"](errors)}
    for name, blocks in PAIRS.items():
        costs[name] = base["squared_norm"](
            errors[16*(4*x+a)+4*y+b] for (x, y), a, b in product(blocks, BELL, BELL)
        )
    assert values[:2] == [Q(153, 328), Q(24999, 100000)]
    assert values[1]-target[51] == Q(287459, 4100000)
    upper_xor = [16*i+j for i, j in base["upper"](16) if i//4 ^ i%4 == j//4 ^ j%4]
    return costs, {
        "gram_determinant_mod_1009": gram_det,
        "span_determinant_mod_1009": span_det,
        "gram_system_sha256": base["digest"](
            exact_rows(system, base), sort_keys=True, separators=(",", ":")
        ),
        "upper_xor_response_sha256": base["digest"](
            exact_rows(response[upper_xor, :], base), sort_keys=True, separators=(",", ":")
        ),
        "gram_rhs": [str(v) for v in right[-3:]],
        "gram_coordinates": [interval(v) for v in grams.entries()],
        "shifted_gram_leading_minors": minors,
        "squared_residuals": {name: interval(v) for name, v in costs.items()},
        "target_minus_witness": mismatch,
        "mismatches": len(mismatch),
        "equalities": 256-len(mismatch),
    }


def verify():
    for name, expected in PINNED_FILES.items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == expected
    base = runpy.run_path(str(HERE / "trine-cross-label-rotation.py"))
    lift = runpy.run_path(str(HERE / "uniform-trine-kraus-lift.py"))
    target, seed_choi, endpoint = base["endpoint_and_baseline"]()
    assert endpoint["sites_ABS"] == [0, 32, 16]
    assert lift["WEIGHT"] == Q(1, 3) and tuple(endpoint["bell_kernel"]) == lift["H"]
    decorations = lift["DECORATIONS"]
    assert all(u*u.T == eye(2) for u in decorations)
    assert all((u.T*v).trace() == 2*int(i == j)
               for i, u in enumerate(decorations) for j, v in enumerate(decorations))
    seed = [(Matrix.hstack(*(Matrix.vstack(*z) for z in a)),
             Matrix.hstack(*(Matrix.vstack(*z) for z in b)))
            for _, a, b in lift["reduced_branches"]()]
    weights = diag(*(h for h in lift["H"] for _ in range(2)))
    r457, effects, _ = base["rotated_branches"](seed, weights)
    r458 = rotate(r457, weights, 0, 1, eye(2), Q(1, 10**6))

    t = base["T"]
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    e = effects[0][0:2, 4:6]
    k = expand((e[0, 1]+e[1, 0])/(-Q(4, 3)*c*s))
    ell = expand((e[1, 1]-e[0, 0])/(-Q(4, 3)*c*s))
    reflection = Matrix([[k, ell], [ell, -k]])
    assert (reflection.T*reflection).applyfunc(expand) == eye(2)
    for a, _ in r458:
        assert expand((reflection.T*(a*a.T)[2:4, 4:6]).trace()) == 0
    r459 = rotate(r458, weights, 1, 2, reflection, -Q(1, 100))

    target, seed_choi = target.reshape(256, 1), seed_choi.reshape(256, 1)
    delta = target-seed_choi
    rhs = Matrix([int(i == j) for i, j in base["upper"](8)] + [Q(4, 3), 0, Q(4, 3)]*3)
    alignment = delta.dot(seed_choi) + t/10
    results, costs = {}, {}
    for q, branches in enumerate((r458, r459)):
        values = [target[0], Q(1, 4)-t/10, alignment+Q(1+q, 4000)]
        tag = ("R458", "R459")[q]
        costs[tag], results[tag] = replay_endpoint(
            branches, target, delta, weights, lift, base, values, rhs, q
        )
    drops = {name: costs["R458"][name]-v for name, v in costs["R459"].items()}
    assert drops["all"] > arb("4648/10000000")
    assert drops["pair_1_2"] > arb("9255/1000000000")
    assert drops["pair_0_1"] < 0 < drops["bell3"]
    assert costs["R459"]["all"] > arb("1/4")
    return {
        "rotation_pin": ROTATION_PIN,
        "canonical_endpoint": endpoint,
        "reference_first_index": "4*input_Bell+output_Bell",
        "interval_denominator": str(GRID),
        "target_minus_witness_columns": ["row", "column", "open_lower_numerator", "open_upper_numerator"],
        "unlisted_target_minus_witness_entries": "0",
        "reset_tp_constraint_rows": list(base["CONSTRAINT_ROWS"]),
        "reflection": exact_rows(reflection, base),
        "R458_cayley_parameter": "1/1000000",
        "R459_cayley_parameter": "-1/100",
        "encoder_decoder_choi_ranks_per_label": [6, 10],
        "matched_payload_choi_rank": 15,
        "standalone_payload_reset_choi": "I_16/4",
        "J_3_3_witness_minus_target": "287459/4100000",
        "decoded_squared_residual_scale": 4,
        "endpoints": results,
        "R458_minus_R459_squared_residuals": {name: interval(v) for name, v in drops.items()},
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    with ctx.workprec(256):
        print(json.dumps(verify(), indent=2, allow_nan=False))
