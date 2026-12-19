"""Exact three-label trine Kraus lift for the calibrated #3715 cut."""

import hashlib
import json
import runpy
from itertools import product
from pathlib import Path

from sympy import Matrix, Rational as Q, expand, eye, kronecker_product, sqrt, zeros

PAYLOAD = range(4)
CUT = range(8)
H = (-30, 64, 64, 66)
WEIGHT = Q(1, 3)
G, C, D = Q(2, 3), Q(51, 82), Q(11, 246)
S = 3 * G * C * Q(30, 66)**2
E = WEIGHT - S
BETA = Q(66, 64)**2 * E / (3 * G)
GAMMA = Q(66, 64)**2 / (9 * G)

# One multiplicity matrix for each Bell row.
DECORATIONS = (
    eye(2), Matrix([[0, 1], [1, 0]]), Matrix([[1, 0], [0, -1]]),
    Matrix([[0, -1], [1, 0]]),
)
QUARTER_TURN = DECORATIONS[3]


def decorate(motifs):
    """Apply the Bell-row decorations and the common Kraus scale."""
    return [
        (sqrt(3) / 2 * Matrix.vstack(*[
            kronecker_product(row.T, decoration[index, :])
            for row, decoration in zip(motif, DECORATIONS, strict=True)
        ])).applyfunc(expand)
        for motif, index in product(motifs, range(2))
    ]


def reduced_branches():
    """Yield each trine direction and its encoder and decoder motifs."""
    remaining = G - BETA - C * BETA / D
    assert remaining == Q(65, 1056) and G - GAMMA > 0
    a, b, ell = C - D, G - 2 * BETA, G - 2 * GAMMA
    assert abs(a - b) < ell < a + b
    n = (a*a + b*b - ell*ell) / (2 * a * b)
    m = (a - b*n) / ell
    u_seed = Matrix([sqrt((1 + n)/2), sqrt((1 - n)/2)])
    t_seed = Matrix([sqrt((1 + m)/2), -sqrt((1 - m)/2)])
    z = zeros(2, 1)
    w = Matrix([sqrt(WEIGHT), 0])
    wp = QUARTER_TURN * w

    for x, y in ((1, 0), (-Q(1, 2), sqrt(3)/2), (-Q(1, 2), -sqrt(3)/2)):
        rotation = Matrix([[x, -y], [y, x]])
        v, u, t = Matrix([x, y]), rotation * u_seed, rotation * t_seed
        vp, up, tp = (QUARTER_TURN * vector for vector in (v, u, t))
        encoder = [
            (sqrt(G)*v, z, z, Matrix([sqrt(S), 0])),
            (z, sqrt(G)*u, z, Matrix([sqrt(E), 0])),
            (z, z, sqrt(G)*t, wp),
        ]
        decoder = [
            (sqrt(C)*v, -sqrt(BETA)*u, z, w),
            (z, z, -sqrt(GAMMA)*t, wp),
            (sqrt(D)*vp, sqrt(C*BETA/D)*up, z, z),
            (z, sqrt(remaining)*up, z, z),
            (z, z, sqrt(G - GAMMA)*tp, z),
        ]
        yield v, encoder, decoder


def branches():
    for v, encoder, decoder in reduced_branches():
        yield v, [operator.T for operator in decorate(encoder)], decorate(decoder)


def choi_columns(operators):
    """Vectorize K at index 4*x+a for input x and output a."""
    return Matrix.hstack(*(operator.T.reshape(16, 1) for operator in operators))


def output_partial_trace(choi):
    return Matrix(4, 4, lambda x, y: sum(choi[4*x+a, 4*y+a] for a in PAYLOAD))


def decoded_reset_outputs():
    return [
        ["1/4" if x//2 == y//2 and a//2 == b//2
         and (a % 2, b % 2) == (x % 2, y % 2) else "0"
         for a, b in product(CUT, repeat=2)]
        for x, y in product(CUT, repeat=2)
    ]


def verify():
    source = runpy.run_path(str(Path(__file__).with_name("arbitrary-encoder-weights.py")))
    endpoint = source["verify_endpoint"]()
    bell = source["calibrated_bell_columns"]()
    target_rows = source["payload_choi"](bell)
    target = Matrix(target_rows)
    decode = source["decoded_cut_outputs"]
    assert endpoint["bell_kernel"] == list(H)
    assert endpoint["payload_choi_numerators_sha256"] == (
        "660180c8cab051fb4460cd4f21d078b6b33fb472d2b5bd02dd0b2e30df83652b"
    )

    h = Matrix(16, 1, lambda index, _: H[index//5] if index % 5 == 0 else 0)
    resets = [zeros(16), zeros(16)]
    matched = zeros(16)
    ranks_by_label, returns_by_label = [], []
    product_count = 0
    for v, encoders, decoders in branches():
        assert (len(encoders), len(decoders)) == (6, 10)
        ranks = []
        for index, operators in enumerate((encoders, decoders)):
            marginal = sum((operator.T * operator for operator in operators), zeros(4))
            assert marginal.applyfunc(expand) == eye(4)
            columns = choi_columns(operators)
            ranks.append((columns.T * columns).applyfunc(expand).rank())
            resets[index] += WEIGHT * (columns * columns.T).applyfunc(expand)
        ranks_by_label.append(ranks)

        projection = kronecker_product(v * v.T, eye(2))
        encoder_columns = Matrix.hstack(*(operator[:, 0] for operator in encoders))
        decoder_rows = Matrix.vstack(*(operator[0, :] for operator in decoders))
        assert (4*WEIGHT * encoder_columns * encoder_columns.T).applyfunc(expand) == G * projection
        assert (4*WEIGHT * decoder_rows.T * decoder_rows).applyfunc(expand) == (C-D)*projection + D*eye(4)

        columns = choi_columns([(b*a).applyfunc(expand) for b, a in product(decoders, encoders)])
        assert (columns.T * h).applyfunc(expand) == zeros(columns.cols, 1)
        product_count += columns.cols
        branch_choi = (columns * columns.T).applyfunc(expand)
        returns_by_label.append(branch_choi[0, 0])
        matched += WEIGHT * branch_choi

    assert ranks_by_label == [[6, 10]] * 3
    assert resets == [eye(16)/4, eye(16)/4]
    expected_reset = decoded_reset_outputs()
    for reset in resets:
        assert decode(reset.tolist(), bell) == expected_reset
    assert product_count == 180
    assert output_partial_trace(matched) == eye(4)
    assert matched * h == zeros(16, 1)
    assert all(value.is_Rational for value in matched)
    principal_det = matched[:15, :15].det()
    assert principal_det > 0
    det_mod_101 = int(principal_det.p) * pow(int(principal_det.q), -1, 101) % 101
    assert det_mod_101 == 75
    singlet_return = 9 * G * C / 8
    assert singlet_return == matched[0, 0] == target[0, 0] == Q(153, 328)
    assert returns_by_label == [singlet_return] * 3

    residual = matched - target
    assert residual == residual.T and residual*h == zeros(16, 1)
    assert output_partial_trace(residual) == zeros(4)
    changed = [
        [r, s, str(matched[r, s]), str(target[r, s]), str(residual[r, s])]
        for r, s in product(range(16), repeat=2) if r <= s and residual[r, s] != 0
    ]
    payload_count = sum(value != 0 for value in residual)
    matched_cut = decode(matched.tolist(), bell)
    target_cut = decode(target_rows, bell)
    cut_count = sum(a != b for a_row, b_row in zip(matched_cut, target_cut, strict=True)
                    for a, b in zip(a_row, b_row, strict=True))
    norm_squared = sum(value**2 for value in residual)
    strings = [[str(value) for value in row] for row in matched.tolist()]
    lift_digest = hashlib.sha256(json.dumps(strings, separators=(",", ":")).encode()).hexdigest()
    assert (payload_count, len(changed), cut_count) == (39, 27, 512)
    assert residual[3, 3] == Q(23, 328) and residual[0, 5] == residual[0, 10] == -Q(3, 41)
    assert norm_squared == Q(13416517292005301505937665832244341297,
                             39166300449213363491901334425392119808)
    assert lift_digest == "c81eedf66c0bc47243ab69b444b95ad0f4ca83c34580808daea3bc4feab49a32"

    return {
        "canonical_endpoint": endpoint,
        "weights": [str(WEIGHT)] * 3,
        "branch_kraus_scale": "sqrt(3) / 2",
        "branch_tp_entries_checked": 96,
        "branch_tp_marginal_each_stage_each_label": "I_4",
        "encoder_decoder_choi_ranks_by_label": ranks_by_label,
        "payload_reset_entries_checked": 512,
        "average_payload_choi_each_stage": "I_16 / 4",
        "decoded_reset_each_stage": "D tensor id_S, D(M) = tr(M) I_4 / 4",
        "decoded_reset_matrix_units_checked_per_stage": 64,
        "spectator_off_diagonal_units_checked_per_stage": 32,
        "trine_compression_entries_checked": 96,
        "encoder_singlet_compression": "(2/3) P_j",
        "decoder_singlet_compression": "(71/123) P_j + (11/246) I_4",
        "matched_tp_entries_checked": 16,
        "matched_kraus_H_amplitudes_checked": product_count,
        "matched_choi_H_entries_checked": 16,
        "matched_payload_choi_rank": 15,
        "matched_payload_kernel": "complex span of vec(diag(-30,64,64,66))",
        "matched_principal_minor_indices_zero_based": list(range(15)),
        "matched_principal_minor_determinant": str(principal_det),
        "matched_principal_minor_determinant_mod_101": det_mod_101,
        "singlet_return_by_label": list(map(str, returns_by_label)),
        "matched_singlet_return": str(matched[0, 0]),
        "lift_singlet_output_diagonal": [str(matched[i, i]) for i in PAYLOAD],
        "target_singlet_output_diagonal": [str(target[i, i]) for i in PAYLOAD],
        "matched_payload_choi_fraction_strings_compact_json_sha256": lift_digest,
        "full_endpoint_difference": {
            "index": "Reference-first Choi, zero-based 4*x+a for input x and output a",
            "payload_entries_compared": 256,
            "payload_entries_changed": payload_count,
            "diagonal_entries_changed": sum(residual[i, i] != 0 for i in range(16)),
            "frobenius_norm_squared": str(norm_squared),
            "zero_output_partial_trace": True,
            "annihilates_vec_H": True,
            "bell_and_spectator_entries_changed": 4 * payload_count,
            "computational_and_spectator_entries_changed": cut_count,
            "columns": ["row", "column", "lift", "target", "lift_minus_target"],
            "upper_triangle_changed_entries": changed,
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    print(json.dumps(verify(), indent=2, allow_nan=False))
