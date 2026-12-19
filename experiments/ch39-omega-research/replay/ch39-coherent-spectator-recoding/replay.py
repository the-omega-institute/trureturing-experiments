"""Replay the marked (A, B, S) = (0, 32, 16) coherent recoding."""
import hashlib
import json
import os
import runpy
import subprocess
import sys
from itertools import product
from pathlib import Path

from sympy import I, Matrix, Rational, diag, eye, expand
from sympy import kronecker_product as kron, sqrt, trace, zeros


ROOT = Path(__file__).resolve().parent
AB = range(4)
CUT = range(8)
BITS = range(2)
X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
COEFFICIENTS = (Rational(6, 41), Rational(6, 41), Rational(23, 164))


def clean(matrix):
    return matrix.applyfunc(expand)


def outer(ket, bra=None):
    return ket * (ket if bra is None else bra).H


def swap(first, second):
    return eye(8) - outer(first - second)


def rotate(first, second, cosine, sine):
    return (eye(8) + (cosine - 1) * (outer(first) + outer(second))
            + sine * (outer(second, first) - outer(first, second)))


def replay_prerequisite(directory, args, expected):
    run = subprocess.run(
        [sys.executable, "-IB", "replay.py", *args], cwd=directory,
        check=True, stdout=subprocess.PIPE, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
    )
    assert hashlib.sha256(run.stdout).hexdigest() == expected, directory
    return json.loads(run.stdout)


def complete_matched_choi(source):
    """Recover the entire real Choi matrix from the certified #3689 equations."""
    known_rows = source["MATCH_ROWS"]
    omitted = source["OMIT_FOR_TP"]
    kernel = Matrix([source["H"][x] if x == u else 0 for x, u in product(AB, repeat=2)])
    assert kernel[0] != 0
    supplied = Matrix(source["physical_target"]().tolist()) / 328
    result = zeros(16)
    assert set(known_rows) | omitted == {(a, b) for a in range(1, 16) for b in range(a, 16)}
    assert len(set(known_rows)) == 110 and len(omitted) == 10
    for a, b in known_rows:
        result[a, b] = result[b, a] = supplied[a, b]
    assert all(kernel[a] == kernel[b] == 0 for a, b in omitted)
    for row in (*range(1, 16), 0):
        result[row, 0] = result[0, row] = -sum(result[row, k] * kernel[k] for k in range(1, 16)) / kernel[0]
    for x in AB:
        for y in range(x, 4):
            [missing] = [u for u in AB if (4 * x + u, 4 * y + u) in omitted]
            a, b = 4 * x + missing, 4 * y + missing
            result[a, b] = result[b, a] = int(x == y) - sum(
                result[4 * x + u, 4 * y + u] for u in AB if u != missing
            )
    assert result * kernel == zeros(16, 1)
    assert result == supplied
    return result


def check_branch_contraction(source, certificate, matched):
    """Exercise the four distinct branches at the rounded certificate center."""
    scale = source["U_SCALE"]
    gram_scale = source["M_SCALE"]
    columns = Matrix(source["initial_basis"](certificate["cayley_skew_upper_integer_numerators"]).tolist())
    columns /= scale
    labels = certificate["labels_by_shift_then_character"]
    gram_entries = iter(certificate["decoder_gram_upper_integer_numerators"])
    encoders, decoders = [], []
    for label in AB:
        selected = columns[:, [i for i, j in enumerate(labels) if j == label]]
        complement = columns[:, [i for i, j in enumerate(labels) if j != label]]
        t = Matrix(16, 12, lambda row, col:
                   Rational(60, source["H"][row % 4]) * complement[4*(row % 4)+row//4, col])
        gram = zeros(12)
        for i in range(12):
            for k in range(i, 12):
                gram[k, i] = gram[i, k] = Rational(next(gram_entries), gram_scale)
        encoders.append(selected * selected.T)
        decoders.append(4 * t * gram * t.T)

    composed = zeros(16)
    for x, y in product(AB, repeat=2):
        for a, b in product(AB, repeat=2):
            composed[4*x+a, 4*y+b] = sum(
                encoder[4*x+u, 4*y+v] * decoder[4*u+a, 4*v+b] / 4
                for encoder, decoder in zip(encoders, decoders)
                for u, v in product(AB, repeat=2)
            )
    residuals = {
        "standalone_A": sum(encoders, zeros(16)) / 4 - eye(16) / 4,
        "standalone_B": sum(decoders, zeros(16)) / 4 - eye(16) / 4,
        "matched": composed - matched,
    }
    bound = Rational(1, 10**12)
    assert all(max(map(abs, difference)) < bound for difference in residuals.values())
    return {"strict_entry_bound": str(bound), "entries_per_map": 256}


def code():
    triplet_zero = (eye(4)[:, 1] + eye(4)[:, 2]) / sqrt(2)
    singlet = (eye(4)[:, 1] - eye(4)[:, 2]) / sqrt(2)
    raw_basis = Matrix.hstack(eye(4)[:, 0], triplet_zero, eye(4)[:, 3], singlet)
    slices = tuple(kron(eye(4), eye(2)[:, i]) for i in BITS)
    d0, d1, d2, d3 = (
        sum((eye(8)[:, i] for i in CUT if i.bit_count() == weight), zeros(8, 1))
        / sqrt(multiplicity)
        for weight, multiplicity in enumerate((1, 3, 3, 1))
    )
    q1 = (sqrt(2) * slices[1] * raw_basis[:, 0] - slices[0] * triplet_zero) / sqrt(3)
    q2 = (sqrt(2) * slices[0] * raw_basis[:, 2] - slices[1] * triplet_zero) / sqrt(3)
    singlet0, singlet1 = (v * singlet for v in slices)
    dicke = Matrix.hstack(d0, d1, d2, d3)
    p = dicke * dicke.H
    q = eye(8) - p
    embeddings = (clean(dicke * raw_basis.H),
                  clean(Matrix.hstack(q1, -q2, singlet0, singlet1) * raw_basis.H))
    w = clean(sum((j * v.H for j, v in zip(embeddings, slices)), zeros(8)))
    assert clean(w.H * w) == eye(8)
    assert clean(w * w.H) == eye(8)
    assert clean(w * kron(eye(4), Z) * w.H) == p - q
    for i, k in product(BITS, repeat=2):
        assert clean(w * slices[i]) == embeddings[i]
        assert clean(embeddings[i].H * embeddings[k]) == int(i == k) * eye(4)
    assert clean(outer(embeddings[0])) == p and clean(outer(embeddings[1])) == q

    bridge = swap(d3, singlet0)
    assert bridge * d3 == singlet0 and clean(bridge * singlet0) == d3
    rotations = []
    for d, other, cosine, sine in (
        (d1, q1, sqrt(6) / 3, sqrt(3) / 3),
        (d2, q2, sqrt(3) / 3, -sqrt(6) / 3),
    ):
        within_q = swap(singlet0, other)
        within_p = rotate(d, d3, cosine, sine)
        assert clean(within_q * p - p * within_q) == zeros(8)
        assert clean(within_p * p - p * within_p) == zeros(8)
        implemented = clean(within_q * bridge * within_p * bridge * within_q)
        assert implemented == clean(rotate(d, other, cosine, sine))
        rotations.append(implemented)
    assert clean(rotations[0] * rotations[1] * bridge) == w
    gram = raw_basis.H * slices[0].H * p * slices[0] * raw_basis
    assert clean(gram) == diag(1, Rational(2, 3), Rational(1, 3), 0)
    return w, embeddings, p, q, singlet


def choi_action(choi, bell, matrix):
    coordinates = clean(bell.H * matrix * bell)
    image = sum((coordinates[x, y] * choi[4*x:4*x+4, 4*y:4*y+4]
                 for x, y in product(AB, repeat=2)), zeros(4))
    return clean(bell * image * bell.H)


def pauli_target(matrix):
    output = kron(eye(4) / 4, sum((matrix[2*j:2*j+2, 2*j:2*j+2] for j in AB), zeros(2)))
    for coeff, sigma in zip(COEFFICIENTS, (X, Y, Z)):
        left = kron(sigma, eye(2), eye(2))
        right = kron(eye(2), sigma, eye(2))
        inner = right * matrix - matrix * right
        output -= coeff * (left * inner - inner * left) / 4
    return clean(output)


def verify_channels(chois):
    w, j, p, q, singlet = code()
    release = kron(Z, X, eye(2))
    encode_released = w * release.H
    phi = Matrix([1, 0, 0, 1]) / sqrt(2)
    bell = Matrix.hstack(kron(Y, eye(2)) * phi, *(-I * kron(Y, sigma) * phi for sigma in (X, Y, Z)))
    assert bell.H * bell == eye(4)

    # Verify the universal Kraus stencil on all AB matrix units. Linearity gives
    # it for each Kraus matrix, and composition uses the same two isometries.
    for a, b in product(AB, repeat=2):
        unit = outer(eye(4)[:, a], eye(4)[:, b])
        paired = clean(sum((emb * unit * emb.H for emb in j), zeros(8)))
        assert clean(paired - w * kron(unit, eye(2)) * w.H) == zeros(8)
        assert clean(paired * p - p * paired) == zeros(8)
        for emb in j:
            assert clean(paired * emb - emb * unit) == zeros(8, 4)

    receipt = {}
    for name, choi in chois.items():
        images = []
        for a, b in product(CUT, repeat=2):
            unit = outer(eye(8)[:, a], eye(8)[:, b])
            arrived = release * unit * release.H
            encoded = clean(encode_released * arrived * encode_released.H)
            assert encoded == clean(w * unit * w.H)
            coded_output = zeros(8)
            for i, k in product(BITS, repeat=2):
                block = clean(j[i].H * encoded * j[k])
                coded_output += j[i] * choi_action(choi, bell, block) * j[k].H
            decoded = clean(w.H * coded_output * w)
            if name == "matched":
                expected = pauli_target(unit)
            else:
                expected = kron(eye(4) / 4, Matrix(2, 2, lambda i, k:
                                sum(unit[2*x+i, 2*x+k] for x in AB)))
            assert decoded == expected, (name, a, b)
            # Exercise the physical output chart and its pullback, too.
            returned = clean(encode_released.H * coded_output * encode_released)
            assert clean(release.H * returned * release) == expected
            images.append(list(map(str, decoded)))

        initial = Matrix(8, 8, images[0]).applyfunc(Rational)
        coded_initial = clean(w * initial * w.H)
        spectator_one = kron(eye(4), diag(0, 1))
        singlet_effect = kron(outer(singlet), eye(2))
        outcomes = {
            "decoded_Q": trace(q * initial),
            "decoded_AB_singlet": trace(singlet_effect * initial),
            "decoded_S1": trace(spectator_one * initial),
            "coded_Q": expand(trace(q * coded_initial)),
            "coded_S1": expand(trace(spectator_one * coded_initial)),
        }
        expected_q = Rational(37, 82) if name == "matched" else Rational(1, 2)
        expected_singlet = Rational(29, 164) if name == "matched" else Rational(1, 4)
        assert tuple(outcomes.values()) == (expected_q, expected_singlet, 0, 0, expected_q)
        receipt[name] = {
            "original_matrix_units": len(images),
            "spectator_off_diagonal_units": 32,
            "matrix_unit_outputs_sha256": hashlib.sha256(json.dumps(images).encode()).hexdigest(),
            "on_000": {key: str(value) for key, value in outcomes.items()},
        }
    return receipt


def main():
    locality_path = ROOT.parent / "ch39-symmetric-sector-spectator"
    serial_path = ROOT.parent / "ch39-four-label-serial"
    pinned_inputs = {
        locality_path / "replay.py": "770fb46c52cb9f747e741b9556fc1492f777fdac3ddcd635cafab0ea824863c6",
        serial_path / "replay.py": "2f718490ad3c17e6d2de121d50969e2f5a37fa9d1e62646711d144b607363b3a",
        serial_path / "certificate.json": "aff9a43f4fd2d807515f7b560d6099b79b1b79a39023425479ca72d4ec1f334a",
    }
    for path, expected in pinned_inputs.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path
    no_go = replay_prerequisite(
        locality_path, [], "acdc2c3427677fd2161946084c5668bd72b11282ca36e0b2cf92981133a7a855",
    )
    serial = replay_prerequisite(
        serial_path, ["certificate.json"], "5ee7b31ea447ae66b216c6a647471aefdb78977a5ce71fe165ef6c8c8c4818dd",
    )
    source = runpy.run_path(str(serial_path / "replay.py"))
    matched = complete_matched_choi(source)
    # A_j comes from an orthogonal partition; its projection sum is I_16.
    # B_j has C(B_j)=4 W_j, and the certified system gives Σ W_j=I_16/4.
    certificate = json.loads((serial_path / "certificate.json").read_bytes())
    labels = certificate["labels_by_shift_then_character"]
    selectors = [diag(*(int(label == j) for label in labels)) for j in AB]
    assert sum(selectors, zeros(16)) == eye(16)
    assert serial["weights"] == ["1/4"] * 4
    encoder_average = sum(selectors, zeros(16)) / 4
    decoder_average = eye(16) / 4  # The first 136 certified decoder equations.
    branch_check = check_branch_contraction(source, certificate, matched)
    maps = verify_channels({
        "standalone_A": encoder_average,
        "standalone_B": decoder_average,
        "matched": matched,
    })
    assert no_go["target_symmetric_leakage_dicke_diagonal"][0] == maps["matched"]["on_000"]["decoded_Q"]
    assert no_go["reset_symmetric_leakage_constant"] == maps["standalone_A"]["on_000"]["decoded_Q"]
    print(json.dumps({
        "sites_ABS": [0, 32, 16],
        "release_frame": "Z_A tensor X_B tensor I_S",
        "coherent_bridge_calls_per_direction": 5,
        "sector_ranks": [4, 4],
        "direct_S0_compression_gram": ["1", "2/3", "1/3", "0"],
        "branch_prerequisite_receipt": serial,
        "locality_prerequisite_receipt": no_go,
        "rational_center_branch_contraction_crosscheck": branch_check,
        "matched_choi_independent_entries": 110,
        "matched_choi_entries_recovered_by_kernel": 16,
        "matched_choi_entries_recovered_by_trace_preservation": 10,
        "maps": maps,
    }, indent=2))


if __name__ == "__main__":
    main()
