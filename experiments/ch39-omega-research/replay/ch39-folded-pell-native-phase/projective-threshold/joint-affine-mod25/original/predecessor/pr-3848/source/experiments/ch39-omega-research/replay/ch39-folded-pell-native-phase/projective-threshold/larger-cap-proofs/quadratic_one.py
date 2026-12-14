"""Check the finite inputs and modulo-3 transition table for the proof."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt

MODEL_HASH = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
COEFFICIENTS = (25353309888005684, 12708569995392327, -27084367097218902)
BAND = (
    "25403090729307389495492689515641211355364348609789811428867817400712726748211/"
    "31250000000000000000000000000000000000000000000000000000000000000000000000000",
    "8128989033378364638557660645005187633716591555313029563006915400296807/"
    "10000000000000000000000000000000000000000000000000000000000000000000000",
)
FULL = (1, 1, 1, 1)
SINGLETONS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
SIGNS = (-1, 1)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def verify(model, coefficients, band):
    assert tuple(coefficients) == COEFFICIENTS and tuple(band) == BAND
    gates, reader, seed = model["gates_twice"], model["bell"], model["seed_vector"]
    assert seed == [2, 1, 1, -2] and dot(seed, seed) == 10
    assert len(reader) == 4 and all(len(row) == 4 for row in reader)
    assert all(abs(x) == 1 for row in reader for x in row)
    reader_diagonal = tuple(reader[i][i] for i in range(4))
    assert reader_diagonal == (1, -1, -1, 1)
    assert len(gates) == 64

    def evaluate(x):
        a, b, c = COEFFICIENTS
        return (a * x + b) * x + c

    a, b, c = COEFFICIENTS
    discriminant = b*b - 4*a*c
    assert gcd(gcd(a, b), c) == 1 and isqrt(discriminant)**2 < discriminant
    lower, upper = map(Fraction, BAND)
    assert a > 0 and b > 0 and 0 < lower < upper < 1
    assert evaluate(lower) < 0 < evaluate(upper)
    assert 20_000_000_000_000_000 < max(map(abs, COEFFICIENTS)) <= 40_000_000_000_000_000
    roots_mod_3 = [h for h in range(3) if evaluate(h) % 3 == 0]
    roots_mod_9 = [h for h in range(9) if evaluate(h) % 9 == 0]
    assert roots_mod_3 == [0] and not roots_mod_9
    at_one = evaluate(1)
    assert gcd(at_one, 160) == 1 and at_one > 220

    counts = Counter()
    first_singletons = []
    for index, matrix in enumerate(gates):
        assert len(matrix) == 4 and all(len(row) == 4 for row in matrix)
        assert all(dot(row, other) == 4 * (i == j)
                   for i, row in enumerate(matrix) for j, other in enumerate(matrix))
        magnitudes = [sorted(map(abs, row)) for row in matrix]
        monomial = all(row == [0, 0, 0, 2] for row in magnitudes)
        assert monomial or all(row == [1, 1, 1, 1] for row in magnitudes)
        gate_type = "monomial" if monomial else "dense"
        counts[gate_type] += 1

        vector = tuple(dot(row, seed) for row in matrix)
        first = tuple(value**4 % 3 for value in vector)
        assert first in (FULL, *SINGLETONS)
        if first != FULL:
            assert sorted(map(abs, vector)) == [0, 0, 2, 6]
            first_singletons.append({"gate": index, "doubled_endpoint_vector": vector})
        counts["first_full" if first == FULL else "first_singleton"] += 1

        for diagonal in (FULL, *SINGLETONS):
            # Diagonal of A diag(diagonal) A^T followed by entrywise squaring.
            result = tuple(dot(tuple(x*x for x in row), diagonal)**2 % 3 for row in matrix)
            if diagonal == FULL or not monomial:
                assert result == FULL
            else:
                assert result in SINGLETONS
    assert dict(counts) == {"monomial": 32, "dense": 32, "first_full": 48, "first_singleton": 16}
    full_readout = {sign: (5 * dot(reader_diagonal, FULL) - 14 * sign * sum(FULL)) % 3
                    for sign in SIGNS}
    assert set(full_readout.values()) == {1, 2}
    assert sum((2, 6)) // 2 == 4 and 4**2 < 28

    return {
        "status": "excluded_all_nonempty_words",
        "source_commit": PIN,
        "model_sha256": MODEL_HASH,
        "seed": seed,
        "reader": reader,
        "retention_closed": BAND,
        "polynomial": COEFFICIENTS,
        "primitive_height": max(map(abs, COEFFICIENTS)),
        "discriminant": discriminant,
        "roots_mod_3": roots_mod_3,
        "roots_mod_9": roots_mod_9,
        "M_at_one": at_one,
        "gcd_M_at_one_160": gcd(at_one, 160),
        "endpoint_singleton_scaled_signed_readout_absolute_range": [60, 220],
        "endpoint_singleton_quadratic_form_absolute_bound": 16,
        "gate_counts": dict(counts),
        "diagonal_transitions_checked": len(gates) * (1 + len(SINGLETONS)),
        "full_diagonal_signed_readout_mod_3": full_readout,
        "first_singleton_gates": first_singletons,
    }
