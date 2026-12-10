"""Exact integer-frequency instrument with a finite receiver and reference."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path


SOURCES = {
    "active": (
        "radiation-four-standing-active-cook-squeeze",
        "0e91486eafa1dbf5d39dfcd0bb38eed9a9e89b7cc8c6726468a0cd8fbc099e3f",
    ),
    "random": (
        "radiation-cook-random-duration-state",
        "5597dcc97d6cea19c142322450ce7e8335c1b5173ad2e64f676b1284ee680336",
    ),
}


def check_sources():
    parser = argparse.ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    for name, (directory, _) in SOURCES.items():
        parser.add_argument("--" + name, type=Path, default=siblings / directory / "README.md")
    args = parser.parse_args()
    for name, (_, expected) in SOURCES.items():
        source = getattr(args, name)
        actual = sha256(source.read_bytes()).hexdigest()
        assert actual == expected, f"{source}: SHA-256 {actual}, expected {expected}"


def blank(size):
    return [[Q(0) for _ in range(size)] for _ in range(size)]


def instrument(code_input, levels):
    # The two low code words occupy an exactly degenerate frequency zero.
    # Each high code word is the normalized constant vector in its own bin
    # of 'levels' distinct frequencies, with disjoint frequency ranges.
    # Use square levels so its embedding coefficients are rational.
    amplitudes = isqrt(levels)
    assert amplitudes**2 == levels
    embedding = [(0, 0, 0, Q(1)), (1, 0, 0, Q(1))]
    for code in (2, 3):
        for index in range(levels):
            frequency = 1 + (code - 2) * levels + index
            embedding.append((code, code - 1, frequency, Q(1, amplitudes)))

    # Reference dimension two, with tensor basis (code state, reference).
    # Output includes the 2x2 coherent low system block and two flags.
    # Each has reference dimension two. Unused success blocks have zero mass.
    output = blank(8)
    for row_index, (row_code, row_bin, row_freq, row_scale) in enumerate(embedding):
        for column_index, (column_code, column_bin, column_freq, column_scale) in enumerate(embedding):
            if row_freq != column_freq or row_bin != column_bin:
                continue
            for ref_row in (0, 1):
                for ref_col in (0, 1):
                    entry = row_scale * column_scale * code_input[2 * row_code + ref_row][2 * column_code + ref_col]
                    if row_bin == 0:
                        output[2 * row_code + ref_row][2 * column_code + ref_col] += entry
                    elif row_index == column_index:
                        flag_base = 4 + 2 * (row_bin - 1)
                        output[flag_base + ref_row][flag_base + ref_col] += entry
    return output


def contract(code_input):
    output = blank(8)
    for row in range(4):
        for column in range(4):
            output[row][column] = code_input[row][column]
    for code in (2, 3):
        for ref_row in (0, 1):
            for ref_col in (0, 1):
                output[2 * code + ref_row][2 * code + ref_col] = (
                    code_input[2 * code + ref_row][2 * code + ref_col]
                )
    return output


def density(amplitudes):
    amplitudes = tuple(map(Q, amplitudes))
    norm = sum(value**2 for value in amplitudes)
    return [[left * right / norm for right in amplitudes] for left in amplitudes]


def trace(matrix):
    return sum(row[index] for index, row in enumerate(matrix))


def verify():
    fixtures = (
        # A Bell-type coherent lower input and reference.
        density([1, 0, 0, 1, 0, 0, 0, 0]),
        # The upper pair is entangled with the reference before measurement.
        density([0, 0, 0, 0, 1, 0, 0, 1]),
        density([0, 0, 0, 0, 1, 0, 0, 0]),
        density([0, 0, 0, 0, 0, 0, 1, 0]),
        # Mixed support and nontrivial within-reference flag coherence.
        density([Q(1), Q(-2), Q(3), Q(1), Q(4), Q(2), Q(-2), Q(3)]),
    )
    checks = 0
    for levels in (1, 4, 16, 64):
        for state in fixtures:
            output = instrument(state, levels)
            assert output == contract(state)
            assert trace(output) == 1
            checks += 1
        # All joint matrix units, including non-Hermitian off-diagonal ones.
        for row in range(8):
            for column in range(8):
                unit = blank(8)
                unit[row][column] = Q(1)
                assert instrument(unit, levels) == contract(unit)
                checks += 1
    lower, upper = map(contract, fixtures[:2])
    assert lower[0][3] == Q(1, 2) and lower[3][0] == Q(1, 2)
    assert upper[4][4] == Q(1, 2) and upper[7][7] == Q(1, 2)
    assert upper[4][7] == upper[7][4] == 0
    left, right = map(contract, fixtures[2:4])
    assert sum(abs(left[i][i] - right[i][i]) for i in range(8)) == 2
    # Forgetting the high-bin identity merges both outputs into the same flag.
    assert left[4][4] + left[6][6] == right[4][4] + right[6][6] == 1
    return checks


if __name__ == "__main__":
    check_sources()
    print(f"{verify()} exact joint state and matrix-unit instrument checks passed")
    print("Lower entangled coherence retained; upper reference flags distinguish both bins")
