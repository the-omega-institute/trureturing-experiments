"""Read the fixed real-34 certificates and replay the residual-torus traces."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import isqrt, prod
from pathlib import Path
import re
from typing import NamedTuple


INDEX_COMMIT = "8f928d32358c99dc30dfecc693fa3170d832c50d"
ADJOINT_COMMIT = "bcb02c32ad89c65447a3ac42673f1b6b0cd25c34"
INDEX_FILE = "ch39-real34-color-singlet-witness.md"
INDEX_SHA256 = "8ec310fdb5a0386e0c13dc50f760901e6b87fb1f8ce9a9477e61aa58ef5004f6"
ADJOINT_FILE = "ch39-real34-adjoint-color-gap.md"
ADJOINT_SHA256 = "df16022538a1bd1b213317e5227af892fff01c16054a288b9f04cd8d4849f578"
COLORS = ((-25, (1, 0)), (0, (-1, 1)), (25, (0, -1)))
# Representation, q, weak weights, sign of the fundamental color weight.
MATTER = (
    ("Q", 1, (1, -1), 1),
    ("L", -3, (1, -1), 0),
    ("u^c", -4, (0,), -1),
    ("d^c", 2, (0,), -1),
    ("e^c", 6, (0,), 0),
)
GENERATORS = ("q", "w", "C1", "C2")
TRIPLES = tuple(combinations_with_replacement(range(len(GENERATORS)), 3))


class Line(NamedTuple):
    representation: str
    fundamental_color_power: int | None
    weight: tuple[int, int, int, int]
    wilson_power: int
    net_index: int


def read_certificate(name, digest):
    raw = Path(__file__).with_name(name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {name}")
    return raw.decode("utf-8")


def wilson_indices(certificate):
    table_row = r"^\| \$([\d,]+)\$ \| \$\((\d+),(\d+)\)\$ \| \$(\d+)\$ \| \$(\d+)\$ \|$"
    indices = {}
    for powers, negative, positive, reported_index, gap in re.findall(
        table_row, certificate, re.MULTILINE
    ):
        negative, positive = int(negative), int(positive)
        net = negative - 518
        if negative + positive != 1036 or net != int(reported_index) or int(gap) <= 0:
            raise ValueError(f"Inconsistent Schur row for |k| in {powers}")
        for power in map(int, powers.split(",")):
            if power in indices:
                raise ValueError(f"Duplicate Schur row for |k|={power}")
            indices[power] = net
    return indices


def matter_lines(indices):
    lines = []
    for name, q, weak_weights, color_sign in MATTER:
        colors = COLORS if color_sign else ((None, (0, 0)),)
        for color_power, (c1, c2) in colors:
            for w in weak_weights:
                electroweak_power, remainder = divmod(q + w, 2)
                if remainder:
                    raise ValueError(f"Noninteger electroweak power for {name}, w={w}")
                power = electroweak_power + color_sign * (color_power or 0)
                weight = (q, w, color_sign * c1, color_sign * c2)
                lines.append(Line(name, color_power, weight, power, indices[abs(power)]))
    return lines


def moments(spectrum):
    linear = [sum(index * weight[i] for weight, index in spectrum) for i in range(4)]
    cubic = {
        ",".join(GENERATORS[i] for i in triple): sum(
            index * prod(weight[i] for i in triple) for weight, index in spectrum
        )
        for triple in TRIPLES
    }
    return {"linear": linear, "cubic": cubic}


def project(weight, generator):
    return sum(charge * coefficient for charge, coefficient in zip(weight, generator))


def direction(spectrum, generator):
    charges = [(project(weight, generator), index) for weight, index in spectrum]
    multiplicities = Counter()
    for charge, index in charges:
        multiplicities[charge] += index
    return {
        "generator": generator,
        "charges": [charge for charge, _ in charges],
        "linear": sum(index * charge for charge, index in charges),
        "cubic": sum(index * charge**3 for charge, index in charges),
        "opposite_weights_paired": all(
            index == multiplicities[-charge] for charge, index in multiplicities.items()
        ),
    }


def color_mixes(weak):
    # Set the q coefficient to one. Vanishing linear trace fixes C2.
    # With s=3+weak, the cubic factors as described in the companion note.
    s = 3 + weak
    x_squared = 10 * s**2 - (weak - 9)**2
    x = isqrt(x_squared)
    if x * x != x_squared:
        raise ArithmeticError(f"No integral root for X^2={x_squared}")
    return [(1, weak, (-5 - 3 * weak - root) // 2, -2 * (1 + weak)) for root in (-x, x)]


def moment_matrix_rank(lines):
    rows = [[Fraction(line.weight[i]) for line in lines] for i in range(4)]
    rows += [
        [Fraction(prod(line.weight[i] for i in triple)) for line in lines]
        for triple in TRIPLES
    ]
    rank = 0
    for column in range(len(lines)):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(rank + 1, len(rows)):
            scale = rows[i][column] / rows[rank][column]
            if scale:
                rows[i] = [left - scale * right for left, right in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def main():
    index_certificate = read_certificate(INDEX_FILE, INDEX_SHA256)
    adjoint_certificate = read_certificate(ADJOINT_FILE, ADJOINT_SHA256)
    adjoint_dimension = int(re.search(r"\*\*(\d+) 个实零模\*\*", adjoint_certificate)[1])
    indices = wilson_indices(index_certificate)
    lines = matter_lines(indices)
    assert set(indices) == {abs(line.wilson_power) for line in lines}
    active = [(line.weight, line.net_index) for line in lines if line.net_index]
    totals = {name: sum(line.net_index for line in lines if line.representation == name)
              for name, *_ in MATTER}
    standard = moments([(line.weight, 1) for line in lines])
    rank = moment_matrix_rank(lines)
    assert len(lines) == 15 and len(active) == 5 and adjoint_dimension == 2
    assert tuple(totals.values()) == (3, 3, 3, 3, 3)
    assert not any(standard["linear"]) and not any(standard["cubic"].values())
    assert rank == 14

    hypercharge = direction(active, (1, 0, 0, 0))
    electromagnetic = direction(active, (1, 3, 0, 0))
    hypercharge_mixes = [direction(active, vector) for vector in color_mixes(0)]
    electromagnetic_mixes = [direction(active, vector) for vector in color_mixes(3)]
    assert hypercharge["linear"] and hypercharge["cubic"]
    assert electromagnetic["linear"] and electromagnetic["cubic"]
    for mixed in hypercharge_mixes + electromagnetic_mixes:
        assert not mixed["linear"] and not mixed["cubic"] and mixed["opposite_weights_paired"]
    assert all(mixed["charges"] != electromagnetic["charges"] for mixed in electromagnetic_mixes)

    plane = ((1, -3, 0, 4), (0, 0, 1, 0))
    plane_weights = [(tuple(project(weight, vector) for vector in plane), index)
                     for weight, index in active]
    assert all(sum(index * prod(weight[i] for i in triple) for weight, index in plane_weights) == 0
               for triple in ((0,), (1,), *combinations_with_replacement(range(2), 3)))

    print(json.dumps({
        "index_certificate": {"commit": INDEX_COMMIT, "path": INDEX_FILE, "sha256": INDEX_SHA256},
        "adjoint_certificate": {
            "commit": ADJOINT_COMMIT, "path": ADJOINT_FILE, "sha256": ADJOINT_SHA256,
            "real_parallel_dimension": adjoint_dimension,
        },
        "generator_order": GENERATORS,
        "wilson_index_by_absolute_power": indices,
        "lines": [line._asdict() for line in lines],
        "net_index_by_representation": totals,
        "virtual_dimension": sum(totals.values()),
        "residual_torus_traces": moments(active),
        "standard_generation_traces": standard,
        "moment_matrix_rank": rank,
        "hypercharge": hypercharge,
        "electromagnetic": electromagnetic,
        "hypercharge_color_mixes": hypercharge_mixes,
        "electromagnetic_color_mixes": electromagnetic_mixes,
        "anomaly_free_plane_basis": plane,
        "anomaly_free_plane_weights": plane_weights,
    }, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
