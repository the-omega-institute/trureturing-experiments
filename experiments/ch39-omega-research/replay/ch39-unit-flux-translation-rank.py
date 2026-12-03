"""Replay the grounded shell and exact magnetic shifts with the Python standard library."""

import ast
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

SOURCES = {
    "ch39-shell-clock-holonomy.py": (
        "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    ),
    "ch39-grounded-free-overlap.json": (
        "c2391d0190a1906d4eb4cbf1a5e62872e6cff580",
        "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
    ),
    "ch39-grounded-overlap-unit-flux.py": (
        "62e30244895b3e3d5a04ec6eebbad3d065386436",
        "f26bae747253822c33ccd47302cf8c29ecc9c5d6f27b5c817b728cc0f73d3f9c",
    ),
}
SIDE = 3
ORDER = SIDE**2
PLANES = {(0, 1), (2, 3)}
AXES = range(4)


def rank(matrix):
    rows = [list(map(Fraction, row)) for row in matrix]
    pivot_row = 0
    for col in range(len(rows[0])):
        pivot = next((r for r in range(pivot_row, len(rows)) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        lead = rows[pivot_row]
        for row in rows[pivot_row + 1:]:
            if row[col]:
                ratio = row[col] / lead[col]
                row[col:] = [a - ratio*b for a, b in zip(row[col:], lead[col:])]
        pivot_row += 1
    return pivot_row


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def shell_check(shell_path, projection):
    source = run_path(str(shell_path))
    sites, edges, _ = source["build"]()
    assert len(set(sites)) == 19 and len(edges) == 270
    live = [i for i, site in enumerate(sites) if site != source["POLE"]]
    grounded = [sites[i] for i in live]
    assert grounded == [tuple(site) for site in projection["grounded_site_order"]]
    laplacian = [
        [sum((i, k) in edges for k in range(len(sites))) if i == j else -int((i, j) in edges)
         for j in live] for i in live
    ]
    rotated = [grounded.index((y, z, x)) for x, y, z in grounded]
    size = len(live)
    cycle_defect = [[int(rotated[j] == i) - int(j == i) for j in range(size)]
                    for i in range(size)]
    assert all(laplacian[rotated[i]][rotated[j]] == laplacian[i][j]
               for i, j in product(range(size), repeat=2))

    windows = projection["retained_ground_to_target_windows"]
    assert set(windows) == {"11", "17", "19"}
    dimensions, lines, norms = {}, [], []
    for level, record in sorted(windows.items()):
        defect = [[entry - int(i == j)*int(level) for j, entry in enumerate(row)]
                  for i, row in enumerate(laplacian)]
        dimensions[level] = size - rank(defect)
        assert dimensions[level] == 3 and size - rank(defect + cycle_defect) == 1
        line = record["fixed_line_vector"]
        norm = dot(line, line)
        assert norm > 0 and norm == record["fixed_line_vector_norm_squared"]
        assert all(dot(row, line) == 0 for row in defect + cycle_defect)
        lines.append(line)
        norms.append(norm)

    assert norms == [6, 6, 90] and all(dot(a, b) == 0 for a, b in combinations(lines, 2))
    projector = [[sum(Fraction(v[i]*v[j], n) for v, n in zip(lines, norms))
                  for j in range(size)] for i in range(size)]
    assert projector == list(map(list, zip(*projector)))
    assert all(dot(row, col) == entry for row, expected in zip(projector, projector)
               for col, entry in zip(zip(*projector), expected))
    projector_rank = rank(projector)
    assert projector_rank == sum(projector[i][i] for i in range(size)) == 3
    return {"full_shell": len(sites), "grounded_shell": size, "eigenspaces": dimensions,
            "active_union": sum(dimensions.values()), "projector_rank": projector_rank,
            "fixed_line_norms_squared": norms}


def flux_functions(path):
    # Reuse only the pure geometry of the pinned interval program.
    tree = ast.parse(path.read_bytes(), filename=str(path))
    names = {"step", "link_power"}
    body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    assert len(body) == len(names) and {node.name for node in body} == names
    functions = {}
    exec(compile(ast.Module(body=body, type_ignores=[]), str(path), "exec"), functions)
    return functions["step"], functions["link_power"]


def compose(left, right):
    """Each column is the row and exponent of its unique nonzero entry."""
    return tuple((left[row][0], (left[row][1] + exponent) % ORDER)
                 for row, exponent in right)


def phase(matrix, exponent):
    return tuple((row, (value + exponent) % ORDER) for row, value in matrix)


def powers(matrix, count):
    current = tuple((i, 0) for i in range(len(matrix)))
    yield current
    for _ in range(count):
        current = compose(matrix, current)
        yield current


def check_pairs(shifts, exponent, generator_order):
    for shift in shifts:
        orbit = tuple(powers(shift, generator_order))
        assert orbit[0] == orbit[-1] and len(set(orbit[:-1])) == generator_order
    for a, b in combinations(AXES, 2):
        expected = exponent if (a, b) in PLANES else 0
        assert compose(shifts[a], shifts[b]) == phase(compose(shifts[b], shifts[a]), expected)


def lattice_shifts(sites, step, link, charge):
    index = {site: i for i, site in enumerate(sites)}
    shifts = []
    for axis in AXES:
        targets = [step(site, axis, -1, SIDE) for site in sites]
        assert set(targets) == set(sites)
        shifts.append(tuple((index[x], charge*link(x, axis, SIDE) % ORDER) for x in targets))
    return shifts


def geometry_check(sites, step, link, shifts):
    counts = {}
    for a, b in combinations(AXES, 2):
        plaquettes = [
            (link(x, a, SIDE) + link(step(x, a, 1, SIDE), b, SIDE)
             - link(step(x, b, 1, SIDE), a, SIDE) - link(x, b, SIDE)) % ORDER for x in sites
        ]
        assert set(plaquettes) == {int((a, b) in PLANES)}
        counts[f"{a+1}{b+1}"] = dict(Counter(plaquettes))

    index = {site: i for i, site in enumerate(sites)}
    windings = []
    for axis, shift in enumerate(shifts):
        cube = list(powers(shift, SIDE))[-1]
        expected = [-SIDE*x[axis+1] if axis % 2 == 0 else SIDE*x[axis-1] for x in sites]
        assert cube == tuple((i, exponent % ORDER) for i, exponent in enumerate(expected))
        windings.append([exponent for _, exponent in cube])
    preserving = [v for v in sites if all(
        tuple(w[index[tuple((a+b) % SIDE for a, b in zip(x, v))]] for x in sites) == tuple(w)
        for w in windings
    )]
    assert preserving == [(0, 0, 0, 0)]
    return {"plaquette_counts_by_exponent": counts,
            "winding_exponents_by_axis": [sorted(set(w)) for w in windings],
            "translations_preserving_all_winding_loops": preserving}


def joint_orbit(sites, shifts):
    seed = {i: 0 for i, site in enumerate(sites) if site[1] == site[3] == 0}

    def act(matrix, vector):
        return {matrix[i][0]: (exponent + matrix[i][1]) % ORDER for i, exponent in vector.items()}

    second = tuple(powers(shifts[1], ORDER))
    fourth = tuple(powers(shifts[3], ORDER))
    states = tuple(product(range(ORDER), repeat=2))
    vectors = {(j, k): act(second[j], act(fourth[k], seed)) for j, k in states}
    assert all(len(v) == SIDE**2 for v in vectors.values())
    for (j, k), vector in vectors.items():
        assert act(shifts[0], vector) == {i: (e+j) % ORDER for i, e in vector.items()}
        assert act(shifts[2], vector) == {i: (e+k) % ORDER for i, e in vector.items()}
        assert act(shifts[1], vector) == vectors[(j+1) % ORDER, k]
        assert act(shifts[3], vector) == vectors[j, (k+1) % ORDER]
    assert len(vectors) == len(sites) == 81
    return len(vectors)


def rational_check(shifts):
    degree = 6

    def root(exponent):
        exponent %= ORDER
        if exponent < degree:
            return ((exponent, 1),)
        return ((exponent-6, -1), (exponent-3, -1))

    def act(matrix, vector, scalar=0):
        output = Counter()
        for (i, power), coefficient in vector.items():
            row, exponent = matrix[i]
            for basis, multiplier in root(power + exponent + scalar):
                output[row, basis] += coefficient*multiplier
        return {key: value for key, value in output.items() if value}

    identity = tuple((i, 0) for i in range(len(shifts[0])))
    columns = tuple(product(range(len(identity)), range(degree)))
    for column in columns:
        vector = {column: 1}
        assert act(identity, vector, ORDER) == vector
        assert act(identity, vector, SIDE) != vector
        for a, b in combinations(AXES, 2):
            exponent = int((a, b) in PLANES)
            assert act(shifts[a], act(shifts[b], vector)) == act(
                shifts[b], act(shifts[a], vector), exponent
            )
    return {"dimension": len(columns), "pair_columns_checked": len(columns)*6}


def order_three_clocks():
    states = tuple(product(range(3), repeat=2))
    index = {state: i for i, state in enumerate(states)}
    return [
        tuple((i, 3*j) for i, (j, _) in enumerate(states)),
        tuple((index[(j+1) % 3, k], 0) for j, k in states),
        tuple((i, 3*k) for i, (_, k) in enumerate(states)),
        tuple((index[j, (k+1) % 3], 0) for j, k in states),
    ]


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    paths = {name: Path(__file__).with_name(name) for name in SOURCES}
    for name, (_, digest) in SOURCES.items():
        if sha256(paths[name].read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned input SHA-256 mismatch: {name}")
    projection = json.loads(paths["ch39-grounded-free-overlap.json"].read_bytes())
    shell = shell_check(paths["ch39-shell-clock-holonomy.py"], projection["shell"])
    step, link = flux_functions(paths["ch39-grounded-overlap-unit-flux.py"])
    sites = tuple(product(range(SIDE), repeat=4))
    shifts = lattice_shifts(sites, step, link, charge=1)
    check_pairs(shifts, exponent=1, generator_order=9)
    geometry = geometry_check(sites, step, link, shifts)
    dimension = joint_orbit(sites, shifts)
    rational = rational_check(shifts)
    clocks = order_three_clocks()
    check_pairs(clocks, exponent=3, generator_order=3)
    check_pairs(lattice_shifts(sites, step, link, charge=3), exponent=3, generator_order=3)
    print(json.dumps({
        "source_pins": {name: {"commit": commit, "sha256": digest}
                        for name, (commit, digest) in SOURCES.items()},
        "shell_dimensions": shell,
        "unit_flux": {"side": SIDE, "k12_k34": [1, 1], **geometry,
                      "complex_coordinate_dimension": dimension, "joint_eigenvalue_pairs": dimension,
                      "shift_orders": [9]*4, "pair_phases_exponents_12_34": [1, 1],
                      "cross_pairs_checked": 4},
        "rational_restriction_of_scalars": rational,
        "order_three": {"clock_dimension": len(clocks[0]), "phase_exponent": 3,
                        "unit_charge_flux_if_uniform_on_same_grid": [3, 3]},
    }, indent=2))


if __name__ == "__main__":
    main()
