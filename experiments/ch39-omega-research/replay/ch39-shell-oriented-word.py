"""Replay the projected shell transfers and the finite zeta comparisons."""
import hashlib
import json
from itertools import combinations, pairwise, product
from math import gcd
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

RADIUS_SQUARED = 867
POLE = (17, 17, 17)
PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
MODEL_PIN = PIN
MODEL = "ch39-arc-relative-determinant.py"
MODEL_INPUTS = {MODEL: "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"}
HEIGHT = 2048
ZERO_COUNT = 1561


def rotate(site):
    x, y, z = site
    return y, z, x


def orbit(site):
    return site, rotate(site), rotate(rotate(site))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def squared_chord(left, right):
    return 2 * (RADIUS_SQUARED - dot(left, right))


def determinant(p, x, y):
    return sum(p[i] * (x[(i + 1) % 3] * y[(i + 2) % 3]
                       - x[(i + 2) % 3] * y[(i + 1) % 3]) for i in range(3))


def primitive_edge(left, right):
    # Components in the basis (1, i sqrt(3)). The divisor includes the d=200 sign.
    a = 51 * (RADIUS_SQUARED + dot(POLE, left) + dot(left, right) + dot(right, POLE))
    b = -determinant(POLE, left, right)
    divisor = gcd(a, b) * (-1 if squared_chord(left, right) == 200 else 1)
    return a // divisor, b // divisor


def multiply(z, t):
    a, b = z
    c, d = t
    return a * c - 3 * b * d, a * d + b * c


def conjugate(z):
    a, b = z
    return a, -b


def primitive(z):
    a, b = z
    divisor = gcd(a, b)
    return a // divisor, b // divisor


def word_signature(sites, row_column_pairs):
    address = {724: 0, 804: 0}
    ray = (1, 0)
    for row, column in row_column_pairs:
        length = squared_chord(sites[row], sites[column])
        assert 0 < length <= 804
        ray = primitive(multiply(ray, primitive_edge(sites[row], sites[column])))
        if length in address:
            address[length] += 1 if row < column else -1
    return ray, tuple(address.values())


def four_hop_paths(sites, inner, plus, minus):
    # Read in propagation order. For a hop j -> i the matrix element is W[i,j].
    paths = [(site,) for site in inner]
    for distance, target in ((804, plus), (724, inner), (724, minus), (804, inner)):
        paths = [(*path, site) for path in paths for site in target
                 if squared_chord(path[-1], site) == distance]
    indices = [tuple(sites.index(site) for site in path) for path in paths]
    assert [(path[0], path[-1]) for path in paths] == [(site, rotate(site)) for site in inner]
    for path in indices:
        entries = [(target, source) for source, target in pairwise(path)]
        assert word_signature(sites, entries) == ((253, -32), (0, 0))
    assert 253**2 + 3 * 32**2 == 259**2
    # One nonzero per supported row and column gives the exact full-shell rank.
    assert len({path[0] for path in indices}) == len({path[-1] for path in indices}) == 3
    return indices


def assert_matrix(left, right):
    assert left.nrows() == right.nrows() and left.ncols() == right.ncols()
    assert all((left[i, j] - right[i, j]).contains(0)
               and (left[i, j] - right[i, j]).rad() < arb("1e-45")
               for i, j in product(range(left.nrows()), range(left.ncols())))


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def decimal_bounds(value, places=9):
    scaled = (10 ** places) * value
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def main():
    source = Path(__file__).with_name(MODEL).read_bytes()
    digest = hashlib.sha256(source).hexdigest()
    if digest != MODEL_INPUTS[MODEL]:
        raise ValueError("The source differs from the pinned shell matrix.")
    native = {"__name__": "pinned_shell"}
    exec(compile(source, "ch39-arc-relative-determinant.py", "exec"), native)
    ctx.prec = 224

    op = orbit((1, 5, 29))
    om = orbit((1, 29, 5))
    inner = orbit((13, 13, 23))
    outer = set(op + om)
    points = {p for p in product(range(30), repeat=3) if dot(p, p) == RADIUS_SQUARED}
    sites = sorted(outer) + sorted(inner) + sorted(points - outer - set(inner))
    assert len(sites) == 19 and sites == native["sites"]
    assert sites[14] == POLE
    assert sum(rotate(p) == p for p in sites) == 1
    edges = [(i, j, squared_chord(a, b))
             for (i, a), (j, b) in combinations(enumerate(sites), 2)
             if squared_chord(a, b) <= 804]
    assert len(edges) == 135
    assert edges == [(i, j, d) for i, j, d, _ in native["edges"]]
    clock_degree = [0] * len(sites)
    for i, j, d in edges:
        if d in (724, 804):
            clock_degree[i] += 1
            clock_degree[j] += 1
    assert {p for p, degree in zip(sites, clock_degree) if degree == 4} == set(inner)
    assert all(0 < squared_chord(POLE, p) <= 804 for p in sites if p != POLE)
    assert all(squared_chord(POLE, p) not in (724, 804) for p in sites if p != POLE)

    w = acb(0, arb(3).sqrt())
    for i, j, _, pinned_amp in native["edges"]:
        a, b = primitive_edge(sites[i], sites[j])
        phase = (a + b * w) / arb(a * a + 3 * b * b).sqrt()
        assert phase.overlaps(pinned_amp)

    expected = (
        (op, ((0, 244, (228, -1)), (1, 724, (30, 1)), (2, 804, (69, -2)))),
        (om, ((0, 724, (30, -1)), (1, 244, (228, 1)), (2, 804, (69, 2)))),
    )
    for arm, rows in expected:
        for i, a in enumerate(arm):
            for offset, d, numerator in rows:
                b = inner[(i + offset) % 3]
                assert squared_chord(a, b) == d and primitive_edge(a, b) == numerator
    numerator_plus = primitive(multiply((30, 1), conjugate((69, -2))))
    numerator_minus = primitive(multiply((30, -1), conjugate((69, 2))))
    assert numerator_plus == (16, 1) and numerator_minus == (16, -1)
    paths = four_hop_paths(sites, inner, op, om)
    zeta = (16 + w) / arb(259).sqrt()
    c = acb_mat([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    ident = c ** 3
    assert ident == acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert trace(c).is_zero() and trace(c ** 2).is_zero()
    zeta_cubic_trace = 7904 / (259 * arb(259).sqrt())
    assert all(primitive_edge(p, rotate(p)) == (-99, -1) for p in inner)
    b = (-99 + w) / arb(9804).sqrt()
    omega = (-1 + w) / 2
    eigenbasis = acb_mat([[omega ** (-i * j) / arb(3).sqrt()
                          for j in range(3)] for i in range(3)])
    clock = acb_mat([[omega ** i if i == j else 0
                      for j in range(3)] for i in range(3)])
    assert_matrix(c * eigenbasis, eigenbasis * clock)

    # This based loop is the published THIRD word. It uses native row order.
    path = ([14] + [4, 13, 12, 16, 14] * 3 + [4, 13, 12, 16, 2, 14] * 3
            + [4] + [6, 7, 8] * 7 + [2, 14, 4, 6, 7, 8, 2, 14, 3, 17, 16, 2, 14]
            + [3, 8, 2, 14] * 2 + [0, 10, 15, 14])
    assert len(path) == 81 and path[0] == path[-1] == 14
    ray, address = word_signature(sites, pairwise(path))
    propagation_ray, propagation_address = word_signature(sites, pairwise(reversed(path)))
    assert ray == (-1, 1) and propagation_ray == (-1, -1)
    assert address == propagation_address == (0, 0)

    zeros = acb.zeta_zeros(1, ZERO_COUNT + 1)
    assert arb(HEIGHT).zeta_nzeros() == ZERO_COUNT
    assert zeros[-2].imag < HEIGHT < zeros[-1].imag
    assert all(z.real == arb(1) / 2 for z in zeros)
    assert 0 < zeros[0].imag and all(a.imag < b.imag for a, b in pairwise(zeros))
    alpha = native["theta"](724) - native["theta"](804)
    log_prime = arb(19).log()
    sums = {key: acb(0) for key in ("shell", "prime_1", "prime_3")}
    for zero in zeros[:-1]:
        gamma = zero.imag
        sums["shell"] += acb(0, 3 * alpha * gamma).exp()
        prime = acb(0, -log_prime * gamma).exp()
        sums["prime_1"] += prime
        sums["prime_3"] += prime ** 3

    for index in (1, 35, ZERO_COUNT):
        phases = native["phases"](zeros[index - 1].imag)
        s = phases[724] * phases[804].conjugate()
        matrix = native["matrix"](0, phases)
        p = [sites.index(site) for site in inner]
        inner_hop = acb_mat([[-matrix[i, j] if i != j else 0 for j in p] for i in p])
        assert_matrix(inner_hop, c * b + (c ** 2) * b.conjugate())
        eigenvalues = (-198, 96, 102)
        diagonal = acb_mat([[eigenvalues[i] / arb(9804).sqrt() if i == j else 0
                            for j in range(3)] for i in range(3)])
        assert_matrix(inner_hop * eigenbasis, eigenbasis * diagonal)
        arms = []
        for orbit_sites in (op, om):
            transfers = []
            for d in (724, 804):
                transfers.append(acb_mat([[-matrix[sites.index(a), sites.index(b)]
                                           if squared_chord(a, b) == d else 0
                                           for b in inner] for a in orbit_sites]))
            w724, w804 = transfers
            arms.append(w804.conjugate().transpose() * w724)
        assert_matrix(arms[0], c * (s * zeta))
        assert_matrix(arms[1], (c ** 2) * (s * zeta.conjugate()))
        assert_matrix((arms[1] * arms[0].conjugate().transpose()) * zeta ** 2, c)
        both = arms[0] + arms[1]
        assert trace(both).contains(0)
        assert ((trace(both ** 2) / 3) - 2 * s ** 2).contains(0)
        assert ((trace(both ** 3) / 3) - zeta_cubic_trace * s ** 3).contains(0)

    scale = arb(2) / HEIGHT
    marked = {
        "shell_single_arm_cubic_real": scale * sums["shell"].real,
        "shell_both_arms_cubic_real": scale * zeta_cubic_trace * sums["shell"].real,
        "magnetic_flux_1_cubic_real": scale * (-3 * arb.pi() / 2).exp() * sums["prime_3"].real,
        "magnetic_flux_3_cubic_real": scale * (-arb.pi() / 2).exp() * sums["prime_1"].real,
    }
    bounds = {key: decimal_bounds(value) for key, value in marked.items()}
    assert bounds == {
        "shell_single_arm_cubic_real": [1398004, 1398005],
        "shell_both_arms_cubic_real": [2650976, 2650977],
        "magnetic_flux_1_cubic_real": [-210402, -210401],
        "magnetic_flux_3_cubic_real": [-44603707, -44603706],
    }
    for key, (lower, upper) in bounds.items():
        assert arb(lower) < 10**9 * marked[key] < arb(upper)
    print(json.dumps({
        "source_pin": PIN,
        "native_source_sha256": digest,
        "site_count": len(sites),
        "edge_count": len(edges),
        "coordinate_cycle_eigenvalue_multiplicities": [7, 6, 6],
        "inner_sites": inner,
        "two_arm_phase_ray": numerator_plus,
        "four_hop_word": {
            "chronological_paths_in_pinned_site_order_zero_based": paths,
            "chronological_squared_chords": [804, 724, 724, 804],
            "phase_ray": [253, -32],
            "phase_normalizer": 259,
            "clock_address": [0, 0],
            "full_shell_rank": len(paths),
        },
        "pole_neighbors": len(sites) - 1,
        "inner_200_hop_eigenvalues_in_units_of_1_over_sqrt_9804": [-198, 96, 102],
        "pole_closed_word": {
            "steps": len(path) - 1,
            "row_order_phase_ray": ray,
            "listed_propagation_order_phase_ray": propagation_ray,
            "clock_address": address,
            "full_shell_rank": 1,
        },
        "zeta_height": HEIGHT,
        "positive_zeros": ZERO_COUNT,
        "marked_cubic_sums_units": "1e-9",
        "marked_cubic_sums_bounds": bounds,
    }, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
