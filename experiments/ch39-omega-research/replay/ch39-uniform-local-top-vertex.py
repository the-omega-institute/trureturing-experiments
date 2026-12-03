"""Certify the site amplitudes of the pinned charge-one light band on the two-clock torus."""
import itertools
import json

from flint import acb, acb_mat, arb, ctx

PIN = "3837bd7401d3c9c4262b35a31ae67034f001dae8"
R = 867
POLE = (17, 17, 17)
CLOCKS = (724, 804)
GRID = 32
PRECISION = 128
SCALE = 10**6


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def determinant(x, y, z):
    return sum(x[i] * (y[j] * z[k] - y[k] * z[j])
               for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def rotate(x):
    return (x[1], x[2], x[0])


def adjoint(matrix):
    return matrix.conjugate().transpose()


def graph():
    marked = (sorted(set(itertools.permutations((1, 5, 29))))
              + sorted(set(itertools.permutations((13, 13, 23)))))
    sites = marked + [x for x in itertools.product(range(30), repeat=3)
                      if dot(x, x) == R and x not in marked]
    assert len(sites) == 19
    rotation = [sites.index(rotate(x)) for x in sites]
    anchor = min(x for x in sites if x != POLE)
    tuned = {anchor, rotate(anchor), rotate(rotate(anchor))}
    assert anchor == (1, 5, 29) and len(tuned) == 3

    base = acb_mat(19, 19)
    links = {d: acb_mat(19, 19) for d in CLOCKS}
    clock_edges = {d: [] for d in CLOCKS}
    directed = {}
    sqrt_r = arb(R).sqrt()
    for i, j in itertools.combinations(range(19), 2):
        x, y = sites[i], sites[j]
        d = 2 * (R - dot(x, y))
        if d > 804:
            continue
        spoke = POLE in (x, y)
        softened = spoke and (x in tuned or y in tuned)
        if spoke:
            assert d not in CLOCKS
            real, imag, sign = 1, 0, 1
        else:
            real = R * (R + dot(POLE, x) + dot(x, y) + dot(y, POLE))
            imag = -determinant(POLE, x, y)
            sign = -1 if d == 200 else 1
        clock = d if d in CLOCKS else 0
        directed[i, j] = (real, imag, sign, clock, softened)
        directed[j, i] = (real, -imag, sign, -clock, softened)

        z = acb(real, sqrt_r * imag)
        length = abs(z)
        assert length > 0
        entry = -sign * z / length
        base[i, i] += 1
        base[j, j] += 1
        if clock:
            links[clock][i, j] = entry
            clock_edges[clock].append((i, j))
        else:
            base[i, j], base[j, i] = entry, entry.conjugate()

    assert len(directed) == 2 * 135
    assert sum(value[-1] for value in directed.values()) == 2 * 3
    # The signed integer clock label also tests preservation of its orientation.
    assert all(directed[rotation[i], rotation[j]] == value
               for (i, j), value in directed.items())
    for edges in clock_edges.values():
        sources, targets = zip(*edges)
        assert len(edges) == len(set(sources)) == 6
        assert len(set(targets)) == 3 and all(targets.count(j) == 2 for j in targets)
        assert set(sources).isdisjoint(targets)
    return sites, rotation, base, [links[d] for d in CLOCKS]


def character_bases(rotation):
    omega = acb(-1, arb(3).sqrt()) / 2
    sqrt_three = arb(3).sqrt()
    for k in range(3):
        columns = []
        for i, j in enumerate(rotation):
            orbit = (i, j, rotation[j])
            if i != min(orbit):
                continue
            column = [acb(0) for _ in rotation]
            if i == j:
                if k:
                    continue
                column[i] = acb(1)
            else:
                assert len(set(orbit)) == 3 and rotation[orbit[-1]] == i
                for a, row in enumerate(orbit):
                    column[row] = omega**(-k*a) / sqrt_three
            columns.append(column)
        yield acb_mat(columns).transpose()


def clock_terms(matrix, roots):
    terms = [matrix * z for z in roots]
    return [term + adjoint(term) for term in terms]


def ground(matrix, basis):
    levels, vectors = matrix.eig(right=True, algorithm="rump")
    assert all(level.imag.contains(0) for level in levels)
    order = sorted(range(len(levels)), key=lambda j: levels[j].real.mid())
    first, second = (levels[j].real for j in order[:2])
    assert all(first < levels[j].real for j in order[1:])
    assert all(second <= levels[j].real for j in order[2:])

    v = acb_mat([[vectors[i, order[0]]] for i in range(basis.ncols())])
    squared_norm = sum(abs(v[i, 0])**2 for i in range(v.nrows()))
    assert squared_norm > 0
    lifted = basis * v
    probabilities = [abs(lifted[i, 0])**2 / squared_norm for i in range(basis.nrows())]
    return first, second, probabilities


def lower_tick(ball):
    return int((ball * SCALE).lower().floor().unique_fmpz())


def upper_tick(ball):
    return int((ball * SCALE).upper().ceil().unique_fmpz())


def verify():
    ctx.prec = PRECISION
    sites, rotation, base, links = graph()
    bases = list(character_bases(rotation))
    dimensions = [basis.ncols() for basis in bases]
    assert dimensions == [7, 6, 6]

    delta_max = arb(3) / 10**8
    zero_height_delta = (arb(23)/25 * arb(2)**-20) / (30 + arb(1)/4 + arb(2)/15)
    assert 0 < zero_height_delta < delta_max

    # Each adjacent angular half-cell is pi/GRID wide. The three spoke
    # rank-one terms have norm 2 each.
    radius = 4 * arb(2).sqrt() * (arb.pi() / (2*GRID)).sin() + 6 * delta_max
    roots = [acb(0, 2*arb.pi()*j/GRID).exp() for j in range(GRID)]
    sectors = []
    for basis in bases:
        left = adjoint(basis)
        a, b = [clock_terms(left * link * basis, roots) for link in links]
        sectors.append((basis, left * base * basis, a, b))

    center_bound = uniform_bound = arb(0)
    below_gap = above_gap = arb(9)
    for i, j in itertools.product(range(GRID), repeat=2):
        site_probabilities = [arb(0) for _ in sites]
        sector_drift = arb(0)
        for basis, fixed, a, b in sectors:
            first, second, probabilities = ground(fixed + a[i] + b[j], basis)
            assert first + radius < 9 < second - radius, (i, j, first, second)
            below_gap = min(below_gap, (9 - first - radius).lower())
            above_gap = min(above_gap, (second - radius - 9).lower())
            # Project the perturbed ground equation onto the center's excited space.
            drift = radius / (second - first - radius)
            assert drift < 1
            sector_drift = max(sector_drift, drift.upper())
            site_probabilities = [p + q for p, q in zip(site_probabilities, probabilities)]

        center = max(p.sqrt().upper() for p in site_probabilities)
        center_bound = max(center_bound, center)
        uniform_bound = max(uniform_bound, (center + sector_drift).upper())

    cap = arb(747488) / SCALE
    assert uniform_bound < cap < arb(85) / 100 < arb("0.862106278470")
    return {
        "pinned_model_commit": PIN,
        "charge": 1,
        "sites": len(sites),
        "edges": 135,
        "soft_spokes": 3,
        "character_dimensions": dimensions,
        "phase_cells_per_circle": GRID,
        "phase_cells_verified": GRID**2,
        "arb_precision_bits": PRECISION,
        "weakening_closed_upper": "0.00000003",
        "light_rank": len(sectors),
        "cutoff": 9,
        "tick_denominator": SCALE,
        "cell_operator_change_upper_tick": upper_tick(radius),
        "light_band_distance_below_cut_lower_tick": lower_tick(below_gap),
        "heavy_band_distance_above_cut_lower_tick": lower_tick(above_gap),
        "center_coordinate_norm_upper_tick": upper_tick(center_bound),
        "uniform_coordinate_norm_upper_tick": upper_tick(uniform_bound),
        "overlap_strict_upper": "0.747488",
        "named_reference_top_interval": ["0.862106278470", "0.862106278474"],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the certificate assertions.")
    print(json.dumps(verify(), indent=2))
