"""Replay the native 19-site orbit algebra and certify the unprojected Krylov ranks."""

from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


MODEL_PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
MODEL_INPUTS = {
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"
}
ORBIT_REPRESENTATIVES = (
    (1, 5, 29), (1, 29, 5), (13, 13, 23), (7, 17, 23),
    (7, 23, 17), (11, 11, 25), (17, 17, 17),
)
OUTER_PLUS, OUTER_MINUS, INNER, F, G, B, POLE = range(len(ORBIT_REPRESENTATIVES))
MARKED = (724, 804)
KRYLOV_BOUNDS = {
    0: ((3, 4, 63), (2, 3, 28), (1, 2, 28)),
    1: ((4, 5, 63), (2, 3, 30), (4, 5, 29)),
    35: ((1, 2, 63), (2, 3, 30), (7, 8, 29)),
    1561: ((2, 3, 63), (2, 3, 31), (1, 2, 31)),
}


def rotate(site):
    x, y, z = site
    return y, z, x


def load_native():
    filename, digest = next(iter(MODEL_INPUTS.items()))
    data = Path(__file__).with_name(filename).read_bytes()
    assert sha256(data).hexdigest() == digest
    native = {"__name__": "pinned_shell"}
    exec(compile(data, filename, "exec"), native)
    ctx.prec = 384
    return native


def shell_geometry(native):
    sites = native["sites"]
    orbit_indices = [
        tuple(sites.index(site) for site in dict.fromkeys((rep, rotate(rep), rotate(rotate(rep)))))
        for rep in ORBIT_REPRESENTATIVES
    ]
    cycle = [sites.index(rotate(site)) for site in sites]
    flattened = [i for orbit in orbit_indices for i in orbit]
    assert sorted(flattened) == list(range(19))
    assert len(sites) == 19 and native["R"] == 867
    assert all(cycle[cycle[cycle[i]]] == i for i in range(len(sites)))

    # An entry records the chord, the primitive ray in (1, i sqrt(3)),
    # and the signed marked exponent. The exact reverse ray is its conjugate.
    entries = {}
    pole = ORBIT_REPRESENTATIVES[POLE]
    radius = native["R"]
    for i, j, chord, source_amp in native["edges"]:
        x, y = sites[i], sites[j]
        dot = native["dot"]
        assert chord == 2 * (radius - dot(x, y))
        a = 51 * (radius + dot(pole, x) + dot(x, y) + dot(y, pole))
        b = -native["det"](pole, x, y)
        divisor = gcd(a, b) * (-1 if chord == 200 else 1)
        a, b = a // divisor, b // divisor
        norm = a * a + 3 * b * b
        amp = acb(a, arb(3).sqrt() * b) / arb(norm).sqrt()
        assert amp.overlaps(source_amp)
        exponent = int(chord in MARKED)
        entries[i, j] = (chord, a, b, exponent)
        entries[j, i] = (chord, a, -b, -exponent)
    assert len(entries) == 270
    assert all(entries.get((i, j)) == entries.get((cycle[i], cycle[j]))
               for i, j in product(range(len(sites)), repeat=2))
    unmarked_matrix = native["matrix"](0, {})
    diagonal = []
    for orbit in orbit_indices:
        i = orbit[0]
        total = sum(sites[i])
        degree = sum((i, j) in entries for j in range(len(sites)))
        diagonal_7 = 7 * (20000 * (total - 35) * (total - 49)**2 - 6 + degree) - 2 * (total - 35)
        for j in orbit:
            assert sum(sites[j]) == total
            assert sum((j, k) in entries for k in range(len(sites))) == degree
            assert (7 * unmarked_matrix[j, j] - diagonal_7).contains(0)
        diagonal.append(diagonal_7)
    assert diagonal[INNER] == 56
    marked_degree = [0] * len(sites)
    for (i, _), entry in entries.items():
        if entry[-1]:
            marked_degree[i] += 1
    assert [i for i, degree in enumerate(marked_degree) if degree == 4] == list(orbit_indices[INNER])
    return orbit_indices, entries, diagonal


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - 3 * b * d, a * d + b * c


def verify_block_witnesses(orbit_indices, entries):
    def first_row(row, column):
        return [entries.get((orbit_indices[row][0], j)) for j in orbit_indices[column]]

    arms = (
        (OUTER_PLUS, [(244, 228, -1, 0), (724, 30, 1, 1), (804, 69, -2, 1)], (1, 2), 1),
        (OUTER_MINUS, [(724, 30, -1, 1), (244, 228, 1, 0), (804, 69, 2, 1)], (0, 2), -1),
    )
    for arm, expected, (incoming, outgoing), step in arms:
        row = first_row(arm, INNER)
        assert row == expected
        assert (outgoing - incoming) % 3 == step % 3
        _, a, b, _ = row[incoming]
        _, c, d, _ = row[outgoing]
        assert multiply((a, b), (c, -d)) == (129 * 16, 129 * step)
        assert (a*a + 3*b*b) * (c*c + 3*d*d) == 129**2 * 259

    inner_row = first_row(INNER, INNER)
    assert inner_row == [None, (200, -99, -1, 0), (200, -99, 1, 0)]
    assert (-99)**2 + 3 == 9804
    inner_numerators = [2 * -99]
    for character_sign in (-1, 1):
        real, _ = multiply((-99, -1), (-1, character_sign))
        inner_numerators.append(real)
    assert inner_numerators == [-198, 96, 102]
    assert len(set(inner_numerators)) == 3

    # This block proves injective leakage for all holonomies. The two
    # nontrivial Fourier eigenvalues are 1-66/sqrt(4764) and 1-72/sqrt(4764).
    assert first_row(INNER, B) == [(12, 1, 0, 0), (292, 69, 1, 0), (292, 69, -1, 0)]
    norm = 69**2 + 3
    assert norm == 4764
    offsets = [multiply((69, 1), (-1, sign))[0] for sign in (-1, 1)]
    assert offsets == [-66, -72]
    assert 66**2 < norm < 72**2

    rows = {"inner_to_11_11_25": first_row(INNER, B)}
    for arm in (OUTER_PLUS, OUTER_MINUS):
        row = first_row(arm, B)
        single = [edge for edge in row if edge is not None]
        assert len(single) == 1 and single[0][-1] == 0
        rows[f"outer_{arm}_to_11_11_25"] = row
    for orbit in (F, G):
        row = first_row(OUTER_PLUS, orbit)
        pair = [edge for edge in row if edge is not None]
        assert len(pair) == 2
        (_, a, b, s), (_, c, d, t) = pair
        assert s == t == 0
        dot = a * c + 3 * b * d
        assert dot > 0 and 4 * dot**2 > (a*a + 3*b*b) * (c*c + 3*d*d)
        rows[f"outer_plus_to_{orbit}"] = row
    assert first_row(INNER, POLE) == [(68, 1, 0, 0)]
    rows["inner_to_pole"] = first_row(INNER, POLE)

    # Invertible links connect all six triple orbits to the inner triple.
    links = [(INNER, B), (B, OUTER_PLUS), (B, OUTER_MINUS), (OUTER_PLUS, F), (OUTER_PLUS, G)]
    reached = {INNER}
    for left, right in links:
        assert left in reached and right not in reached
        reached.add(right)
    assert reached == set(range(POLE))
    return rows, inner_numerators


def certify_krylov(native, orbit_indices):
    omega = acb(-1, arb(3).sqrt()) / 2
    inner = orbit_indices[INNER]
    for index, bounds in KRYLOV_BOUNDS.items():
        phases = {}
        if index:
            zero = acb.zeta_zero(index)
            assert zero.real == arb(1) / 2 and zero.imag > 0
            phases = native["phases"](zero.imag)
        matrix = native["matrix"](0, phases)
        for character, (lower, upper, exponent) in enumerate(bounds):
            orbits = orbit_indices if character == 0 else orbit_indices[:POLE]
            vector = acb_mat(19, 1)
            for k, site in enumerate(inner):
                vector[site, 0] = omega**(-character * k)
            columns = []
            for _ in orbits:
                columns.append(vector)
                vector = matrix * vector
            minor = acb_mat([[vector[orbit[0], 0] for vector in columns] for orbit in orbits])
            magnitude = abs(minor.det())
            assert arb(lower * 10**exponent) < magnitude < arb(upper * 10**exponent)
    return KRYLOV_BOUNDS


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    native = load_native()
    orbit_indices, entries, diagonal = shell_geometry(native)
    rows, inner_numerators = verify_block_witnesses(orbit_indices, entries)
    multiplicities = [len(orbit_indices), len(orbit_indices) - 1, len(orbit_indices) - 1]
    ranks = sorted({sum(d for d, keep in zip(multiplicities, selection) if keep)
                    for selection in product((False, True), repeat=3)})
    print(json.dumps({
        "source_pin": MODEL_PIN,
        "source_sha256": MODEL_INPUTS,
        "energy": 0,
        "orbit_representatives": ORBIT_REPRESENTATIVES,
        "native_orbit_indices": orbit_indices,
        "orbit_diagonals_times_7": diagonal,
        "site_count": sum(multiplicities),
        "edge_count": len(entries) // 2,
        "marked_squared_chords": MARKED,
        "inner_hopping_eigenvalue_numerators_over_sqrt_9804": inner_numerators,
        "unmarked_link_first_rows": rows,
        "inner_leakage_rank": len(orbit_indices[INNER]),
        "common_invariant_ranks": ranks,
        "orbit_hopping_algebra_block_sizes": multiplicities,
        "orbit_hopping_algebra_complex_dimension": sum(d*d for d in multiplicities),
        "commutant_complex_dimension": len(multiplicities),
        "inner_orbit_projector_hopping_cyclic_hull_rank": sum(multiplicities),
        "unprojected_krylov_det_abs_open_bounds_by_character": certify_krylov(native, orbit_indices),
        "bounds_format": "[lower mantissa, upper mantissa, common decimal exponent]; index 0 is zero height",
    }, indent=2))


if __name__ == "__main__":
    main()
