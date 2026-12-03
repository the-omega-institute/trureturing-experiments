"""Replay the grounded pole-star transport using integer and rational arithmetic."""

from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path
import sys

FREE = "ch39-grounded-free-overlap.json"
FLUX = "ch39-grounded-overlap-unit-flux.json"
PINS = {
    FREE: (
        "c2391d0190a1906d4eb4cbf1a5e62872e6cff580",
        "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024",
    ),
    FLUX: (
        "62e30244895b3e3d5a04ec6eebbad3d065386436",
        "e16e5e0c1948ac21ffc0176441ca296d5832e2ec83e088e571c0cdb6e46463d2",
    ),
}
POLE = (17, 17, 17)


@dataclass(frozen=True, slots=True)
class Quaternion:
    a: int
    b: int
    c: int
    d: int
    den: int = 1

    @classmethod
    def reduced(cls, a, b, c, d, den):
        scale = gcd(a, b, c, d, den)
        return cls(a // scale, b // scale, c // scale, d // scale, den // scale)

    def __mul__(self, other):
        a, b, c, d = self.a, self.b, self.c, self.d
        e, f, g, h = other.a, other.b, other.c, other.d
        return self.reduced(
            a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e,
            self.den * other.den,
        )

    def adjoint(self):
        return Quaternion(self.a, -self.b, -self.c, -self.d, self.den)

    def components(self):
        return tuple(Fraction(n, self.den) for n in (self.a, self.b, self.c, self.d))


ONE = Quaternion(1, 0, 0, 0)


def chart(v, scale):
    """Rational stereographic parametrization of the unit 3-sphere."""
    a, b, c = v
    norm2 = a*a + b*b + c*c
    return Quaternion.reduced(
        scale*scale - norm2, 2*scale*a, 2*scale*b, 2*scale*c, scale*scale + norm2,
    )


def distance2(s, t):
    return sum((a - b)**2 for a, b in zip(s, t))


def pinned(folder, name):
    payload = (folder / name).read_bytes()
    if sha256(payload).hexdigest() != PINS[name][1]:
        raise ValueError(f"Pinned SHA-256 mismatch for {name}")
    return json.loads(payload)


def arithmetic_projector(data):
    shell = data["shell"]
    sites = [tuple(site) for site in shell["grounded_site_order"]]
    sphere = {
        (a, b, c) for a, b, c in product(range(30), repeat=3) if a*a + b*b + c*c == 867
    }
    assert len(sites) == 18 and len(sphere) == 19 and set(sites) == sphere - {POLE}
    distances = [distance2(POLE, s) for s in sites]
    assert len([d for d in distances if 0 < d <= 804]) == 18
    pairs = [pair for pair in combinations(sphere, 2) if distance2(*pair) <= 804]
    assert len(pairs) == 135

    hits = shell["retained_ground_to_target_windows"]
    levels = (11, 17, 19)
    assert set(hits) == {str(level) for level in levels}
    vectors = [tuple(hits[str(level)]["fixed_line_vector"]) for level in levels]
    norms = [sum(value**2 for value in u) for u in vectors]
    assert norms == [6, 6, 90]
    assert all(sum(a*b for a, b in zip(u, v)) == 0 for u, v in combinations(vectors, 2))
    for level, u in zip(levels, vectors):
        assert len(u) == len(sites)
        for i, s in enumerate(sites):
            neighbors = {t for t in sphere if 0 < distance2(s, t) <= 804}
            assert len(neighbors)*u[i] - sum(u[j] for j, t in enumerate(sites) if t in neighbors) == level*u[i]
            assert u[i] == u[sites.index((s[1], s[2], s[0]))]
    matrix = tuple(
        tuple(sum(Fraction(u[i]*u[j], n) for u, n in zip(vectors, norms)) for j in range(len(sites)))
        for i in range(len(sites))
    )
    assert all(value for row in matrix for value in row)
    indices = range(len(sites))
    for i, j in product(indices, repeat=2):
        assert sum(matrix[i][k]*matrix[k][j] for k in indices) == matrix[i][j] == matrix[j][i]
    assert sum(matrix[i][i] for i in range(len(sites))) == 3
    return sites, distances, matrix


def step(x, mu, side):
    return tuple((value + int(k == mu)) % side for k, value in enumerate(x))


def flux_power(x, mu, side):
    if mu % 2 == 0:
        return -x[mu + 1]
    return side * x[mu - 1] if x[mu] == side - 1 else 0


def spoke(x, site):
    a, b, c = site
    return chart((c - 15 + x[1], a - 15 - x[3], b - 15 + x[0]), 19 + x[2])


def gauge(x, site):
    a, b, c = site
    return chart((a - 17 + x[0], b - 17 - 2*x[1], c - 17 + x[2]), 23 + x[3])


def check_transport(sites, projector, side):
    points = tuple(product(range(side), repeat=4))
    directions = range(4)
    indices = range(len(sites))
    point_edges = [(x, mu) for x in points for mu in directions]
    pairs = tuple(combinations(directions, 2))
    stars = {x: tuple(spoke(x, s) for s in sites) for x in points}
    frames = {x: tuple(gauge(x, s) for s in sites) for x in points}
    pole_frames = {x: gauge(x, POLE) for x in points}
    root_frames = {x: pole_frames[x].adjoint() for x in points}
    dressed = {
        x: tuple(g * s * root_frames[x] for g, s in zip(frames[x], stars[x]))
        for x in points
    }
    assert all(len(set(frames[x])) == len(sites) for x in points)
    assert all(frames[x][0] * frames[x][1] != frames[x][1] * frames[x][0] for x in points)
    for x in points:
        for q in (*stars[x], *frames[x], pole_frames[x], *dressed[x]):
            assert q * q.adjoint() == ONE

    # Scalar entries of P multiply the indicated quaternion blocks.
    # Spin is a spectator. The scalar phase is kept as a power of zeta.
    shell_blocks = {
        x: tuple(tuple(dressed[x][i] * dressed[x][j].adjoint() for j in indices) for i in indices)
        for x in points
    }
    for x in points:
        for i, j in product(indices, repeat=2):
            original = stars[x][i] * stars[x][j].adjoint()
            conjugated = frames[x][i] * original * frames[x][j].adjoint()
            assert shell_blocks[x][i][j] == conjugated

    root_links, site_links = {}, {}
    for x, mu in point_edges:
        y = step(x, mu, side)
        root = pole_frames[x] * root_frames[y]
        root_links[x, mu] = root
        links = []
        for i in indices:
            candidate = dressed[x][i] * root * dressed[y][i].adjoint()
            original = stars[x][i] * stars[y][i].adjoint()
            assert candidate == frames[x][i] * original * frames[y][i].adjoint()
            assert dressed[x][i].adjoint() * candidate * dressed[y][i] * root.adjoint() == ONE
            assert (frames[y][i] * original.adjoint() * frames[x][i].adjoint()) == candidate.adjoint()
            links.append(candidate)
        for i, j in product(indices, repeat=2):
            assert shell_blocks[x][i][j] * links[j] == links[i] * shell_blocks[y][i][j]
        site_links[x, mu] = links

    for x in points:
        for mu, nu in pairs:
            xmu, xnu = step(x, mu, side), step(x, nu, side)
            plaquette = x, xmu, xnu
            power = (flux_power(x, mu, side) + flux_power(xmu, nu, side)
                     - flux_power(xnu, mu, side) - flux_power(x, nu, side))
            assert power % (side*side) == int((mu, nu) in ((0, 1), (2, 3)))
            for i in indices:
                assert loop(site_links, plaquette, mu, nu, i) == ONE

    # A noncentral SU(2) pole connection also descends. Its horizontal
    # commutator gives a separate check of the order of the four factors.
    x = points[0]
    y, z = step(x, 0, side), step(x, 1, side)
    first, second = chart((1, 0, 0), 2), chart((0, 1, 0), 2)
    commutator = first * second * first.adjoint() * second.adjoint()
    assert commutator != ONE
    nonabelian = {}
    for start, end, mu, q in (
        (x, y, 0, first), (y, step(y, 1, side), 1, second),
        (z, step(z, 0, side), 0, first), (x, z, 1, second),
    ):
        nonabelian[start, mu] = [dressed[start][i] * q * dressed[end][i].adjoint() for i in indices]
    for i in indices:
        result = loop(nonabelian, (x, y, z), 0, 1, i)
        assert result == dressed[x][i] * commutator * dressed[x][i].adjoint()

    # Change the link at one actual site. Also test a common change to
    # all live sites while holding the pole link fixed.
    root = root_links[x, 0]
    expected_links = site_links[x, 0]
    factors = (first,) + (ONE,) * (len(sites) - 1)
    broken_links, wrong_pole_links = [], []
    for i, factor in enumerate(factors):
        broken_links.append(dressed[x][i] * factor * root * dressed[y][i].adjoint())
        wrong_pole_links.append(dressed[x][i] * first * root * dressed[y][i].adjoint())
    mixed = [
        i for i, link in enumerate(broken_links)
        if dressed[x][i].adjoint() * link * dressed[y][i] * root.adjoint() != ONE
    ]
    assert mixed == [0]
    assert all(broken_links[i] == expected_links[i] for i in indices if i != 0)
    blocks = [
        (i, j) for i, j in product(indices, repeat=2)
        if shell_blocks[x][i][j] * broken_links[j] != broken_links[i] * shell_blocks[y][i][j]
    ]
    assert len(blocks) == 2*(len(sites) - 1) and (1, 0) in blocks
    assert all(
        dressed[x][i].adjoint() * wrong_pole_links[i] * dressed[y][i] * root.adjoint() == first
        for i in indices
    )
    assert all(
        shell_blocks[x][i][j] * wrong_pole_links[j] == wrong_pole_links[i] * shell_blocks[y][i][j]
        for i, j in product(indices, repeat=2)
    )
    residual = tuple(
        str(projector[1][0] * (a - b)) for a, b in zip(first.components(), ONE.components())
    )
    assert any(Fraction(value) for value in residual)

    # Changing a genuine non-spoke edge alters the shell triangle.
    i, j = next((i, j) for i, j in combinations(indices, 2) if distance2(sites[i], sites[j]) <= 804)
    non_spoke = dressed[x][i] * first * dressed[x][j].adjoint()
    assert dressed[x][i].adjoint() * non_spoke * dressed[x][j] == first
    assert non_spoke != shell_blocks[x][i][j]

    return {
        "periodic_side": side,
        "lattice_points": len(points),
        "distinct_noncommuting_site_frames_at_each_lattice_point": len(points),
        "shell_blocks_checked": len(points)*len(sites)**2,
        "forward_and_reverse_spacetime_blocks_checked": 2*len(point_edges)*len(sites),
        "mixed_plaquettes_checked": len(point_edges)*len(sites),
        "horizontal_plaquettes_checked": len(points)*len(pairs)*len(sites),
        "projector_link_blocks_checked": len(point_edges)*len(sites)**2,
        "horizontal_su2_commutator_in_pole_frame": [str(v) for v in commutator.components()],
        "horizontal_su2_commutator_site_lifts_checked": len(sites),
        "single_changed_link": {
            "lattice_point": x,
            "direction_one_based": 1,
            "shell_site": sites[0],
            "nonidentity_mixed_plaquettes": len(mixed),
            "nonzero_intertwiner_defect_blocks": len(blocks),
            "witness_indices_one_based": [2, 1],
            "witness_root_reduced_quaternion_with_central_phase_removed": residual,
        },
        "common_link_change_with_fixed_pole": {
            "nonidentity_mixed_plaquettes": len(sites),
            "nonzero_intertwiner_defect_blocks": 0,
        },
        "non_spoke_triangle": {
            "shell_edge": [sites[i], sites[j]],
            "pole_holonomy": [str(v) for v in first.components()],
        },
    }


def loop(links, points, mu, nu, site):
    x, xmu, xnu = points
    return (links[x, mu][site] * links[xmu, nu][site]
            * links[xnu, mu][site].adjoint() * links[x, nu][site].adjoint())


def transfer_spectrum(data):
    assert data["projection_source"]["sha256"] == PINS[FREE][1]
    unit = data["unit_flux"]
    blocks = unit["blocks"]
    ranks = [blocks[m]["shell_multiplicity"] for m in ("1", "-1")]
    assert ranks == [3, 15] and unit["periodic_side"] == 3
    dimension = 2
    multiplicities = [dimension * rank for rank in ranks]
    results = {}
    for case in ("unit_flux", "neutral_vacuum", "coarse_unit_flux_control"):
        scalar = data[case]
        measured = scalar["full_H_inertia"]
        if "blocks" in scalar:
            assert all(
                measured[key] == sum(
                    ranks[i] * scalar["blocks"][m]["inertia"][key]
                    for i, m in enumerate(("1", "-1"))
                )
                for key in ("positive", "negative", "zero")
            )
        scalar_dimension = 4 * sum(ranks) * scalar["periodic_side"]**4
        assert measured["zero"] == 0 and sum(measured.values()) == scalar_dimension
        assert scalar.get("full_complex_dimension", scalar_dimension) == scalar_dimension
        assert (measured["negative"] - measured["positive"]) % 2 == 0
        index = (measured["negative"] - measured["positive"]) // 2
        assert index == scalar["full_index_nplus_minus_nminus"]
        lifted = {
            "complex_dimension": dimension * scalar_dimension,
            "H_inertia": {key: dimension * count for key, count in measured.items()},
            "index_nplus_minus_nminus": dimension * index,
        }
        for key in ("full_minimum_absolute_H_eigenvalue_open_interval", "full_minimum_absolute_H_eigenvalue"):
            if key in scalar:
                lifted[key] = scalar[key]
        if "overlap_zero_modes" in scalar:
            lifted["overlap_zero_modes"] = {
                key: dimension * count for key, count in scalar["overlap_zero_modes"].items()
            }
        results[case] = lifted
    return {
        "basis": "exact unitary equivalence to two copies of the pinned scalar certificate",
        "fiber_dimension": dimension,
        "mass_sector_multiplicities": dict(zip(("plus", "minus"), multiplicities)),
        "backgrounds": results,
    }


def main():
    folder = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parent
    free, flux = pinned(folder, FREE), pinned(folder, FLUX)
    sites, distances, projector = arithmetic_projector(free)
    certificate = {
        "inputs": {name: {"commit": pin, "sha256": digest} for name, (pin, digest) in PINS.items()},
        "grounded_pole": POLE,
        "grounded_sites_in_pinned_order": sites,
        "pole_spoke_squared_chords": distances,
        "projector_rank": 3,
        "projector_nonzero_entries": sum(bool(value) for row in projector for value in row),
        "exact_rational_checks": check_transport(sites, projector, flux["unit_flux"]["periodic_side"]),
        "transferred_spectrum": transfer_spectrum(flux),
    }
    print(json.dumps(certificate, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    main()
