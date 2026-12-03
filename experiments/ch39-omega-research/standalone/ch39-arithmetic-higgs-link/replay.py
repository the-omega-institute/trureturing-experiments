"""Interval replay of the arithmetic pole-star Higgs difference."""
from collections import Counter
from itertools import combinations, permutations, product
import json
from math import gcd
import sys

from flint import acb, acb_mat, arb, ctx

RADIUS_SQUARED = 867
POLE = (17, 17, 17)
SOFT = {(1, 5, 29), (5, 29, 1), (29, 1, 5)}
LEVELS = (11, 17, 19)
CHARGES = {"u": 4, "d": -2}
# c2391d01, with the published native grounded order and signs.
VECTORS = (
    (1, -1, -1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0, -1, 1, 1, -1, 0),
    (1, 1, 1, 1, 1, 1, -5, -5, -5, 1, 1, 1, 1, 1, 1, 1, 1, 1),
)
# Endpoints in units of 2**-52 in the ff96ff0f five-return census.
WINDOWS = {
    2852211511: (4512085085374660267600152, 4512085085374660267600153),
    766838725799: (934484258580389246494100978, 934484258580389246494100979),
}


def adjoint(matrix):
    return matrix.conjugate().transpose()


def diagonal(entries):
    return acb_mat([[entry if i == j else 0 for j in range(len(entries))]
                    for i, entry in enumerate(entries)])


def show(value):
    return value.str(16, more=True)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def determinant(p, x, y):
    return sum(p[i]*(x[(i+1) % 3]*y[(i+2) % 3] - x[(i+2) % 3]*y[(i+1) % 3])
               for i in range(3))


def cycle(site):
    x, y, z = site
    return y, z, x


def reflection(site):
    x, y, z = site
    return y, x, z


def geometry():
    outer = sorted(set(permutations((1, 5, 29))))
    rays = sorted(set(permutations((13, 13, 23))))
    shell = [site for site in product(range(30), repeat=3) if dot(site, site) == RADIUS_SQUARED]
    native = outer + rays + [site for site in shell if site not in outer + rays]
    live = [site for site in native if site != POLE]
    assert len(shell) == 19 and native[14] == POLE
    edges = {}
    for x, y in combinations(native, 2):
        chord = 2*(RADIUS_SQUARED-dot(x, y))
        if chord > 804:
            continue
        real = RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE)
        signed_det = -determinant(POLE, x, y)
        assert real > 0
        sign = -1 if chord == 200 else 1
        raw = acb(real, arb(signed_det)/arb(RADIUS_SQUARED).sqrt())
        geometric = sign*raw/abs(raw)
        # Same pair convention as the original exact signed Berry replay.
        a, b = sign*RADIUS_SQUARED*real, sign*17*signed_det
        divisor = gcd(a, b)
        a, b = a//divisor, b//divisor
        clock = chord if chord in (724, 804) else 0
        soft = POLE in (x, y) and (x in SOFT or y in SOFT)
        edges[x, y] = (clock, a, b, soft, geometric)
        edges[y, x] = (-clock, a, -b, soft, geometric.conjugate())
        if POLE in (x, y):
            assert (clock, a, b) == (0, 1, 0)
    assert len(edges) == 270
    assert all((POLE, site) in edges for site in live)
    assert sum(edge[3] for edge in edges.values()) == 6
    assert edges[native[8], native[7]][:3] == (0, -99, 1)
    for (x, y), (clock, a, b, soft, _) in edges.items():
        assert edges[cycle(x), cycle(y)][:4] == (clock, a, b, soft)
        assert edges[reflection(x), reflection(y)][:3] == (clock, a, -b)
    return native, live, edges


def arithmetic_frame(live, edges):
    coordinates = dict(zip(live, zip(*VECTORS, strict=True), strict=True))
    for site in live:
        row = coordinates[site]
        assert coordinates[cycle(site)] == row
        assert coordinates[reflection(site)] == (-row[0], -row[1], row[2])
        degree = sum((site, y) in edges for y in live) + 1
        for j, level in enumerate(LEVELS):
            assert degree*row[j] - sum(coordinates[y][j] for y in live
                                       if (site, y) in edges) == level*row[j]
    for chord, pair in ((724, (30, 1)), (804, (69, -2))):
        a, b = pair
        forward = Counter((coordinates[x], coordinates[y], (u, v))
                          for (x, y), (clock, u, v, _, _) in edges.items() if clock == chord)
        assert forward == {
            ((1, 0, 1), (0, 0, -5), (a, b)): 3,
            ((-1, 0, 1), (0, 0, -5), (a, -b)): 3,
        }
    norms = [dot(v, v) for v in VECTORS]
    assert norms == [6, 6, 90]
    assert all(dot(a, b) == 0 for a, b in combinations(VECTORS, 2))
    frame = acb_mat([[entry/arb(norm).sqrt() for entry, norm in zip(row, norms, strict=True)]
                     for row in coordinates.values()])
    assert (adjoint(frame)*frame-diagonal([1]*3)).contains(acb_mat(3, 3))
    return frame


def pair_phase(a, b):
    return acb(a, b*arb(3).sqrt())/arb(a*a+3*b*b).sqrt()


def constant_blocks(live, edges, frame):
    blocks = {}
    for q in (1, *CHARGES.values()):
        couplings = acb_mat(18, 18)
        for i, x in enumerate(live):
            for j, y in enumerate(live):
                edge = edges.get((x, y))
                if edge is not None and edge[0] == 0:
                    _, a, b, _, _ = edge
                    couplings[i, j] = -pair_phase(a, b)**q
        blocks[q] = adjoint(frame)*couplings*frame
    return blocks


def clock_coefficients(charge):
    berry = [pair_phase(a, b)**charge for a, b in [(30, 1), (69, -2)]]
    return [(30/arb(540).sqrt()*z.imag, z.real/3) for z in berry]


def closed_difference(q, phases, blocks):
    matrix = blocks[1]-blocks[q]
    for p, (l_im, l_re), (r_im, r_re) in zip(
            phases, clock_coefficients(1), clock_coefficients(q), strict=True):
        clock = p**q
        delta = acb(0, 1)*(l_im*p-r_im*clock)
        matrix[0, 2] += delta
        matrix[2, 0] += delta.conjugate()
        matrix[2, 2] += 2*(l_re*p.real-r_re*clock.real)
    return matrix


def native_laplacians(native, edges, phases, height):
    deficit = (arb(23)/(25*2**20))/(height**2+arb(1823)/60)
    assert 0 < deficit < arb("3e-8")
    phase_by_clock = {0: acb(1), 724: phases[0], 804: phases[1]}
    matrices = {q: acb_mat(19, 19) for q in (1, *CHARGES.values())}
    for i, j in combinations(range(19), 2):
        edge = edges.get((native[i], native[j]))
        if edge is None:
            continue
        clock, a, b, soft, geometric = edge
        assert clock >= 0
        weight = 1-deficit if soft else arb(1)
        clock_phase = phase_by_clock[clock]
        charge_one = geometric*clock_phase
        exact_pair = pair_phase(a, b)*clock_phase
        if a < 0:
            # A principal square root of the even phase would erase this sign.
            assert geometric.real < 0
        for q, matrix in matrices.items():
            matrix[i, i] += weight
            matrix[j, j] += weight
            transport = charge_one**q
            assert (transport-exact_pair**q).contains(0)
            matrix[i, j] = -weight*transport
            matrix[j, i] = matrix[i, j].conjugate()
    return matrices, deficit


def mass_matrices(height, native, live, edges, frame, blocks):
    def theta(chord):
        return (1-arb(chord)/(2*RADIUS_SQUARED)).acos()

    phases = [acb(0, height*(theta(d)-theta(244))).exp() for d in (724, 804)]
    matrices, deficit = native_laplacians(native, edges, phases, height)
    keep = [native.index(site) for site in live]
    pole = native.index(POLE)
    grounded = {q: acb_mat([[matrix[i, j] for j in keep] for i in keep])
                for q, matrix in matrices.items()}
    for matrix in matrices.values():
        for i, site in zip(keep, live, strict=True):
            weight = 1-deficit if site in SOFT else arb(1)
            assert (matrix[i, pole]+weight).contains(0)
    # Also check the Higgs difference in nontrivial, coherent site gauges.
    stars = {q: diagonal([acb(0, arb(q*(i+1))/19).exp() for i in range(18)])
             for q in grounded}
    dressed = {q: stars[q]*matrix*adjoint(stars[q]) for q, matrix in grounded.items()}
    left = stars[1]*frame
    results = {}
    for sector, q in CHARGES.items():
        right = stars[q]*frame
        phi = stars[1]*adjoint(stars[q])
        difference = adjoint(frame)*(grounded[1]-grounded[q])*frame
        transformed = adjoint(left)*(dressed[1]*phi-phi*dressed[q])*right
        closed = closed_difference(q, phases, blocks)
        assert (closed-difference).contains(acb_mat(3, 3))
        assert (transformed-difference).contains(acb_mat(3, 3))
        results[sector] = closed
    return results, phases, deficit


def global_bounds(blocks):
    output = {}
    for sector, q in CHARGES.items():
        k = blocks[1]-blocks[q]
        clock = clock_coefficients(1)+clock_coefficients(q)
        c_variation = 2*sum(abs(real) for _, real in clock)
        c_lower = k[2, 2].real-c_variation
        c_upper = k[2, 2].real+c_variation
        a, d = k[0, 0].real, k[1, 1].real
        b, w = abs(k[0, 1]), abs(k[1, 2])
        z = abs(k[0, 2])+sum(abs(imag) for imag, _ in clock)
        rows = [(a-b-z, a+b+z), (d-b-w, d+b+w),
                (c_lower-z-w, c_upper+z+w)]
        # Gershgorin, interlacing with blocks 13 and 12, and coordinate Rayleigh quotients.
        assert all(arb("-2.1") < lo and hi < 7 for lo, hi in rows)
        assert d < arb("-1.99") and c_lower > arb(".8")
        assert a-z > arb("-.8") and c_lower-z > arb("-.8")
        assert a+b < arb(".02") and d+b < arb(".02")
        output[sector] = {
            "row_disks": [[show(lo), show(hi)] for lo, hi in rows],
            "lower_bound_K33": show(c_lower),
            "signed_eigenvalue_intervals": [["-2.1", "-1.99"], ["-.8", ".02"], [".8", "7"]],
        }
    assert arb("1.99")/7 > arb(".25") and arb(".8")/arb("2.1") > arb(".25")
    return output


def eigenvalues(matrix):
    # Isolate three distinct roots by strict signs at exact dyadic endpoints.
    # Arb Rump enclosures also supply the tight intervals used in projectors.
    roots = sorted((root.real for root in matrix.eig(algorithm="rump")),
                   key=lambda root: float(root.mid()))
    brackets = []
    a, d, c = (matrix[i, i].real for i in range(3))
    b, z, w = matrix[0, 1].real, matrix[0, 2], matrix[1, 2]

    def characteristic(t):
        return ((a-t)*(d-t)*(c-t) - (a-t)*abs(w)**2 - (d-t)*abs(z)**2
                - (c-t)*b**2 + 2*b*(w*z.conjugate()).real)

    scale = 2**36
    for root in roots:
        tick = int((root.mid()*scale).floor().unique_fmpz())
        lo, hi = arb(tick-1)/scale, arb(tick+2)/scale
        assert lo < root < hi and characteristic(lo)*characteristic(hi) < 0
        assert not brackets or brackets[-1][1] < tick-1
        brackets.append([tick-1, tick+2, -36])
    return roots, brackets


def observed_comparison():
    # Antusch, Hinze and Saad v2, 1 TeV, 2022 PDG input, Table 2.
    def box(center, radius):
        mid, width = arb(center), arb(radius)
        return (mid-width).union(mid+width)

    yukawas = {
        "u": [box("6.15e-6", ".14e-6"), box("3.11e-3", ".05e-3"), box(".8616", ".0043")],
        "d": [box("1.35e-5", ".02e-5"), box("2.68e-4", ".03e-4"), box(".01401", ".00009")],
    }
    ratios = {sector: [light/masses[-1] for light in masses[:2]] for sector, masses in yukawas.items()}
    angles = [box(".22704", ".00082"), box(".04275", ".00042"), box(".00377", ".00008")]
    phase = box("1.139", ".023")
    sins = [angle.sin() for angle in angles]
    s12, s23, s13 = sins
    c12, c23, c13 = [angle.cos() for angle in angles]
    e = acb(0, phase).exp()
    ckm = [
        [c12*c13, s12*c13, s13],
        [abs(-s12*c23-c12*s23*s13*e), abs(c12*c23-s12*s23*s13*e), s23*c13],
        [abs(s12*s23-c12*c23*s13*e), abs(-c12*s23-s12*c23*s13*e), c23*c13],
    ]
    j = box("3.23e-5", ".08e-5")
    assert j.overlaps(s12*s23*s13*c12*c23*c13**2*phase.sin())
    assert all(values[1] < arb(".02") for values in ratios.values())
    return ratios, sins, ckm, j


def flavor(matrices, observed):
    expected_ratios, expected_sines, expected_moduli, expected_j = observed
    projectors = {}
    squared_masses = {}
    results = {}
    unit = diagonal([1]*3)
    for sector, matrix in matrices.items():
        roots, brackets = eigenvalues(matrix)
        ordered = sorted(roots, key=lambda value: float(abs(value).mid()))
        masses = [abs(value) for value in ordered]
        assert 0 < masses[0] < masses[1] < masses[2] and masses[1]/masses[2] > arb(".25")
        squared_masses[sector] = [m*m for m in masses]
        projectors[sector] = []
        for root in ordered:
            projector = unit
            for other in roots:
                if root is not other:
                    projector = projector*(matrix-unit*other)*(1/(root-other))
            projectors[sector].append(projector)
        ratios = [mass/masses[-1] for mass in masses[:2]]
        assert all(not x.overlaps(y) for x, y in zip(ratios, expected_ratios[sector], strict=True))
        results[sector] = {
            "signed_eigenvalues": list(map(show, roots)),
            "signed_eigenvalue_brackets": brackets,
            "singular_values": list(map(show, masses)),
            "light_and_middle_over_heaviest": list(map(show, ratios)),
            "lightest_over_middle": show(masses[0]/masses[1]),
        }
    p, r = projectors["u"], projectors["d"]
    probabilities = [[(a*b).trace().real for b in r] for a in p]
    assert all(0 < value < 1 for row in probabilities for value in row)
    assert all(sum(row).contains(1) for row in probabilities)
    assert all(sum(col).contains(1) for col in zip(*probabilities, strict=True))
    moduli = [[value.sqrt() for value in row] for row in probabilities]
    j = (p[0]*r[0]*p[1]*r[1]).trace().imag
    up, down = (matrices[key]**2 for key in ("u", "d"))
    factor = arb(2)
    for masses in squared_masses.values():
        for lower, upper in combinations(masses, 2):
            factor *= upper-lower
    j_from_commutator = (up*down-down*up).det().imag/factor
    assert j < 0 and j.overlaps(j_from_commutator) and not j.overlaps(expected_j)
    s13 = moduli[0][2]
    c13 = (1-s13*s13).sqrt()
    sines = [moduli[0][1]/c13, moduli[1][2]/c13, s13]
    assert all(not x.overlaps(y) for x, y in zip(sines, expected_sines, strict=True))
    disjoint = [[not entry.overlaps(target) for entry, target in zip(row, reference, strict=True)]
                for row, reference in zip(moduli, expected_moduli, strict=True)]
    assert all(all(row) for row in disjoint)
    results["current"] = {
        "abs_V": [list(map(show, row)) for row in moduli],
        "abs_V_disjoint_from_reference": disjoint,
        "PDG_mixing_sines": list(map(show, sines)),
        "signed_J": show(j),
        "signed_J_from_commutator": show(j_from_commutator),
    }
    return results


def replay():
    native, live, edges = geometry()
    frame = arithmetic_frame(live, edges)
    blocks = constant_blocks(live, edges, frame)
    observed = observed_comparison()
    output = {
        "precision_bits": ctx.prec,
        "charges_6Y": {"Q_L": 1, "u_R": 4, "d_R": -2},
        "grounded_sites": len(live),
        "prime_energies": LEVELS,
        "negative_Berry_branches": sum(edge[1] < 0 for edge in edges.values())//2,
        "all_real_heights": global_bounds(blocks),
        "observed_1_TeV": {
            "light_and_middle_over_heaviest": {key: list(map(show, vals)) for key, vals in observed[0].items()},
            "PDG_mixing_sines": list(map(show, observed[1])),
            "abs_V_from_PDG_angles_and_phase": [list(map(show, row)) for row in observed[2]],
            "signed_J": show(observed[3]),
        },
    }
    height_witnesses = {}
    for height in (0, 7):
        matrices, _, _ = mass_matrices(arb(height), native, live, edges, frame, blocks)
        witness = {}
        for sector, matrix in matrices.items():
            roots, _ = eigenvalues(matrix)
            sign = 1 if height == 0 else -1
            assert sign*roots[1] > 0 and sign*(roots[0]+roots[2]) > 0
            if height == 0:
                assert (matrix**2*matrices["d"]**2-matrices["d"]**2*matrix**2).det().imag.contains(0)
            witness[sector] = list(map(show, roots))
        height_witnesses[height] = witness
    output["real_height_crossing_witnesses"] = height_witnesses
    zeros = {}
    for ordinal in (1, *WINDOWS):
        zero = acb.zeta_zero(ordinal)
        assert zero.real == arb(1)/2
        height = zero.imag
        if ordinal in WINDOWS:
            low, high = (arb(tick)/2**52 for tick in WINDOWS[ordinal])
            assert low < height < high
            height = low.union(high)
        matrices, phases, deficit = mass_matrices(height, native, live, edges, frame, blocks)
        result = flavor(matrices, observed)
        result["ordinate"] = zero.imag.str(35)
        result["clock_arguments_radians"] = [show(p.arg()) for p in phases]
        result["spoke_deficit"] = show(deficit)
        if ordinal in WINDOWS:
            result["dyadic_box"] = [*WINDOWS[ordinal], -52]
        zeros[ordinal] = result
    output["zero_ordinals"] = zeros
    return output


if __name__ == "__main__":
    if sys.flags.optimize:
        raise SystemExit("Run the replay with assertions enabled.")
    ctx.prec = 256
    print(json.dumps(replay(), sort_keys=True, indent=2, allow_nan=False))
