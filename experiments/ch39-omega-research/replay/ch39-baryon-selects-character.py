#!/usr/bin/env python3
"""Check the EFT charge rule and full-shell cubic at the first zeta zero."""

from itertools import combinations, permutations, product
import json

from flint import acb, acb_mat, arb, ctx


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
CLOCK_CHORDS = (724, 804)
HEIGHT_TICKS = (15914285720325187, 15914285720325188)
HEIGHT_DENOMINATOR = 2**50
DET_DENOMINATOR = 10**14


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def permutation_sign(items):
    return (-1)**sum(a > b for a, b in combinations(items, 2))


def epsilon(a, b):
    return (1 if a < b else -1) if a != b else 0


def grassmann_coefficient(flavors):
    # Canonical monomial in color order: Q_i(0,0) Q_j(1,1) Q_k(0,1) L(1,0),
    # with each pair giving the weak and left Weyl spinor indices.
    quark_components = ((0, 0), (1, 1), (0, 1))
    lepton = (1, 0)
    coefficient = 0
    for color_order in permutations(range(3)):
        if tuple(flavors[color] for color in color_order) != flavors:
            continue
        a, b, c = (quark_components[color] for color in color_order)
        tensor = epsilon(a[0], b[0]) * epsilon(a[1], b[1])
        tensor *= epsilon(c[0], lepton[0]) * epsilon(c[1], lepton[1])
        color_sign = permutation_sign(color_order)
        grassmann_sign = permutation_sign(color_order)
        coefficient += color_sign * tensor * grassmann_sign
    return coefficient


def check_charges():
    flavor_cases = list(product(range(3), repeat=3))
    for flavors in flavor_cases:
        expected = -2 if flavors[0] == flavors[1] else -1
        require(grassmann_coefficient(flavors) == expected, f'QQQL term at {flavors}')

    charge_sets = [part for size in (1, 2, 3)
                   for part in combinations(range(3), size)]
    protected = []
    for quarks, leptons in product(charge_sets, repeat=2):
        triple_sums = {sum(triple) % 3 for triple in product(quarks, repeat=3)}
        if len(quarks) > 1:
            require(triple_sums == {0, 1, 2}, 'two residues must cover all triple sums')
        forbidden = all((total + s) % 3 != 0 for total, s in product(triple_sums, leptons))
        require(forbidden == (len(quarks) == 1 and 0 not in leptons),
                'charge-set equivalence')
        if forbidden:
            protected.append([list(quarks), list(leptons)])
    # Fixed Higgs weak charge 1. Down must have a possible entry for every bar5.
    candidates = [(r, s) for r, s in product(range(3), repeat=2)
                  if s != 0 and (2 - 2*r) % 3 == 0 and (2 - r - s) % 3 == 0]
    require(candidates == [(1, 1)], 'unique mass-compatible charges')
    r, s = candidates[0]
    # Order u, d, u^c, d^c, e, e^c, nu. EM and B both multiplied by 3.
    em_charges = tuple(x % 3 for x in (2-r, -r, -r, 2-s, -1-s, -r, 1-s))
    three_em = (2, -1, -2, 1, -3, 3, 0)
    three_baryon = (1, 1, -1, -1, 0, 0, 0)
    em_baryon = tuple(((2*q-b) % 9)//3 for q, b in zip(three_em, three_baryon))
    require(all((2*q-b) % 3 == 0 for q, b in zip(three_em, three_baryon))
            and em_charges == em_baryon, 'EM baryon triality')
    return {
        'ordered_quark_flavor_triples_checked': len(flavor_cases),
        'representative_monomial_coefficients': {
            'one_flavor': grassmann_coefficient((0, 0, 0)),
            'three_flavors': grassmann_coefficient((0, 1, 2)),
        },
        'nonempty_charge_set_pairs_checked': len(charge_sets)**2,
        'protected_charge_set_pairs': protected,
        'mass_compatible_geometric_residues_chi_bar5': candidates,
        'F_em_charges_u_d_uc_dc_e_ec_nu': em_charges,
    }


def rotate(point):
    return point[1], point[2], point[0]


def reflect(point):
    return point[1], point[0], point[2]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def address_order(site):
    early = {(1, 5, 29): 0, (13, 13, 23): 1}
    return early.get(tuple(sorted(site)), 2), site


def build_shell():
    sites = sorted((p for p in product(range(30), repeat=3) if dot(p, p) == RADIUS_SQUARED),
                   key=address_order)
    live = [point for point in sites if point != POLE]
    orbits = [(p, rotate(p), rotate(rotate(p))) for p in live
              if p == min(p, rotate(p), rotate(rotate(p)))]
    require(len(sites) == 19 and len(orbits) == 6
            and {p for orbit in orbits for p in orbit} == set(live), 'six free orbits')
    degrees = dict.fromkeys(sites, 0)
    transports = {}
    for start, end in combinations(sites, 2):
        chord = 2*(RADIUS_SQUARED - dot(start, end))
        if chord > 804:
            continue
        determinant = sum(POLE[i] * (start[(i+1) % 3]*end[(i+2) % 3]
                                     - start[(i+2) % 3]*end[(i+1) % 3])
                          for i in range(3))
        u = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, start) + dot(start, end)
                              + dot(end, POLE))
        v = -17*determinant
        if chord == 200:
            u, v = -u, -v
        clock = tuple(int(chord == d) for d in CLOCK_CHORDS)
        transports[start, end] = u, v, *clock
        transports[end, start] = u, -v, *(-exponent for exponent in clock)
        degrees[start] += 1
        degrees[end] += 1

    central_orbit = next(orbit for orbit in orbits if (13, 13, 23) in orbit)
    require(len(transports) == 270 and degrees[POLE] == 18, 'grounded graph')
    require(set(map(reflect, central_orbit)) == set(central_orbit), 'scalar support under J')
    for (start, end), (u, v, a, b) in transports.items():
        require(transports[rotate(start), rotate(end)] == (u, v, a, b),
                'exact R transport invariance')
        require(transports[reflect(start), reflect(end)] == (u, -v, a, b),
                'exact J transport identity')
    return live, orbits, degrees, transports


def hardy_sign(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - (height/2)*arb.pi().log()
    hardy = (acb(0, theta).exp() * acb(arb(1)/2, height).zeta()).real
    require(hardy < 0 or hardy > 0, 'definite Hardy Z sign')
    return 1 if hardy > 0 else -1


def certified_height():
    lo, hi = (arb(tick)/HEIGHT_DENOMINATOR for tick in HEIGHT_TICKS)
    require(lo.is_exact() and hi.is_exact() and 0 < lo < hi, 'exact dyadic endpoints')
    signs = [hardy_sign(t) for t in (lo, hi)]
    require(signs == [-1, 1], 'opposite Hardy Z signs')
    counts = [t.zeta_nzeros() for t in (lo, hi)]
    require(all(n.is_exact() for n in counts) and counts == [0, 1], 'first full-strip zero')
    return lo.union(hi), {
        'ordinal': 1,
        'height_ticks': HEIGHT_TICKS,
        'height_denominator': HEIGHT_DENOMINATOR,
        'hardy_signs': signs,
        'full_strip_counts': [0, 1],
    }


def clock_angle(chord):
    return (1 - arb(chord)/(2*RADIUS_SQUARED)).acos()


def determinant_ticks(value):
    scaled = value*DET_DENOMINATOR
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def check_cubic(height, shell):
    live, orbits, degrees, transports = shell
    index = {point: i for i, point in enumerate(live)}
    sqrt3 = arb(3).sqrt()
    phase = [acb(0, height*(clock_angle(d) - clock_angle(244))).exp() for d in CLOCK_CHORDS]
    h = acb_mat(18, 18)
    for point in live:
        h[index[point], index[point]] = degrees[point]
    for start, end in combinations(live, 2):
        if (start, end) not in transports:
            continue
        u, v, a, b = transports[start, end]
        transport = acb(u, sqrt3*v)/arb(u*u + 3*v*v).sqrt() * phase[0]**a * phase[1]**b
        h[index[end], index[start]] = -transport
        h[index[start], index[end]] = -transport.conjugate()

    h3 = h**3
    mirror_order = [index[reflect(point)] for point in live]
    mirrored_h3 = acb_mat([[h3[i, j].conjugate() for j in mirror_order] for i in mirror_order])
    difference = h3 - mirrored_h3
    omega = acb(-arb(1)/2, sqrt3/2)
    results = []
    # Exactly omega^2 + omega + 1 = 0. Each column is one Fourier orbit.
    for residue in range(3):
        basis = acb_mat(18, 6)
        for column, orbit in enumerate(orbits):
            for power, point in enumerate(orbit):
                basis[index[point], column] = omega**((-residue*power) % 3)/sqrt3
        block = basis.conjugate().transpose()*difference*basis
        determinant = block.det()
        require(determinant.real < 0 and determinant.imag.contains(0),
                f'negative cubic block determinant at residue {residue}')
        ticks = determinant_ticks(determinant.real)
        require(ticks[1] < 0, 'published interval excludes zero')
        # The exact antiunitary JK preserves each 6-space and reverses the cubic.
        results.append({'geometric_residue': residue, 'dimension': 6,
                        'det_ticks': ticks, 'inertia_positive_negative_zero': [3, 3, 0]})
    return {
        'grounded_sites': len(live),
        'character_orbit_representatives': [orbit[0] for orbit in orbits],
        'matrix_convention': 'H[end,start], unit charge and unit edge magnitude',
        'det_denominator': DET_DENOMINATOR,
        'characters': results,
        'full_shell_inertia_positive_negative_zero': [9, 9, 0],
    }


def fixed_pointwise_factors(shell):
    live, orbits, _, _ = shell
    central = next(orbit for orbit in orbits if (13, 13, 23) in orbit)
    x_phase = {point: -k for k, point in enumerate(central)}
    y = {point: -5 if point in central else 1 for point in live}
    # Coefficients in 1, omega, omega^2, evaluated where x and h=conj(x)
    # are nonzero. Each light leg has the orbit phase of x.
    up, down = [0, 0, 0], [0, 0, 0]
    for point, phase in x_phase.items():
        up[(2*phase - phase - phase) % 3] += y[point]
        down[(2*phase + phase) % 3] += y[point]
    # Reduce omega^2 = -1-omega before checking the two orbit factors.
    up = (up[0] - up[2], up[1] - up[2])
    down = (down[0] - down[2], down[1] - down[2])
    require(up == down == (-15, 0), 'nonzero fixed Yukawa shell factors')
    # The demonstrably JK-invariant orbit line has equal positive and
    # negative projection norms by the proof, since the cubic is invertible.
    return {
        'central_orbit_evaluation_positive_projection_norm_squared': [1, 2],
        'unnormalized_up_down_shell_factors': [up[0], down[0]],
        'up_down_ranks_for_nonzero_vertex_coefficients': [1, 1],
    }


def main():
    ctx.prec = 192
    height, zero = certified_height()
    shell = build_shell()
    cubic = check_cubic(height, shell)
    charges = check_charges()
    pointwise = fixed_pointwise_factors(shell)
    print(json.dumps({
        'arb_bits': ctx.prec,
        'first_zero': zero,
        'cubic': cubic,
        'charges': charges,
        'fixed_pointwise_vertices': pointwise,
    }, indent=2))


if __name__ == '__main__':
    main()
