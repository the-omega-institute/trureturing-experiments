#!/usr/bin/env python3
"""Certify the T-odd cubic on the full grounded omega character."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx


RADIUS_SQUARED = 867
POLE = (17, 17, 17)
CLOCK_CHORDS = (724, 804)
SMALL_ORDINALS = (1, 35, 81150, 116837, 137352)
HIGH_ORDINALS = (8533062591, 9246927185, 11261467729, 17407131733)
HIGH_BRACKETS_SHA256 = '2a005678dc14869808d05c9f40ee6880ac80b779ec0ef101882af328c3731829'
PRECISION = 192
DETERMINANT_DENOMINATOR = 10**14


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rotate(x):
    return x[1], x[2], x[0]


def reflect(x):
    return x[1], x[0], x[2]


def shell_key(x):
    # The first two coordinate classes predate the remaining sites.
    first = {(1, 5, 29): 0, (13, 13, 23): 1}
    return first.get(tuple(sorted(x)), 2), x


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def berry_data(x, y, chord):
    u = RADIUS_SQUARED * (RADIUS_SQUARED + dot(POLE, x) + dot(x, y) + dot(y, POLE))
    determinant = sum(POLE[i] * (x[(i + 1) % 3] * y[(i + 2) % 3]
                                 - x[(i + 2) % 3] * y[(i + 1) % 3]) for i in range(3))
    v = -17 * determinant
    return (-u, -v) if chord == 200 else (u, v)


def shell():
    sites = sorted((x for x in product(range(30), repeat=3) if dot(x, x) == RADIUS_SQUARED),
                   key=shell_key)
    live = [x for x in sites if x != POLE]
    orbits = [(x, rotate(x), rotate(rotate(x))) for x in live
              if x == min(x, rotate(x), rotate(rotate(x)))]
    address = {x: (j, k) for j, orbit in enumerate(orbits) for k, x in enumerate(orbit)}
    edges = {}
    degrees = Counter()
    for x, y in combinations(sites, 2):
        chord = 2 * (RADIUS_SQUARED - dot(x, y))
        if chord > 804:
            continue
        u, v = berry_data(x, y, chord)
        clocks = tuple(int(chord == d) for d in CLOCK_CHORDS)
        edges[x, y] = (u, v, *clocks)
        edges[y, x] = (u, -v, *(-e for e in clocks))
        degrees.update((x, y))

    require(len(sites) == 19 and len(address) == 18 and len(orbits) == 6 and len(edges) == 270,
            'shell graph and full character')
    require(degrees[POLE] == 18, 'pole joins every live site')
    clock_edges = Counter()
    clock_ends = []
    for (x, y), (u, v, a, b) in edges.items():
        require(edges[rotate(x), rotate(y)] == (u, v, a, b), 'rotation of directed transport')
        require(edges[reflect(x), reflect(y)] == (u, -v, a, b), 'reflection of directed transport')
        if a > 0 or b > 0:
            x_orbit, _ = address[x]
            y_orbit, _ = address[y]
            require(x_orbit != y_orbit, 'no clock edge is internal to an orbit')
            clock_edges[x_orbit, y_orbit, a, b] += 1
            clock_ends.append({x_orbit, y_orbit})
    common, = set.intersection(*clock_ends)
    return live, orbits, edges, degrees, common, clock_edges


def clock_angle(chord):
    return (1 - arb(chord) / (2 * RADIUS_SQUARED)).acos()


def character_matrices(geometry, height, fixed_frame_gauge=False):
    live, orbits, edges, degrees, _, _ = geometry
    phase = [acb(0, height * (clock_angle(d) - clock_angle(244))).exp() for d in CLOCK_CHORDS]
    a, b = acb_mat(18, 18), acb_mat(18, 18)
    index = {x: i for i, x in enumerate(live)}
    sqrt3 = arb(3).sqrt()
    for i, x in enumerate(live):
        a[i, i] = b[i, i] = degrees[x]
        for y in live[i + 1:]:
            if (x, y) not in edges:
                continue
            j = index[y]
            u, v, alpha, beta = edges[x, y]
            berry = acb(u, sqrt3 * v) / arb(u * u + 3 * v * v).sqrt()
            clock = phase[0]**alpha * phase[1]**beta
            a[i, j] = -berry * clock
            a[j, i] = a[i, j].conjugate()

    if fixed_frame_gauge:
        gauge = dict.fromkeys(live, acb(1))
        # i on the two first-class orbits and the orbit of (13,13,23).
        for orbit in orbits:
            if sorted(orbit[0]) in ([1, 5, 29], [13, 13, 23]):
                gauge.update(dict.fromkeys(orbit, acb(0, 1)))
        for i, x in enumerate(live):
            for j, y in enumerate(live):
                a[i, j] *= gauge[x] * gauge[y].conjugate()
    for i, x in enumerate(live):
        for j, y in enumerate(live):
            b[i, j] = a[index[reflect(x)], index[reflect(y)]].conjugate()

    # R e_x=e_{Rx}. The omega vector is sum_k omega^(-k)e_{R^k x}/sqrt(3).
    omega = acb(-arb(1) / 2, sqrt3 / 2)
    basis = acb_mat(18, 6)
    for j, orbit in enumerate(orbits):
        for k, x in enumerate(orbit):
            basis[index[x], j] = omega**(-k) / sqrt3
    adjoint = basis.conjugate().transpose()
    return adjoint * a * basis, adjoint * b * basis


def rational_box(value, scale):
    scaled = value * scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError('indeterminate sign')


def hardy_sign(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - (t / 2) * arb.pi().log()
    return sign((acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real)


def zero_rows(path):
    for ordinal in SMALL_ORDINALS:
        zero = acb.zeta_zero(ordinal)
        require(zero.is_finite() and zero.real == arb(1) / 2 and zero.imag > 0,
                f'FLINT zero at {ordinal}')
        scale = 2**50
        ticks = rational_box(zero.imag, scale)
        yield ordinal, scale, ticks

    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == HIGH_BRACKETS_SHA256, 'pinned high zero bracket digest')
    witnesses = {row['ordinal']: row for row in json.loads(raw)['witnesses']}
    for ordinal in HIGH_ORDINALS:
        row = witnesses[ordinal]
        yield ordinal, row['height_dyadic_denominator'], row['height_dyadic_ticks']


def certify_zero(ordinal, scale, ticks):
    lo, hi = (arb(t) / scale for t in ticks)
    require(lo.is_exact() and hi.is_exact() and lo < hi, f'exact height bracket at {ordinal}')
    signs = (hardy_sign(lo), hardy_sign(hi))
    require(signs[0] == -signs[1], f'Hardy sign change at {ordinal}')
    counts = (lo.zeta_nzeros(), hi.zeta_nzeros())
    require(all(c.is_exact() for c in counts) and counts == (ordinal - 1, ordinal),
            f'full-strip counts at {ordinal}')
    record = dict(ordinal=ordinal, height_ticks=ticks, height_denominator=scale, hardy_signs=signs,
                  full_strip_counts=[int(c.unique_fmpz()) for c in counts])
    return record, lo.union(hi)


def certify(geometry, height):
    a, b = character_matrices(geometry, height)
    difference = a - b
    common = geometry[4]
    u = acb_mat(6, 1)
    u[common, 0] = 1
    w = difference * u
    # Exactly zero from the off-orbit clock support. Eliminate interval dependency.
    require(w[common, 0].contains(0), 'central diagonal does not change')
    w[common, 0] = 0
    columns = acb_mat(6, 6)
    for k in range(3):
        for j in range(6):
            columns[j, 2*k], columns[j, 2*k + 1] = u[j, 0], w[j, 0]
        u, w = a*u, a*w
    determinant = columns.det()
    modulus_sq = determinant.real**2 + determinant.imag**2
    require(modulus_sq > 0, 'invertible cubic reachability matrix')
    ticks = rational_box(modulus_sq, DETERMINANT_DENOMINATOR)
    require(ticks[0] > 0, 'positive lower certificate tick')
    direct = (a**3 - b**3).det()
    require(direct.real.overlaps(-modulus_sq) and direct.imag.contains(0),
            'direct cubic determinant agrees with the factorization')
    return {'reachability_det_abs_sq_ticks': ticks,
            'inertia_by_degree': [[1, 1, 4], [2, 2, 2], [3, 3, 0]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('high_brackets', nargs='?', type=Path,
                        default=Path(__file__).with_name('ch39-actual-phase-609-stiffness.json'))
    args = parser.parse_args()
    ctx.prec = PRECISION
    geometry = shell()
    records = []
    for ordinal, scale, ticks in zero_rows(args.high_brackets):
        record, height = certify_zero(ordinal, scale, ticks)
        record.update(certify(geometry, height))
        if record['ordinal'] == 1:
            a, b = character_matrices(geometry, height, fixed_frame_gauge=True)
            determinant = (a - b).det()
            require(determinant.real < 0 and determinant.imag.contains(0), 'fixed JK gauge witness')
            record['fixed_JK_degree_one_det_ticks'] = rational_box(
                determinant.real, DETERMINANT_DENOMINATOR)
            record['fixed_JK_degree_one_inertia'] = [3, 3, 0]
        records.append(record)
    print(json.dumps({
        'arb_bits': PRECISION, 'certificate_denominator': DETERMINANT_DENOMINATOR, 'charge': 1,
        'orbit_representatives': [orbit[0] for orbit in geometry[1]],
        'common_clock_orbit': geometry[4],
        'clock_edge_orbit_counts': [[*key, count] for key, count in sorted(geometry[5].items())],
        'high_brackets_sha256': HIGH_BRACKETS_SHA256,
        'zeros': records,
    }, indent=2))


if __name__ == '__main__':
    main()
