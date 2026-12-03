#!/usr/bin/env python3
"""Outward interval certificate for the common cubic down/lepton determinant."""
import json
from itertools import combinations, product
from math import prod

from flint import __FLINT_VERSION__, acb, acb_mat, arb, ctx, fmpz_mat


RADIUS2 = 867
POLE = (17, 17, 17)
CHARGES = {"down": (1, 2), "charged_lepton": (-3, 6)}
BRACKETS = (
    (1, 15914285720325187, 15914285720325188, -50),
    (2852211511, 4512085085374660267600152, 4512085085374660267600153, -52),
    (766838725799, 934484258580389246494100978, 934484258580389246494100979, -52),
)
BITS = 224
SCALE = 10**15


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def rotate(x):
    return x[1], x[2], x[0]


def shell():
    priority = {(1, 5, 29): 0, (13, 13, 23): 1}
    sites = sorted((x for x in product(range(30), repeat=3) if dot(x, x) == RADIUS2),
                   key=lambda x: (priority.get(tuple(sorted(x)), 2), x))
    sites.remove(POLE)
    address = {x: i for i, x in enumerate(sites)}
    rotation = [address[rotate(x)] for x in sites]
    edges = []
    # Every live site has its one additional edge to the removed pole.
    degrees = [1] * len(sites)
    require(all(2 * (RADIUS2 - dot(x, POLE)) <= 804 for x in sites), "pole spokes")
    for i, j in combinations(range(len(sites)), 2):
        start, end = sites[i], sites[j]
        chord = 2 * (RADIUS2 - dot(start, end))
        if chord > 804:
            continue
        u = RADIUS2 * (RADIUS2 + dot(POLE, start) + dot(start, end) + dot(end, POLE))
        v = -17 * sum(POLE[k] * (start[(k+1)%3] * end[(k+2)%3]
                                  - start[(k+2)%3] * end[(k+1)%3]) for k in range(3))
        if chord == 200:
            u, v = -u, -v
        edges.append((i, j, chord, u, v))
        degrees[i] += 1
        degrees[j] += 1
    require(len(sites) == 18 and len(edges) == 117, "grounded graph size")
    transport = {}
    for start, end, chord, u, v in edges:
        a = int(chord == 724)
        b = int(chord == 804)
        transport[start, end] = (u, v, a, b)
        transport[end, start] = (u, -v, -a, -b)
    require(all(transport[rotation[i], rotation[j]] == data
                for (i, j), data in transport.items()), "rotation preserves directed edge data")
    require(all(degrees[i] == degrees[j] for i, j in enumerate(rotation)), "rotation preserves degree")
    return sites, rotation, edges, degrees


def profiles(rotation, edges, degrees):
    n = len(degrees)
    omega = acb(-arb(1)/2, arb(3).sqrt()/2)
    columns = acb_mat(n, 3)
    insertion = acb_mat(n, n)
    neutral = fmpz_mat(n, n)
    for i, d in enumerate(degrees):
        neutral[i, i] = d
    for i, j, *_ in edges:
        neutral[i, j] = neutral[j, i] = -1
    # Represent unnormalised columns exactly in the basis 1, omega of Q(omega).
    for column, (prime, seeds) in enumerate(((11, (0, 2)), (17, (9, 10)), (19, (6,)))):
        coeff = fmpz_mat(n, 2)
        for sign, seed in zip((1, -1), seeds):
            site = seed
            for a, b in ((1, 0), (-1, -1), (0, 1)):
                coeff[site, 0] += sign * a
                coeff[site, 1] += sign * b
                site = rotation[site]
            require(site == seed, "three-point orbit")
        require(neutral * coeff == prime * coeff, f"neutral eigenline {prime}")
        norm = arb(3 * len(seeds)).sqrt()
        for i in range(n):
            value = int(coeff[i, 0]) + int(coeff[i, 1]) * omega
            columns[i, column] = value / norm
            if prime == 19:
                insertion[i, i] = -5 * value  # -15 C e_6, with C the projector
    require((columns.conjugate().transpose() * columns).contains(acb_mat(
        [[int(i == j) for j in range(3)] for i in range(3)])), "isometric frame")
    return columns, insertion


def magnetic(edges, degrees, height, charge):
    phases = {chord: acb(0, height * ((1 - arb(chord)/(2*RADIUS2)).acos()
                                    - (1 - arb(244)/(2*RADIUS2)).acos())).exp()
              for chord in (724, 804)}
    h = acb_mat(len(degrees), len(degrees))
    sqrt3 = arb(3).sqrt()
    for i, d in enumerate(degrees):
        h[i, i] = d
    for start, end, chord, u, v in edges:
        berry = acb(u, sqrt3 * v) / arb(u*u + 3*v*v).sqrt()
        transport = berry * phases.get(chord, 1)
        if charge < 0:
            transport = transport.conjugate()
        h[end, start] = -(transport ** abs(charge))
        h[start, end] = h[end, start].conjugate()
    return h


def hardy_sign(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height/2 * arb.pi().log()
    value = (acb(0, theta).exp() * acb(arb(1)/2, height).zeta()).real
    require(value > 0 or value < 0, "strict Hardy Z sign")
    return 1 if value > 0 else -1


def certify_zero(ordinal, low, high, exponent):
    lower, upper = (arb((tick, exponent)) for tick in (low, high))
    counts = [x.zeta_nzeros().unique_fmpz() for x in (lower, upper)]
    require(counts == [ordinal-1, ordinal], f"strip counts at {ordinal}")
    signs = [hardy_sign(x) for x in (lower, upper)]
    require(signs[0] == -signs[1], f"Hardy sign change at {ordinal}")
    # Refine the unique zero by signs, retaining exact dyadic endpoints.
    for _ in range(12):
        middle = (lower + upper)/2
        if hardy_sign(middle) == signs[0]:
            lower = middle
        else:
            upper = middle
    return {"ordinal": ordinal, "input_dyadic": [low, high, exponent],
            "strip_counts": list(map(int, counts)), "hardy_signs": signs,
            "refined_dyadics": [list(map(int, x.man_exp())) for x in (lower, upper)]
            }, lower.union(upper)


def ticks(value, scale=SCALE):
    scaled = value * scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def determinant(left, right, frame, b):
    supports = [i for i in range(frame.nrows()) if b[i, i] != 0]
    require(supports == [6, 7, 8], "insertion support")
    # The rotation character reduces each triple of site rows to its row at e_6.
    factors = [acb_mat([[power[6, j] for j in range(3)]
                        for power in (frame, h * frame, (h*h) * frame)])
               for h in (left, right)]
    reduced_b = 3 * b[6, 6]
    factored = -(reduced_b ** 3) * factors[0].det() * factors[1].det()
    a = left.transpose()
    constant = a*a*b + a*b*right + b*right*right
    linear = a*b + b*right
    transpose = frame.transpose()
    bare = transpose * constant * frame
    modified = transpose * (constant + 7*linear - 4*b) * frame
    require(bare.det().overlaps(factored) and modified.det().overlaps(factored),
            "direct determinants and Krylov factorisation")
    modulus = abs(factored)
    require(modulus > 0, "nonzero determinant")
    return modulus


def decimal_box(center, radius):
    mid, half = arb(center), arb(radius)
    return (mid - half).union(mid + half)


def observation():
    # Antusch, Hinze and Saad arXiv:2510.01312v2, Table 2, 2024 PDG input.
    # Order d, s, b, e, mu, tau. Decimals here include the table's powers of ten.
    columns = {
        "1000": (("0.0000135", "0.0000002"), ("0.000268", "0.000003"),
                 ("0.01401", "0.00009"), ("0.0000028227", "0.0000000006"),
                 ("0.00059465", "0.00000013"), ("0.010101", "0.000002")),
        "1000000000000": (("0.0000075", "0.0000001"), ("0.000150", "0.000002"),
                         ("0.00719", "0.00006"), ("0.0000027978", "0.0000000072"),
                         ("0.00058939", "0.00000152"), ("0.010012", "0.000026")),
        "10000000000000000": (("0.0000065", "0.0000001"), ("0.000129", "0.000002"),
                             ("0.00606", "0.00006"), ("0.0000026935", "0.0000000091"),
                             ("0.00056745", "0.00000192"), ("0.009639", "0.000033")),
    }
    rows = {}
    for scale, data in columns.items():
        central = [arb(center) for center, _ in data]
        boxes = [decimal_box(center, radius) for center, radius in data]
        rows[scale] = {"central_ticks": ticks(prod(central[:3]) / prod(central[3:])),
                       "coordinate_box_ticks": ticks(prod(boxes[:3]) / prod(boxes[3:]))}
    return rows, [decimal_box(center, radius) for center, radius in columns["1000"]]


def one_loop_at_locking_window(low):
    # g_1 in the SU(5) convention. Use the coordinate ranges at 1 TeV.
    g = [decimal_box("0.467453", "0.000027"), decimal_box("0.63811", "0.00003"),
         decimal_box("1.0583", "0.0030")]
    q0 = [x*x for x in g]
    beta = (arb(41)/10, -arb(19)/6, arb(-7))
    loop8 = 8 * arb.pi()**2

    def gauge(i, t):
        return q0[i] / (1 - beta[i] * q0[i] * t / loop8)

    def gauge_down_lower(t):
        return gauge(0, 0)/4 + 9*gauge(1, t)/4 + 8*gauge(2, t)

    up = [decimal_box("0.00000615", "0.00000014"), decimal_box("0.00311", "0.00005"),
          decimal_box("0.8616", "0.0043")]
    s0 = sum(x*x for x in up + low[:3])
    e0 = sum(x*x for x in low[3:])
    e_cap = arb(1)/1000
    s_early = arb(3)/4
    require(s0 < s_early and gauge_down_lower(20) > 9*s_early/2 + e_cap,
            "early quark trace barrier")
    require(e0 * ((3 + 5*e_cap/2)*28/loop8).exp() < e_cap, "lepton trace barrier")
    require(gauge_down_lower(28) > 3 and s_early*((arb(3)/2 + e_cap)*8/loop8).exp() < 1,
            "late quark trace barrier")
    t0, t1 = (arb(v).log() for v in ("7.59e11", "7.63e11"))
    require(20 < t0 and t0 < t1 and t1 < 28 and gauge(0, 28) > 0, "locking window")

    def integrate(i, t):
        return -loop8 / beta[i] * (1 - beta[i] * q0[i] * t / loop8).log()

    i1, i3 = (integrate(i, t0).union(integrate(i, t1)) for i in (0, 2))
    flavor_bounds = (-3*(1+e_cap)*t1/2).union(3*t1/2)
    ratio0 = prod(low[:3]) / prod(low[3:])
    return ratio0 * ((6*i1 - 24*i3 + flavor_bounds) / (2*loop8)).exp()


def main():
    ctx.prec, ctx.threads = BITS, 1
    sites, rotation, edges, degrees = shell()
    frame, b = profiles(rotation, edges, degrees)
    observations, low = observation()
    locking = one_loop_at_locking_window(low)
    rows = []
    for bracket in BRACKETS:
        row, height = certify_zero(*bracket)
        matrices = {q: magnetic(edges, degrees, height, q)
                    for q in sorted({q for pair in CHARGES.values() for q in pair})}
        moduli = {name: determinant(matrices[l], matrices[r], frame, b)
                  for name, (l, r) in CHARGES.items()}
        ratio = moduli["down"] / moduli["charged_lepton"]
        row.update(determinant_modulus_ticks={key: ticks(value) for key, value in moduli.items()},
                   ratio_ticks=ticks(ratio),
                   necessary_one_loop_matching_factor_ticks=ticks(locking / ratio))
        rows.append(row)
    print(json.dumps({"arb_bits": BITS, "flint": __FLINT_VERSION__,
                      "tick_denominator": SCALE, "charges": CHARGES,
                      "grounded_site_order": sites, "zeros": rows,
                      "table_2_msbar_sm_ratio_at_scale_gev": observations,
                      "one_loop_sm_locking_window_ratio_ticks": ticks(locking)}, indent=2))


if __name__ == "__main__":
    main()
