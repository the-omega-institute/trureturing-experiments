"""Replay the fixed 48/352 four-port PPT certificate with exact arithmetic."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, lcm
from pathlib import Path

D = 5
N = D**2
INDICES = range(N)
ENTRIES = tuple(product(INDICES, repeat=2))
PAIRS = tuple(combinations(range(D), 2))
SIGNS = (-1, 1)
MASK_DIGEST = "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
DATA_DIGEST = "26115dbcd37c3af1ac3e8aef8db420c90cab3549180613e13de5477a44de1491"
WITNESS_DIGEST = "5e864ea36f8c97a23c26d0922edd3ac7ad626626466f427d29f43008f692aac1"
RAW_FLOOR = Q(9, 10**11)
CAP = Q(176400000001, 50000000000000)
REFERENCE = {
    (1, 24): -1, (2, 23): 1, (3, 22): -1, (4, 21): 1,
    (6, 19): -1, (7, 18): -1, (8, 17): 1, (9, 16): 1,
    (11, 19): 1, (12, 18): 1, (13, 17): -1, (14, 16): -1,
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def matrix(entry):
    return [[entry(i, j) for j in INDICES] for i in INDICES]


def transpose_bob(m):
    return matrix(lambda i, j: m[D*(i//D) + j%D][D*(j//D) + i%D])


def inner(a, b):
    return sum(a[i][j]*b[i][j] for i, j in ENTRIES)


def compact_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def read_witness():
    path = Path(__file__).with_suffix(".json")
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == DATA_DIGEST, "portable seed or anchor data changed")
    data = json.loads(raw)
    seed = data["seed"]
    rows, base = seed["upper_triangle"], seed["denominator"]
    check(base == 10**15 and [len(row) for row in rows] == list(range(N, 0, -1)),
          "seed triangle dimensions or denominator")
    mean = Q(sum(row[0] for row in rows), N*base)
    b = matrix(lambda i, j: Q(rows[min(i, j)][abs(i-j)], base) - mean*(i == j))
    p = matrix(lambda i, j: REFERENCE.get((min(i, j), max(i, j)), 0))
    check(inner(p, p) == 24 and sum(p[i][i] for i in INDICES) == 0, "sphere reference")
    delta = matrix(lambda i, j: b[i][j] - p[i][j])
    norm2 = inner(delta, delta)
    check(norm2 > 0, "nonzero sphere secant")
    scale = -2*inner(p, delta)/norm2
    a = matrix(lambda i, j: p[i][j] + scale*delta[i][j])
    denom = lcm(*(a[i][j].denominator for i, j in ENTRIES))
    integer_a = matrix(lambda i, j: a[i][j].numerator*(denom//a[i][j].denominator))
    encoded = {
        "denominator": denom,
        "upper_triangle": [row[i:] for i, row in enumerate(integer_a)],
    }
    check(sha256(compact_json(encoded).encode()).hexdigest() == WITNESS_DIGEST,
          "reconstructed triangle differs from R157")
    return integer_a, denom, data["anchor_even_pair"]


def traded_mask():
    def edges(labels):
        return {tuple(map(int, label)) for label in labels.split()}

    cycle_a = edges("01 12 23 34 04")
    cycle_b = edges("02 12 13 34 04")
    rectangles = (
        {(a, (0, 1)) for a in cycle_a}
        | {(a, (2, 3)) for a in cycle_a & cycle_b}
        | {(a, (2, 4)) for a in cycle_a - cycle_b}
        | {(a, (3, 4)) for a in cycle_b - cycle_a}
    )
    mask = {(a, b, s, t) for (a, b), s, t in product(rectangles, SIGNS, SIGNS)}
    for trade in ("01 01 24 02 14", "12 01 23 02 13",
                  "23 01 24 04 12", "34 01 23 03 12"):
        a, b, c, d, e = (tuple(map(int, edge)) for edge in trade.split())
        remove = {(a, edge, -1, t) for edge, t in product((b, c), SIGNS)}
        add = {(a, edge, -1, t) for edge, t in product((d, e), SIGNS)}
        check(remove <= mask and not (add & mask), "mask trade support")
        mask.difference_update(remove)
        mask.update(add)
    digest = sha256(compact_json(sorted(mask)).encode()).hexdigest()
    check(len(mask) == 48 and digest == MASK_DIGEST, "registered wide mask")
    return mask


def leading_determinants(pencil):
    """Bareiss pivots are successive leading minors of the integer pencil."""
    previous = 1
    pivots = []
    for k in INDICES:
        pivot = pencil[k][k]
        check(pivot > 0, f"nonpositive leading determinant at order {k+1}")
        tail = range(k+1, N)
        for i, j in product(tail, repeat=2):
            term = pivot*pencil[i][j] - pencil[i][k]*pencil[k][j]
            quotient, remainder = divmod(term, previous)
            check(remainder == 0, f"inexact Bareiss division at order {k+1}")
            pencil[i][j] = quotient
        pivots.append(pivot)
        previous = pivot
    return pivots


def check_state(a, gamma, denominator):
    shift = 1 - RAW_FLOOR
    counts = []
    for m in (a, gamma):
        check(all(m[i][j] == m[j][i] for i, j in ENTRIES), "matrix symmetry")
        check(sum(m[i][i] for i in INDICES) == 0, "trace of centered matrix")
        energy = inner(m, m)
        check(energy == 24*denominator**2, "centered energy")
        check(Q(N*denominator**2 + energy, (N*denominator)**2) == Q(49, 625),
              "trace-one purity")
        # Clear the common positive denominator in (1-floor) I + m/denominator.
        pencil = matrix(lambda i, j: shift.denominator*m[i][j]
                        + shift.numerator*denominator*(i == j))
        counts.append(len(leading_determinants(pencil)))
    check(transpose_bob(gamma) == a, "Bob partial transpose is an involution")
    return counts


def check_even_minor(a, gamma, anchor_pair):
    # The anchor's (4,14) and (0,10) even entries share a positive
    # scale with this primitive integer pair from the original triangle.
    anchor_1, anchor_2 = anchor_pair
    check(gcd(anchor_1, anchor_2) == 1, "primitive even anchor projection")
    value_1 = a[4][14] + gamma[4][14]
    value_2 = a[0][10] + gamma[0][10]
    minor = anchor_1*value_2 - anchor_2*value_1
    # This squared minor is a positive summand in the full Gram determinant.
    check(minor != 0, "R157 witness has collinear even part")
    return 1 if minor > 0 else -1


def check_ports(a, gamma, denominator):
    mask = traded_mask()
    ports = tuple(product(PAIRS, PAIRS, SIGNS, SIGNS))
    check(len(set(ports)) == 400 and mask <= set(ports), "port enumeration")
    effect4 = matrix(lambda i, j: 0)
    total = 0
    scores = []
    widths = {1: [], 2: []}
    for port in ports:
        rows, columns, s, t = port
        cells = [D*i+j for i, j in product(rows, columns)]
        signs = (1, t, s, s*t)
        numerator = gamma_numerator = 0
        for i, j in product(range(4), repeat=2):
            u, v = cells[i], cells[j]
            sign = signs[i]*signs[j]
            effect4[u][v] += sign
            numerator += sign*a[u][v]
            gamma_numerator += sign*gamma[u][v]
        check(numerator == gamma_numerator, f"partial transpose reading at {port}")
        deviation = Q(numerator, 4*N*denominator)
        p = Q(1, N) + deviation
        check(0 < p < 1, f"projector probability at {port}")
        weight = 1 if port in mask else 2
        check(abs(deviation) < CAP/weight, f"strict projective interval at {port}")
        check(abs(p/16 - Q(1, 400)) < CAP/(16*weight), f"strict POVM interval at {port}")
        widths[weight].append(abs(deviation))
        scores.append(weight*deviation)
        total += p

    check(effect4 == matrix(lambda i, j: 64*(i == j)), "projectors sum to 16 I")
    check(total == 16 and total/16 == 1, "probability normalization")
    counts = [len(widths[weight]) for weight in (1, 2)]
    check(counts == [48, 352], "wide/narrow partition")
    width = max(map(abs, scores))
    expected = Q(13578245076075938098845409907419, 3848708921777109187768732646235675)
    check(width == expected and width < CAP, "R157 exact width and strict bound")
    tick = 3528000000012029198710081699
    check(Q(tick, 10**30) < width < Q(tick+1, 10**30), "directed width enclosure")
    binding = [i for i, score in enumerate(scores) if abs(score) == width]
    check(binding == [126] and scores[126] == width, "unique positive binding port")
    return {
        "interval_tests_each_normalization": len(ports),
        "wide_narrow_counts": counts,
        "mask_sha256": MASK_DIGEST,
        "projective_sum": str(total),
        "povm_sum": str(total/16),
        "max_projective_deviation_wide": str(max(widths[1])),
        "max_projective_deviation_narrow": str(max(widths[2])),
        "exact_projective_width": str(width),
        "strict_projective_cap": str(CAP),
        "strict_margin": str(CAP-width),
        "binding_port_zero_based": binding[0],
        "binding_port": ports[binding[0]],
        "binding_deviation_sign": 1,
    }


def main():
    a, denominator, anchor_pair = read_witness()
    gamma = transpose_bob(a)
    counts = check_state(a, gamma, denominator)
    sign = check_even_minor(a, gamma, anchor_pair)
    result = check_ports(a, gamma, denominator)
    result.update(
        trace="1", purity="49/625", shifted_leading_determinants=counts,
        raw_pencil_floor=str(RAW_FLOOR), physical_eigenvalue_floor=str(RAW_FLOOR/N),
        anchor_even_minor_sign=sign, even_gram_determinant_positive=True,
        reconstructed_witness_sha256=WITNESS_DIGEST,
    )
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
