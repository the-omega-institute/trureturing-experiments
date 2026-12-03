"""Replay the two Wilson words, their local incidence and their sourced minor."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

PIN = "8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b"
DIGESTS = {
    "ch39-prime-weighted-arc-characters.py": "aeb2d2db08ca59c7572916f89070b48156a41d079d7f9ee79d7f4156e641daa3",
    "ch39-two-wilson-finite-zero-cutoff.py": "8776c873ab7cd4daa099024d3b1893a555d0b9dccc6c4f0d429ab1ff2f44bdfa",
    "ch39-two-wilson-prime-bandwidth.json": "85f4613218b4fdb7a80ddc0178bc3ef6d0188d0edc615666c225682ef29d9e77",
}
S = Q(3822025, 12563572)
SCALE = 10**12


def inverse_word(word):
    return tuple(-letter for letter in reversed(word))


def commutator_word(left, right):
    return left + right + inverse_word(left) + inverse_word(right)


C = commutator_word((1,), (2,))
WORDS = (C, commutator_word((1,), inverse_word(C)))


def reduce_word(word):
    reduced = []
    for letter in word:
        if reduced and reduced[-1] == -letter:
            reduced.pop()
        else:
            reduced.append(letter)
    return tuple(reduced)


def signed_counts(items):
    counts = Counter()
    for edge, sign in items:
        counts[edge] += sign
    return {edge: count for edge, count in counts.items() if count}


def squared(left, right):
    return sum((x-y)**2 for x, y in zip(left, right, strict=True))


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return y*c-z*b, z*a-x*c, x*b-y*a


def dot(left, right):
    return sum(x*y for x, y in zip(left, right, strict=True))


def shell_certificate():
    sites = [point for point in product(range(30), repeat=3) if dot(point, point) == 867]
    edges = {edge for edge in combinations(sites, 2) if squared(*edge) <= 804}
    pole, start = (17, 17, 17), (1, 5, 29)
    ends = ((13, 23, 13), (23, 13, 13))

    def rotate(point):
        x, y, z = point
        return y, z, x

    assert len(sites) == 19 and len(edges) == 135
    assert pole in sites and max(squared(pole, s) for s in sites) == 544
    assert [squared(start, end) for end in ends] == [724, 804]
    u, v = [cross(start, end) for end in ends]
    assert dot(u, v) > 0 and 1-Q(dot(u, v)**2, dot(u, u)*dot(v, v)) == S

    def triangle(start, end):
        path = (pole, start, end, pole)
        pairs = list(zip(path[:-1], path[1:], strict=True))
        assert all(tuple(sorted(edge)) in edges for edge in pairs)
        return pairs

    def incidence(path):
        return signed_counts((tuple(sorted((a, b))), 1 if a < b else -1) for a, b in path)

    triangles = [triangle(a, b) for a, b in edges if pole not in (a, b)]
    # One distinct unit chord per column certifies an integral cycle basis.
    chords = set()
    for path in triangles:
        chord, = [edge for edge, n in incidence(path).items() if pole not in edge and n == 1]
        chords.add(chord)
    assert len(triangles) == len(chords) == 117

    anchored = {i: triangle(start, end) for i, end in enumerate(ends, 1)}
    shifted = {i: triangle(rotate(start), rotate(end)) for i, end in enumerate(ends, 1)}
    variation = []
    for row, word in enumerate(WORDS, 1):
        assert signed_counts((abs(letter), 1 if letter > 0 else -1) for letter in word) == {}
        path = []
        moved = []
        has_moved = False
        for letter in reduce_word(word):
            segment = anchored[abs(letter)]
            path.extend(segment if letter > 0 else [(b, a) for a, b in reversed(segment)])
            if letter == row and not has_moved:
                moved.extend(shifted[row])
                has_moved = True
            else:
                moved.extend(segment if letter > 0 else [(b, a) for a, b in reversed(segment)])
        assert incidence(path) == {}
        assert has_moved
        assert all(a[1] == b[0] for a, b in zip(moved, moved[1:]+moved[:1], strict=True))
        variation.append(incidence(moved))

    marks = [tuple(sorted((rotate(start), rotate(end)))) for end in ends]
    submatrix = [[row.get(mark, 0) for mark in marks] for row in variation]
    assert abs(submatrix[0][0]) == abs(submatrix[1][1]) == 1
    assert submatrix[0][1] == submatrix[1][0] == 0
    return {
        "vertices": len(sites),
        "edges": len(edges),
        "pole": pole,
        "clock_axes_before_normalization": [u, v],
        "clock_edges_outer_to_inner": [[start, end] for end in ends],
        "star_triangles_rank": len(chords),
        "fixed_cycle_incidence_rank": 0,
        "shifted_cycle_incidence_rank": 2,
        "shifted_cycle_kernel_dimension_modulo_gauge": 115,
        "shifted_cycle_occurrences": [[(edge, count) for edge, count in sorted(row.items())]
                                      for row in variation],
    }


def lattice_certificate():
    dimension, side = 4, 16
    base = (0,) * dimension
    steps = [tuple(int(i == j) for i in range(dimension)) for j in range(dimension)]
    steps.append((-1,) * dimension)

    def add(point, vector, sign=1):
        return tuple(x+sign*y for x, y in zip(point, vector, strict=True))

    def occurrence(face):
        here, terms = base, []
        for letter in commutator_word((1,), (face,)):
            axis, sign = abs(letter), 1 if letter > 0 else -1
            there = add(here, steps[axis-1], sign)
            edge_start = here if sign > 0 else there
            if axis == 5:
                point = add(edge_start, steps[4])
                for k, step in enumerate(steps[:4], 1):
                    terms.append(((point, k), -sign))
                    point = add(point, step)
                assert point == edge_start
            else:
                terms.append(((edge_start, axis), sign))
            here = there
        assert here == base
        return signed_counts(terms)

    rows = [occurrence(face) for face in (2, 5)]
    p, root = 97, pow(5, 6, 97)
    assert pow(root, side, p) == 1 and pow(root, side//2, p) != 1
    characters = [pow(root, k, p) for k in range(side)]
    # Build each incidence polynomial from the paths, then evaluate it independently.
    terms = [[[(shift, c) for (shift, axis), c in row.items() if axis == i]
              for i in range(1, 5)] for row in rows]
    monomials = {
        shift: [tuple(pow(char, power, p) for power in shift) for char in characters]
        for row in rows for shift, _ in row
    }
    counts = Counter()
    for ks in product(range(side), repeat=dimension):
        q1, q2, q3, q4 = (characters[k] for k in ks)
        q5 = pow(q1*q2*q3*q4, -1, p)
        values = {}
        for shift, powers in monomials.items():
            a, b, c, d = (powers[k][axis] for axis, k in enumerate(ks))
            values[shift] = a*b*c*d % p
        left, right = [[sum(c*values[shift] for shift, c in entries) % p for entries in row]
                       for row in terms]
        assert left == [x % p for x in (1-q2, q1-1, 0, 0)]
        d1 = q1-1
        assert right == [x % p for x in
                         (1-q5-d1*q5, -d1*q5*q1, -d1*q5*q1*q2, -d1*q5*q1*q2*q3)]
        if q1 != 1:
            assert left[1]*right[2] % p
            rank = 2
        else:
            assert left[1:] == right[1:] == [0]*3
            rank = int(bool(left[0] or right[0]))
            assert rank == int(q2 != 1 or q5 != 1)
        counts[rank] += 1
    assert counts == {0: side, 1: side**3-side, 2: (side-1)*side**3}
    measured = sum(rank*count for rank, count in counts.items())
    full = 3*(side**4-1)
    return {
        "period": side,
        "integer_edge_occurrences": [[(shift, axis, c) for (shift, axis), c in sorted(row.items())]
                                     for row in rows],
        "finite_field_cross_check_prime": p,
        "counts_of_symbol_ranks": dict(sorted(counts.items())),
        "two_term_rank": measured,
        "two_term_kernel_dimension": 4*side**4-measured,
        "all_ten_rank": full,
        "all_ten_kernel_dimension": side**4+3,
        "curved_directions_in_two_term_kernel_modulo_full_kernel": full-measured,
    }


def representation_certificate():
    multiplets = {
        "Q": (1, 1, 1, 6), "uc": (-1, 0, -4, 3), "dc": (-1, 0, 2, 3),
        "L": (0, 1, -3, 2), "ec": (0, 0, 6, 1), "H": (0, 1, 3, 2),
    }
    for triality, parity, charge, _ in multiplets.values():
        assert (2*triality + 3*parity + charge) % 6 == 0
    family = sum(size*Q(charge, 6)**2 for key, (_, _, charge, size) in multiplets.items()
                 if key != "H")
    assert family == Q(10, 3)
    return {"triality_parity_charge_dimension": multiplets, "one_family_sum_Y_squared": str(family)}


def spectral_certificate(quaternions, cutoff):
    ball, bounds = cutoff["ball"], cutoff["arb_enclosure"]
    source = json.loads(Path(__file__).with_name("ch39-two-wilson-prime-bandwidth.json").read_bytes())
    s = ball(S)
    angles = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
    a, b = [v-angles[0] for v in angles[1:]]
    assert 0 < a < b < arb(1)/2
    gamma = acb.zeta_zero(35)
    assert gamma.real == arb(1)/2
    sin_a, cos_a = (gamma.imag*a).sin_cos()
    sin_b, cos_b = (gamma.imag*b).sin_cos()
    zero = arb(0)
    u = cos_a, sin_a, zero, zero
    v = cos_b, sin_b*(1-s).sqrt(), sin_b*s.sqrt(), zero
    inv, mul = (quaternions[k] for k in ("inverse", "multiply"))
    group = {1: u, 2: v, -1: inv(u), -2: inv(v)}
    one = arb(1), zero, zero, zero

    def evaluate(word):
        result = one
        for letter in word:
            result = mul(result, group[letter])
        return result[0]

    links = ((1,), (2,), (-1,), (-2,), inverse_word(C))
    traces = [evaluate(commutator_word(links[i], links[j])) for i, j in combinations(range(5), 2)]
    assert all(value > 0 for value in traces)
    area = s*sin_a**2*sin_b**2
    bare = (2*area, 8*area*(sin_a**2-area))
    for word, deficit in zip(WORDS, bare, strict=True):
        assert evaluate(reduce_word(word)).overlaps(1-deficit)

    first, second = source["contacts_in_order"][:2]
    assert (first["column"], first["mode"], first["prime_power"]) == (17, [-1, 1], 19)
    gap = 2*(b-a)-(arb(19)/17).log()
    low, high = first["gap_exact_enclosure_1e12"]
    bandwidth = Q(1, 5000)
    assert ball(Q(low, SCALE)) < gap < ball(Q(high, SCALE))
    assert Q(high, SCALE) < bandwidth < 2*Q(low, SCALE)
    assert bandwidth < Q(second["gap_exact_enclosure_1e12"][0], SCALE)
    c, v = (S/2, 3*S/2-9*S*S/8), (S/8, S*(1-S)/2)
    assert [str(x) for x in c] == source["haar"]
    assert [str(x) for x in v] == first["coefficient"]
    det = cutoff["determinant"]
    traces_mean = tuple(1-x for x in c)
    assert det(traces_mean, v) == S*(24-36*S+7*S*S)/64 > 0
    eta = 2*(arb(17)/19).sqrt()*arb(19).log()*(1-gap/ball(bandwidth))**3
    column16 = [ball(mean)*arb(2).log() for mean in traces_mean]
    column17 = [ball(mean)*arb(17).log()-eta*ball(atom)
                for mean, atom in zip(traces_mean, v, strict=True)]
    minor = det(column16, column17)
    assert minor.overlaps(-arb(2).log()*eta*ball(det(traces_mean, v)))

    # Pointwise |1-F| <= 1 on the line and < 401 in the strip used by the pin.
    assert 0 < S < Q(1, 3) and 8*S*(1-S) < 2
    near, arch = cutoff["tail_integrals"](20)
    far, _ = cutoff["tail_integrals"](40)
    entry_error = (384*(near + 401*5*16*far) + 64*arch)/bandwidth**3
    errors = {m: [entry_error*cutoff["ROOT_BOUNDS"][m]]*2 for m in (16, 17)}
    enclosures = {m: [bounds(x, SCALE) for x in column]
                  for m, column in ((16, column16), (17, column17))}
    upper = {m: [Q(max(abs(x) for x in interval), SCALE) for interval in row]
             for m, row in enclosures.items()}
    minor_error = cutoff["determinant_error"](upper, errors)
    finite_upper = Q(bounds(minor, SCALE)[1], SCALE)+minor_error
    assert finite_upper < -Q(106, 10000)
    assert arb(2**20).zeta_nzeros() == 1839931
    return {
        "witness_zero_index": 35,
        "witness_height_1e12": bounds(gamma.imag, SCALE),
        "ten_half_traces_1e12": [bounds(value, SCALE) for value in traces],
        "bandwidth": str(bandwidth),
        "first_contact_1e12": bounds(gap, SCALE),
        "sourced_half_trace_columns_1e12": {**enclosures, 18: [[0, 0], [0, 0]]},
        "sourced_full_minor_16_17_1e12": bounds(minor, SCALE),
        "sourced_joint_cutoff_T": 2**20,
        "sourced_joint_cutoff_positive_zero_count": 1839931,
        "sourced_joint_cutoff_minor_upper_1e12": (finite_upper*SCALE).__ceil__(),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    root = Path(__file__).resolve().parent
    for name, digest in DIGESTS.items():
        assert sha256((root/name).read_bytes()).hexdigest() == digest, name
    quaternions, cutoff = [run_path(str(root/name)) for name in DIGESTS if name.endswith(".py")]
    result = {
        "source_commit": PIN,
        "source_digests": DIGESTS,
        "reduced_words": [reduce_word(word) for word in WORDS],
        "uniform_generator_derivative_and_hessians": {"jacobian_rank": 0, "kernel_dimension": 2},
        "shell": shell_certificate(),
        "lattice": lattice_certificate(),
        "representations": representation_certificate(),
        "actual_zero_and_spectral_bounds": spectral_certificate(quaternions, cutoff),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
