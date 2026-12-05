"""Compare all valuation-two three-edge target residues with five-edge replies."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
EXACT = run_path(str(ROOT / "waist-independent-return.py"))
FIXED = run_path(str(ROOT / "waist-three-five-fixed-scan.py"))
GAUSS = run_path(str(ROOT / "waist-three-six-dyadic-phase-positions.py"))
DOT, CROSS = EXACT["dot"], EXACT["cross"]
TURN, JOINT_IDENTITY = GAUSS["TURN"], GAUSS["IDENTITY_JOINT"]
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)
MODULUS = 32
JOINT_MODULUS = MODULUS // 2


def reduce(value, modulus):
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def circle(modulus):
    pairs = [(n, 1) for n in range(2 * modulus)]
    pairs.extend((1, d) for d in range(0, 2 * modulus, 2))
    result = set()
    for n, d in pairs:
        divisor = 2 if n % 2 and d % 2 else 1
        inverse = pow((n*n+d*d)//divisor, -1, modulus)
        result.add((((d*d-n*n)//divisor)*inverse % modulus,
                    ((2*n*d)//divisor)*inverse % modulus))
    assert len(result) == modulus
    return sorted(result)


def frame_product(left, right):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % MODULUS
                 for row in (0, 3, 6) for col in range(3))


def phase_product(left, right):
    a, b = left
    c, d = right
    return (a*c-b*d) % MODULUS, (a*d+b*c) % MODULUS


def frames(edges, terminal_turn):
    frame = IDENTITY
    normals = []
    for edge_index, (c, s) in enumerate(edges, 1):
        normals.append(tuple(frame[i] for i in (2, 5, 8)))
        frame = frame_product(frame, (c, -s, 0, s, c, 0, 0, 0, 1))
        if edge_index < len(edges) or terminal_turn:
            frame = frame_product(frame, TURN)
    return frame, normals


@lru_cache(maxsize=8192)
def joint_product(left, right):
    multiply = GAUSS["quaternion_product"]
    rr, ii = multiply(left[0], right[0]), multiply(left[1], right[1])
    ri, ir = multiply(left[0], right[1]), multiply(left[1], right[0])
    return (tuple((a-b) % JOINT_MODULUS for a, b in zip(rr, ii, strict=True)),
            tuple((a+b) % JOINT_MODULUS for a, b in zip(ri, ir, strict=True)))


def joint_in_frame(frame, joint):
    return tuple((q[0], *(sum(frame[row+k]*q[k+1] for k in range(3)) % JOINT_MODULUS
                         for row in (0, 3, 6))) for q in joint)


def phase_and_joint(edges, normals, signs):
    phase, joint = (1, 0), JOINT_IDENTITY
    for (c, s), normal, sign in zip(edges, normals, signs, strict=True):
        divisor = 2 if c % 2 else 1
        real = ((1+c)//divisor, *(s*x//divisor for x in normal))
        imag = (-sign*s//divisor, *(sign*(c-1)*x//divisor for x in normal))
        factor = tuple(x % JOINT_MODULUS for x in real), tuple(x % JOINT_MODULUS for x in imag)
        phase = phase_product(phase, (c, sign*s))
        joint = joint_product(factor, joint)
    return phase, joint


def reply_halves(first_index, size, terminal_turn):
    edges = [edge for edge in circle(MODULUS) if edge[0] % 2 or edge[0] % 8 == 4]
    table = defaultdict(lambda: defaultdict(set))
    for word in product(edges, repeat=size):
        positions = tuple(i for i, (c, _) in enumerate(word, first_index) if c % 2 == 0)
        if len(positions) > 1:
            continue
        frame, normals = frames(word, terminal_turn)
        reset = prod(c for c, _ in word) % MODULUS
        for signs in product((-1, 1), repeat=size):
            phase, joint = phase_and_joint(word, normals, signs)
            table[frame][phase].add((positions, reset, joint))
    return table


def target_words(h, w, nu, precision):
    # The only possible even last cosine has valuation two. Two extra bits
    # keep the reduced middle cosine and sine determined in that chart.
    points = circle(precision)
    by_sine = defaultdict(list)
    for c, s in points:
        by_sine[s].append(c)
    h, w, nu = (reduce(value, precision) for value in (h, w, nu))
    words = set()
    for c, s in points:
        x, k = (h*c+w*s) % precision, (h*s-w*c) % precision
        if c*x % 8 != 4:
            continue
        for last_c in by_sine[k]:
            for middle_c, middle_s in points:
                if (last_c*middle_c-x) % precision or (last_c*middle_s+nu) % precision:
                    continue
                word = (c, s), (middle_c, middle_s), (last_c, k)
                words.add(tuple((u % MODULUS, v % MODULUS) for u, v in word))
    return sorted(words)


def possible_positions(frame, phase, reset, joint, left, right):
    positions = set()
    for prefix_frame, by_phase in left.items():
        suffix_frame = frame_product(GAUSS["transpose"](prefix_frame), frame)
        suffixes = right.get(suffix_frame, {})
        for (a, b), prefixes in by_phase.items():
            suffix_phase = phase_product((a, -b), phase)
            for prefix, suffix in product(prefixes, suffixes.get(suffix_phase, ())):
                first, first_reset, first_joint = prefix
                last, last_reset, last_joint = suffix
                if len(first) + len(last) != 1 or first_reset*last_reset % MODULUS != reset:
                    continue
                if joint_product(joint_in_frame(prefix_frame, last_joint), first_joint) == joint:
                    positions.update(first + last)
    return tuple(sorted(positions))


def mounting_results(case, left, right):
    order, mounting, angle, orientation, last_cosine = case
    start, end, (reply, target) = FIXED["direct"]["geometry"](order, mounting, EXACT["core"])

    def basis(normal):
        return start, CROSS(start, normal), tuple(-entry for entry in normal)

    h, w, nu = (DOT(end, direction) for direction in (start, CROSS(start, target), target))
    change = tuple(reduce(DOT(a, b), MODULUS) for a in basis(reply) for b in basis(target))
    change_inverse = GAUSS["transpose"](change)
    remove_turns = frame_product(TURN, TURN)
    words = target_words(h, w, nu, 4 * MODULUS)
    assert words == target_words(h, w, nu, 8 * MODULUS)
    assert 32 == len(words)

    # Check the moving-frame convention against the pinned rational path.
    c, s = EXACT["cosine_sine"](orientation * angle)
    path, cosines = EXACT["return_path"](start, end, target, angle, orientation, last_cosine)
    transported = EXACT["transport"](path, reply)
    assert cosines == (c, (h*c+w*s)/last_cosine, last_cosine)
    sines = s, -nu/last_cosine, h*s-w*c
    fixed_word = tuple((reduce(c, MODULUS), reduce(s, MODULUS))
                       for c, s in zip(cosines, sines, strict=True))
    if order == Q(3, 14):
        assert fixed_word[0][0] % 2 == 1
    else:
        assert (fixed_word[0][1] + fixed_word[2][1]) % 16 != 0
    fixed_frame, fixed_normals = frames(fixed_word, terminal_turn=False)
    assert fixed_word in words
    assert fixed_normals == [
        tuple(reduce(DOT(direction, CROSS(a, b))/sine, MODULUS) for direction in basis(target))
        for a, b, sine in zip(path[:-1], path[1:], sines, strict=True)
    ]
    final = end, CROSS(end, transported), tuple(-entry for entry in transported)
    fixed_transport = tuple(reduce(DOT(a, b), MODULUS) for a in basis(reply) for b in final)
    assert fixed_transport == frame_product(
        frame_product(change, frame_product(fixed_frame, remove_turns)), change_inverse)

    results = {}
    for word in words:
        target_frame, normals = frames(word, terminal_turn=False)
        transport = frame_product(frame_product(change, frame_product(target_frame, remove_turns)),
                                  change_inverse)
        reset = prod(c for c, _ in word) % MODULUS
        assert reset % 8 == 4
        for signs in product((-1, 1), repeat=3):
            phase, joint = phase_and_joint(word, normals, signs)
            positions = possible_positions(transport, phase, reset, joint_in_frame(change, joint),
                                           left, right)
            results[word, signs] = positions
    return results


def main():
    left = reply_halves(1, 2, terminal_turn=True)
    right = reply_halves(3, 3, terminal_turn=False)
    for case in FIXED["CASES"]:
        order, mounting, *_ = case
        results = mounting_results(case, left, right)
        short_first = order == Q(3, 14)
        count = Counter(results.values())
        expected = {(3, 5): 128, (1, 3, 5): 128} if short_first else {
            (3, 5): 192, (1, 3, 5): 64}
        assert count == expected
        for (word, _), positions in results.items():
            (c1, s1), (c2, _), (c3, s3) = word
            if short_first:
                first_allowed = c1 % 2 == 0
            else:
                assert c2 % 8 == 4 and c3 % 2 == 1 and prod((c1, c2, c3)) % 16 == 12
                first_allowed = (s1 + s3) % 16 == 0
            assert positions == ((1, 3, 5) if first_allowed else (3, 5))
        print(f"{order}, mounting {mounting:+}: {count[(3, 5)]} signed target residues allow "
              f"only 3 and 5, and {count[(1, 3, 5)]} also allow 1.", flush=True)


if __name__ == "__main__":
    main()
