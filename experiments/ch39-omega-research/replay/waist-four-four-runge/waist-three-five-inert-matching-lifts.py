"""Verify regular signed five-edge lifts on the short-first positive target curve."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


HERE = Path(__file__).resolve().parent
MORDELL = run_path(str(HERE / "waist-three-five-two-prime-mordell.py"))
SOURCE = MORDELL["SCREEN"]
quaternion_product = run_path(str(HERE / "waist-three-six-mod27-allocations.py"))["quaternion_product"]
TURN = (1, 0, 0, 0, 0, -1, 0, 1, 0)
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)
JOINT_IDENTITY = (1, 0, 0, 0), (0, 0, 0, 0)
SIGNS = (-1, 1)
TARGET_SIGNS = ((-1, 1, 1), (1, 1, 1), (1, 1, -1))
ALLOWED = {(0, 0), (2, 13), (3, 0), (7, 4), (7, 15), (11, 5), (16, 2), (18, 7)}


def matrix_product(left, right, prime):
    return tuple(sum(left[row+k]*right[3*k+col] for k in range(3)) % prime
                 for row in (0, 3, 6) for col in range(3))


def transpose(matrix):
    return tuple(matrix[row+3*col] for row in range(3) for col in range(3))


def rotation(edge, prime):
    cosine, sine = edge
    return cosine, -sine % prime, 0, sine, cosine, 0, 0, 0, 1


def frame_and_normals(edges, prime, final_turn=False):
    frame = IDENTITY
    normals = []
    for index, edge in enumerate(edges):
        normals.append(tuple(frame[i] for i in (2, 5, 8)))
        frame = matrix_product(frame, rotation(edge, prime), prime)
        if index+1 < len(edges) or final_turn:
            frame = matrix_product(frame, TURN, prime)
    return frame, normals


def phase_product(left, right, prime):
    a, b = left
    c, d = right
    return (a*c-b*d) % prime, (a*d+b*c) % prime


def phase(edges, signs, prime):
    value = 1, 0
    for (cosine, sine), sign in zip(edges, signs, strict=True):
        value = phase_product(value, (cosine, sign*sine), prime)
    return value


def joint_product(left, right, prime):
    rr = quaternion_product(left[0], right[0])
    ii = quaternion_product(left[1], right[1])
    ri = quaternion_product(left[0], right[1])
    ir = quaternion_product(left[1], right[0])
    return (tuple((a-b) % prime for a, b in zip(rr, ii, strict=True)),
            tuple((a+b) % prime for a, b in zip(ri, ir, strict=True)))


def joint(edges, normals, signs, prime):
    value = JOINT_IDENTITY
    half = pow(2, -1, prime)
    for (c, s), axis, sign in zip(edges, normals, signs, strict=True):
        factor = ((half*(1+c) % prime, *(half*s*x % prime for x in axis)),
                  (-half*sign*s % prime, *(half*sign*(c-1)*x % prime for x in axis)))
        value = joint_product(factor, value, prime)
    return value


def lift_rank(edges, normals, signs, prime):
    columns = [
        (*axis, sign, -sine*prod(edge[0] for i, edge in enumerate(edges) if i != index) % prime)
        for index, ((_, sine), axis, sign) in enumerate(zip(edges, normals, signs, strict=True))
    ]
    return fmpz_mat(columns).det() % prime != 0


def target_data(label, circle_points, prime):
    exact = SOURCE["EXACT"]
    start, end, (incoming, target) = SOURCE["GEOMETRY"](
        MORDELL["ORDER"], MORDELL["MOUNTING"], exact["core"])
    dot, cross = SOURCE["DOT"], SOURCE["CROSS"]
    def reduced(value):
        return MORDELL["residue"](value, prime)

    start, end, incoming, target = (tuple(reduced(x) for x in axis)
                                    for axis in (start, end, incoming, target))
    control, radius = label
    cosine, sine = circle_points[control]

    def divide(a, b):
        return a*pow(b, -1, prime) % prime

    edges, axes, transported = SOURCE["target_geometry"](
        start, end, target, incoming, cosine, sine, radius, divide)
    initial = start, cross(start, incoming), tuple(-x for x in incoming)
    final = end, cross(end, transported), tuple(-x for x in transported)
    transport = tuple(dot(a, b) % prime for a in initial for b in final)
    normals = [tuple(dot(a, axis) % prime for a in initial) for axis in axes]
    edges = tuple((c % prime, s % prime) for c, s in edges)
    return transport, prod(c for c, _ in edges) % prime, edges, normals


def circle(prime):
    points = []
    for t in range(prime):
        inv = pow(1+t*t, -1, prime)
        points.append(((1-t*t)*inv % prime, 2*t*inv % prime))
    points.append((prime-1, 0))
    return points


def residues(label, left, right, circle_points, prime):
    transport, reset, target_edges, target_normals = target_data(label, circle_points, prime)
    targets = defaultdict(list)
    for signs in TARGET_SIGNS:
        readings = phase(target_edges, signs, prime), joint(target_edges, target_normals, signs, prime)
        targets[readings].append(signs)
    matches_found, regular_found = set(), set()
    for prefix, start in left:
        suffix = matrix_product(transpose(prefix), transport, prime)
        for end in right.get(suffix, ()):
            edges = start + end
            if prod(c for c, _ in edges) % prime != reset:
                continue
            obtained, normals = frame_and_normals(edges, prime)
            assert obtained == transport
            for signs in product(SIGNS, repeat=5):
                readings = phase(edges, signs, prime), joint(edges, normals, signs, prime)
                matches = targets.get(readings)
                if not matches:
                    continue
                matches_found.update(matches)
                if all(sine for _, sine in edges) and lift_rank(edges, normals, signs, prime):
                    regular_found.update(matches)
                    if len(regular_found) == len(TARGET_SIGNS):
                        return matches_found, regular_found
    return matches_found, regular_found


def verify_prime(prime, expected):
    seed = 874225, 98960400
    roots = 935, 420, 252
    labels = MORDELL["exact_marked_halves"](prime, Q(748, 1025), Q(3, 5), seed, roots)
    wordlist = circle(prime)
    left = [(frame_and_normals(word, prime, final_turn=True)[0], word)
            for word in product(wordlist, repeat=2)]
    right = defaultdict(list)
    for word in product(wordlist, repeat=3):
        right[frame_and_normals(word, prime)[0]].append(word)
    regular = 0
    for label, half in labels.items():
        matches, nonsingular = residues(label, left, right, wordlist, prime)
        if prime == 59 or half in ALLOWED:
            assert nonsingular == set(TARGET_SIGNS)
            regular += 1
        else:
            assert not matches
    assert regular == expected
    print(f"p={prime}: {regular}/{len(labels)} target classes have regular signed lifts "
          f"with all five sines units, for each of the three target sign triples.", flush=True)


def main():
    verify_prime(19, 8)
    verify_prime(59, 48)


if __name__ == "__main__":
    main()
