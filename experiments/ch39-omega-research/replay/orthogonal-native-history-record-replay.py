from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    native = run_path(str(Path(__file__).with_name(
        "orthogonal-central-joint-program-readout-replay.py"
    )))
one, axis_i, axis_j, axis_k = native["basis"]
gate = native["gate"]
action = native["action"]
dot = native["dot"]
multiply = native["multiply"]
conjugate = native["conjugate"]
catalogue = tuple(gate(address) for address in range(64))


def scale(factor, quaternion):
    return tuple(factor * entry for entry in quaternion)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def pulse_coefficients(normal, left, right):
    u = (Q(0), *(2 * entry for entry in left[1:]))
    v = (Q(0), *(2 * entry for entry in right[1:]))
    ux = multiply(u, normal)
    b = add(ux, scale(-1, multiply(normal, v)))
    t = scale(-1, multiply(ux, v))
    return normal, b, t


def verify_word(word):
    normal = left_total = right_total = one
    signature = []
    for address in word:
        left, right = catalogue[address]
        x, b, t = pulse_coefficients(normal, left, right)
        signature.append(x[:2] + b[:2] + t[:2])
        for sign in (-1, 1):
            a00 = 1 + sign * x[1]
            a11 = 1 + sign * t[1] / 3
            assert a00 > 0 and a00 * a11 > b[1]**2 / 12
        successor = action(left, right, normal)
        assert dot(normal, successor) == Q(1, 2)
        normal = successor
        left_total = multiply(left, left_total)
        right_total = multiply(right, right_total)
    assert normal == one and left_total == right_total
    return left_total, signature


def check_signed_schedule():
    rows = (
        ((1, 32), (11, 41), axis_i),
        ((1, 19, 32, 50), (1, 19, 50, 32), axis_j),
        ((1, 13, 7, 11), (1, 13, 14, 1), axis_k),
    )
    signal_total = reference_total = one
    differing_bits = differing_pulses = 0
    for signal_word, reference_word, axis in rows:
        signal, signal_signature = verify_word(signal_word)
        reference, reference_signature = verify_word(reference_word)
        assert signal_signature == reference_signature
        assert multiply(conjugate(reference), signal) == scale(-1, axis)
        signal_total = multiply(signal, signal_total)
        reference_total = multiply(reference, reference_total)
        for signal_address, reference_address in zip(signal_word, reference_word):
            key = signal_address ^ reference_address
            differing_bits += bin(key).count("1")
            differing_pulses += int(key != 0)
    assert signal_total == reference_total == one
    assert (differing_pulses, differing_bits) == (6, 12)
    print("PASS: signed axial coefficients match on every pulse, with six differing addresses and 12 differing bits.")


def point_and_signature(normal, left, right, tangential_ratio):
    x, b, t = pulse_coefficients(normal, left, right)
    r = tangential_ratio
    scale_factor = 1 + 3 * r * r
    point = scale(1 / scale_factor, add(x, add(scale(r, b), scale(r * r, t))))
    in_start_frame = multiply(conjugate(normal), point)
    coordinates = in_start_frame[1:]
    largest = max(range(3), key=lambda axis: abs(coordinates[axis]))
    sign_vector = tuple(1 if coordinate > 0 else -1 for coordinate in coordinates)
    guard_sign = sign_vector[largest]
    d = scale(guard_sign, native["basis"][largest + 1])
    e = (Q(0), *(0 if axis == largest else sign_vector[axis] for axis in range(3)))
    de = multiply(d, e)
    v = add(de, scale(-1, d))
    u = add(de, d)
    recovered_left = scale(Q(1, 2), add(one, action(normal, normal, u)))
    recovered_right = scale(Q(1, 2), add(one, v))
    assert recovered_left == left and recovered_right == right
    return in_start_frame, (largest, sign_vector)


def check_observer():
    tetrahedral_normals = {scale(sign, axis)
                          for sign, axis in product((-1, 1), native["basis"])}
    tetrahedral_normals.update(tuple(Q(sign, 2) for sign in row)
                              for row in product((-1, 1), repeat=4))
    assert len(tetrahedral_normals) == 24
    checked = 0
    for normal in tetrahedral_normals:
        guards = []
        endpoints = {}
        for address, (left, right) in enumerate(catalogue):
            endpoint = action(left, right, normal)
            if dot(normal, endpoint) != Q(1, 2):
                continue
            guards.append((left, right))
            assert bin(address).count("1") % 2
            endpoints.setdefault(endpoint, []).append(address)
        assert len(guards) == 24
        assert len(endpoints) == 8
        for aliases in endpoints.values():
            assert len(aliases) == 3
            assert all(bin(a ^ b).count("1") == 4 for a, b in combinations(aliases, 2))
        for r in (Q(1, 4), Q(1, 3), Q(2, 5), Q(3, 7), Q(1, 2), Q(3, 4)):
            poses = [point_and_signature(normal, left, right, r) for left, right in guards]
            assert len({signature for _, signature in poses}) == 24
            f = 2 * r / (1 + 3 * r * r)
            g = 2 * r * r / (1 + 3 * r * r)
            distances = []
            for (a, _), (b, _) in combinations(poses, 2):
                difference = add(a, scale(-1, b))
                distances.append(dot(difference, difference))
            assert min(distances) == min((2 * g)**2, 2 * (f - g)**2)
            checked += len(distances)
    print(f"PASS: all 24 guarded pulses decoded at all 24 native starts, with {checked} exact chord comparisons.")


if __name__ == "__main__":
    check_signed_schedule()
    check_observer()
