"""Test which marked middle sines can vanish on the third-sine numerator divisor."""

from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpz


ROOT = Path(__file__).resolve().parent
SECTION = run_path(str(ROOT / "waist-three-six-third-sine-ramification.py"))
LOCAL = run_path(str(ROOT / "waist-three-six-joint-evaluation.py"))
WORDS = LOCAL["WITNESS"]
SIGNS = {(4, -1): (1, -1, 1), (4, 1): (1, -1, -1),
         (6, -1): (-1, -1, 1), (6, 1): (-1, 1, 1)}


def has_zero_sine(index, middle_sign, prime, first, last, position):
    WORDS["target_data"].__globals__["PRIME"] = prime
    exact = LOCAL["LIFTS"]["fixed_target"](LOCAL["MODEL"], index)
    reset = LOCAL["REDUCE"](exact[3], prime)
    target_frame, target_phase, target_joint = LOCAL["signed_target"](index, prime)
    multiply = WORDS["multiply"]
    transpose = WORDS["transpose"]
    rotation = WORDS["rotation"]
    turn = LOCAL["TURN"]
    sphere = [LOCAL["CIRCLE"](x, prime) for x in range(prime)] + [(prime-1, 0)]
    endpoints = sphere[first], sphere[(-last) % prime]
    after = transpose(multiply(turn, rotation(endpoints[1])))
    tail = multiply(target_frame, after)
    first_turn = multiply(rotation(endpoints[0]), turn)
    first_sign, last_sign, second_sign = SIGNS[index,middle_sign]
    degenerate = ((1, 0), (prime-1, 0))
    third_fourth = ((degenerate, sphere) if position == 3 else (sphere, degenerate))
    for second in sphere:
        first_two = multiply(first_turn, multiply(rotation(second), turn))
        for third, fourth in product(*third_fourth):
            frame_three = multiply(first_two, multiply(rotation(third), turn))
            frame_four = multiply(frame_three, multiply(rotation(fourth), turn))
            fifth_rotation = multiply(transpose(frame_four), tail)
            fifth = fifth_rotation[0], fifth_rotation[3]
            if fifth not in sphere or rotation(fifth) != fifth_rotation:
                continue
            word = endpoints[0], second, third, fourth, fifth, endpoints[1]
            if prod(edge[0] for edge in word) % prime != reset:
                continue
            for eps3, eps4, eps5 in product((-1, 1), repeat=3):
                signs = first_sign, second_sign, eps3, eps4, eps5, -last_sign
                phase = (1, 0)
                for (c, s), sign in zip(word, signs, strict=True):
                    phase = WORDS["phase_product"](phase, (c, sign*s))
                if phase != target_phase:
                    continue
                joint = ((1, 0, 0, 0), (0, 0, 0, 0))
                frame = LOCAL["IDENTITY"]
                for edge, sign in zip(word, signs, strict=True):
                    axis = frame[2], frame[5], frame[8]
                    joint = WORDS["joint_product"](WORDS["joint_factor"](edge, axis, sign), joint)
                    frame = multiply(multiply(frame, rotation(edge)), turn)
                if joint == target_joint:
                    return True
    return False


# Prime, outer pair, and curve/cut Jacobian determinant.
WITNESSES = {
    (4, -1): {3: (19, 9, 15, 16), 4: (19, 8, 13, 15)},
    (4, 1): {3: (19, 2, 15, 12), 4: (19, 7, 13, 6)},
    (6, -1): {3: (31, 6, 18, 22), 4: (47, 2, 21, 24)},
    (6, 1): {3: (43, 23, 35, 30), 4: (23, 12, 4, 9)},
}


def verify():
    mixed = SECTION["MIXED"]
    for target, sign, rows in mixed["COMPONENTS"]["select_components"]():
        sine = SECTION["third_sine_numerator"](target)
        for position, (prime, a, b, expected) in WITNESSES[target, sign].items():
            assert fmpz(prime).is_prime() and prime % 4 == 3
            assert a not in (0, 1, prime-1) and b not in (0, 1, prime-1)
            assert all(mixed["value"](g, a, b) % prime for g in mixed["GRAPHS"])
            fa, fb = SECTION["partials"](rows, a, b, prime)
            ka, kb = SECTION["partials"](sine, a, b, prime)
            assert (fa*kb-fb*ka) % prime == expected
            assert not has_zero_sine(target, sign, prime, a, b, position)
            print(f"Target {target}, middle {sign:+d}: sine {position} is nonzero "
                  f"at the marked transverse cut ({a}, {b}) modulo {prime}.", flush=True)


if __name__ == "__main__":
    verify()
