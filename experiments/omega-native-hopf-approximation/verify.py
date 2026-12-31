"""Check the positive-error example in a plane without rational unit directions."""
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys


def verify_approximate_plane(native, words):
    interval, apply, multiply = (native[key] for key in ("I", "apply", "multiply"))
    letters = native["LETTERS"]

    def sqrt_interval(integer):
        scale = 10**18
        lower = isqrt(integer * scale * scale)
        return interval(Fraction(lower, scale), Fraction(lower + 1, scale))

    sqrt_two, sqrt_three = sqrt_interval(2), sqrt_interval(3)
    pairs = (
        ((0, 64, -72, 81), (-81, 0, -72, -64), (-72, -136, 153), 217, (-1, 1, -1)),
        ((0, 25, 64, 40), (-25, -64, 0, 40), (-15, 40, -24), 49, (-1, -1, 1)),
    )
    squares, normal_squares, specs = [], [], []
    for left, right, numerators, denominator, signs in pairs:
        w = tuple(Fraction(value, denominator) for value in numerators)
        assert sum(value**2 for value in w) == 1
        assert sum(value * sign for value, sign in zip(w, signs, strict=True)) == -1
        norm = sum(value**2 for value in left)
        assert sum(value**2 for value in right) == norm
        conjugate_left = (left[0], *(-value for value in left[1:]))
        relative = multiply(conjugate_left, right)
        assert tuple(Fraction(value, norm) for value in relative) == (0, *w)
        projection = sqrt_two * w[0] - w[1]
        normal = interval(w[0]) + sqrt_two * w[1] + sqrt_three * w[2]
        squares.append(projection * projection / 3)
        normal_squares.append(normal * normal / 6)

        forward = next(index for index, gate in enumerate(letters) if apply(gate, left) == right)
        reverse = next(index for index, gate in enumerate(letters) if apply(gate, right) == left)
        transitions = {(0, 0): 0, (1, 1): 0, (0, 1): forward, (1, 0): reverse}
        for word in words:
            moves = [transitions[bit, word[(t + 1) % len(word)]] for t, bit in enumerate(word)]
            specs.append(("gate-word", ((left, right)[word[0]], moves)))

    low, high = squares
    assert low.hi < Fraction(1, 2) < high.lo
    weight = (interval(Fraction(1, 2)) - low) / (high - low)
    excess = 2 * ((1 - weight) * normal_squares[0] + weight * normal_squares[1])
    assert Fraction("0.96052") < weight.lo <= weight.hi < Fraction("0.96054")
    assert Fraction("0.00000012576") < excess.lo <= excess.hi < Fraction("0.00000012578")
    assert native["compile_and_replay"](specs) == 1421
    print("No-rational-direction plane: first Hopf axis exact, second relative excess < 10^-6.")
    print("All 1,421 rows in the two-direction approximation replayed exactly.")


def replay(joint, kernel):
    expected_hashes = {
        joint: "989dfdcbd7411d0b632044ceab2f1772696c1c06f9f8fbbd668ff7f39c9a5a1a",
        joint.with_name("hopf24-masks.json"):
            "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2",
        kernel: "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c",
    }
    for path, expected in expected_hashes.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path

    sys.argv = [str(joint), str(kernel)]
    earlier = run_path(str(joint))
    words = earlier["words"]
    assert len(words) == 23 and sum(map(len, words)) == 710
    for lag, row in enumerate(earlier["matrix"], 1):
        expected = [
            Fraction(6, 5) * Fraction(
                sum(bit != word[(t + lag) % len(word)] for t, bit in enumerate(word)),
                len(word),
            )
            for word in words
        ]
        assert row == expected
    assert min(weight.lo for weight in earlier["weights"]) > 0
    assert Fraction(6, 5) * earlier["mass"] < Fraction(9, 10)
    verify_approximate_plane(earlier["K"], words)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Use python3 -I -B verify.py JOINT_VERIFIER KERNEL")
    replay(*(Path(value).resolve() for value in sys.argv[1:]))
