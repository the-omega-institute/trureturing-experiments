"""Verify the one-copy native witness and the orientation contrast."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys


def lag_deficit(word, lag):
    period = len(word)
    mismatches = sum(bit != word[(t + lag) % period] for t, bit in enumerate(word))
    return Fraction(mismatches, period)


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
    native = earlier["K"]
    words = earlier["words"]
    apply, letters = native["apply"], native["LETTERS"]
    i, j, k = earlier["axes"]

    forward = next(index for index, letter in enumerate(letters) if apply(letter, j) == k)
    reverse = next(index for index, letter in enumerate(letters) if apply(letter, k) == j)
    transitions = {(0, 0): 0, (1, 1): 0, (0, 1): forward, (1, 0): reverse}
    specs = [
        ("gate-word", (j if word[0] == 0 else k,
                       [transitions[bit, word[(t + 1) % len(word)]]
                        for t, bit in enumerate(word)]))
        for word in words
    ]
    assert len(words) == 23 and sum(map(len, words)) == 710
    assert native["compile_and_replay"](specs) == 711

    multiply = native["multiply"]
    conjugate = earlier["conjugate"]
    relative = multiply(conjugate(j), k)
    assert relative == tuple(-v for v in i)
    for axis, sign in ((i, 1), (j, -1), (k, -1)):
        assert multiply(multiply(relative, axis), conjugate(relative)) == tuple(
            sign * value for value in axis
        )

    scaling = Fraction(6, 5)
    for lag, row in enumerate(earlier["matrix"], 1):
        expected = [scaling * lag_deficit(word, lag) for word in words]
        assert expected == row
    assert min(weight.lo for weight in earlier["weights"]) > 0
    assert scaling * earlier["mass"] < Fraction(9, 10)
    assert all(lag_deficit(word, 1) > 0 for word in words)

    # In the (i,e) basis the mismatch readout fixes i and negates e.
    # These rationals are cos(theta)^2 at 0, pi/6, and pi/4.
    for q, expected_a, expected_b, expected_error in (
        (Fraction(1), 0, 2, 1),
        (Fraction(3, 4), Fraction(1, 2), Fraction(3, 2), Fraction(1, 2)),
        (Fraction(1, 2), 1, 1, 0),
    ):
        factor_a, factor_b = 2 * (1 - q), 2 * q
        assert (factor_a, factor_b) == (expected_a, expected_b)
        assert (factor_a + factor_b) / 2 == 1
        assert abs(factor_a - 1) == abs(factor_b - 1) == expected_error

    print("711 native rows and first returns verified on the frozen 24-station interval.")
    print("Separate Hopf errors relative to the signed lag: 1, 1/2, and 0 at the three tested tilts.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Use python3 -I -B verify.py JOINT_VERIFIER KERNEL")
    replay(*(Path(value).resolve() for value in sys.argv[1:]))
