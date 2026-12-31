"""Replay the shortest-lift two-axis witness and the sharp one-step bound."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

if not __debug__ or len(sys.argv) != 3:
    raise SystemExit("Use python3 -I -B verify_shortest_lifts.py JOINT_VERIFIER KERNEL")

joint, kernel = (Path(value).resolve() for value in sys.argv[1:])
data = joint.with_name("hopf24-masks.json")
assert sha256(joint.read_bytes()).hexdigest() == (
    "989dfdcbd7411d0b632044ceab2f1772696c1c06f9f8fbbd668ff7f39c9a5a1a"
)
assert sha256(data.read_bytes()).hexdigest() == (
    "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2"
)
sys.argv = [str(joint), str(kernel)]
previous = run_path(str(joint))
words, pairs, axes, dot, rotation = (previous[key] for key in
                                      ("words", "pairs", "axes", "dot", "rotation"))


def relative_rotation(left, right):
    return tuple(tuple(Q(dot(rotation(left, first), rotation(right, second)), 16)
                       for second in axes) for first in axes)


def mismatch(word, lag):
    return Q(sum(bit != word[(t + lag) % len(word)] for t,bit in enumerate(word)), len(word))


# The two selected axis rotations both have the original legal transition and
# ordered guard verified above. Their bit-change average fixes the plane's
# deficit and doubles it on its normal.
chosen = (pairs[1], pairs[2])
for reverse in (False, True):
    left_right = [(b, a) if reverse else (a, b) for a,b,_ in chosen]
    assert all(dot(a, b) == 0 for a,b in left_right)
    matrices = [relative_rotation(a, b) for a,b in left_right]
    for i,j in product(range(3), repeat=2):
        assert sum(matrix[i][j] for matrix in matrices) / 2 == -int(i == j == 2)
assert 2 * sum(map(len, words)) + 1 == 1421
for i in range(23):
    for word,column in zip(words, previous["matrix"][i], strict=True):
        assert Q(6, 5) * mismatch(word, i + 1) == column
assert all(mismatch(word, 1) > 0 for word in words)
assert Q(6, 5) * previous["mass"] < Q(9, 10)

# For each original letter its symmetric part S satisfies
# (S-I)(2S+I)=0. Exact matrix arithmetic includes the identity.
K = previous["K"]
for matrix in K["LETTERS"]:
    symmetric = [[(matrix[i][j] + matrix[j][i]) / Q(2) for j in range(4)] for i in range(4)]
    for i,j in product(range(4), repeat=2):
        assert sum((symmetric[i][k] - int(i == k)) *
                   (2 * symmetric[k][j] + int(k == j)) for k in range(4)) == 0

negative_fraction = sum(weight for a,b,weight in pairs if dot(a, b) < 0)
signed_deficit = sum(weight * (1 - Q(dot(a, b), 4)) for a,b,weight in pairs)
assert (negative_fraction, signed_deficit) == (Q(2, 5), Q(6, 5))
assert 3 * negative_fraction == signed_deficit
print("1,421-row shortest-lift construction. Both in-plane Hopf reads match the signed target.")
print("The negative-step bound is attained at lag one by the native 4,971-row construction.")
