"""Exact four-period example separating adjacent from pairwise shortest lifts."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_adjacent_only.py KERNEL")

kernel = Path(sys.argv[1]).resolve()
assert sha256(kernel.read_bytes()).hexdigest() == (
    "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c"
)
source = kernel.read_text()
definitions, marker, _ = source.partition("\nfor center, specs,")
assert marker
frozen = {}
exec(compile(definitions, str(kernel), "exec"), frozen)
multiply, apply = (frozen[name] for name in ("multiply", "apply"))


def negative(q):
    return tuple(-entry for entry in q)


def conjugate(q):
    return (q[0], *negative(q[1:]))


def rotate(q, axis):
    return multiply(multiply(q, axis), conjugate(q))


def dot(x, y):
    return sum(a * b for a,b in zip(x, y, strict=True))


one = (1, 0, 0, 0)
i, j, k = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
cycles = ((one, i, negative(one), i),
          (one, j, negative(one), j),
          (one, i, k, j))
weights = (Q(1, 4), Q(1, 4), Q(1, 2))

specs = []
for cycle in cycles:
    assert all(dot(cycle[t], cycle[(t + 1) % len(cycle)]) == 0 for t in range(4))
    gates = [next(index for index, letter in enumerate(frozen["LETTERS"])
                  if apply(letter, q) == cycle[(t + 1) % len(cycle)])
             for t,q in enumerate(cycle)]
    specs.append(("gate-word", (cycle[0], gates)))
assert frozen["compile_and_replay"](specs) == 13


def mixture_deficit(observation, lag):
    return sum(weight * sum(1 - dot(observation(cycle[t]),
                                    observation(cycle[(t + lag) % len(cycle)]))
                            for t in range(4)) / 4
               for weight,cycle in zip(weights, cycles, strict=True))


for lag in (1, 2, 3, 4):
    expects = int(lag != 4)
    assert mixture_deficit(lambda x: x, lag) == expects
    assert mixture_deficit(lambda x: rotate(x, i), lag) == expects
    assert mixture_deficit(lambda x: rotate(x, j), lag) == expects
assert dot(cycles[0][0],cycles[0][2]) == -1
print("Three native four-period cycles give signed and two Hopf lag deficits (1, 1, 1, 0).")
