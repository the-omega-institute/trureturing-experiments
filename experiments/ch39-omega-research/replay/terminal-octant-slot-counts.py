from collections import Counter
from itertools import product

slots = {
    "S": ("M",) + ("S",) * 7,
    "M": (None, "M") + ("S",) * 6,
}
frames = tuple(product(range(8), repeat=2))
counts = Counter()
for depth in range(3):
    for words in product(frames, repeat=depth + 1):
        state, arrivals = "S", ""
        for frame_index, (u, v) in enumerate(words):
            child = slots[state][u]
            state = None if child is None else slots[child][v]
            if state is None:
                if frame_index == depth:
                    counts[arrivals] += 1
                break
            arrivals += state

assert counts == {"": 1, "S": 55, "M": 72,
                  "SS": 3025, "SM": 3960, "MS": 384, "MM": 504}
assert counts["SM"] + counts["MS"] == 4344
print(dict(sorted(counts.items())))
