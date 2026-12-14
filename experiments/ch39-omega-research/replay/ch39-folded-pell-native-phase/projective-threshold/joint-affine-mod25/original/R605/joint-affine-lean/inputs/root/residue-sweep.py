from collections import deque
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).parent))
import count as model

results = []
for residue in range(model.MOD):
    model.RET = residue
    root = model.canon(model.SEED)
    pending = deque([(root, ())])
    discovered = {root}
    witness = None
    while pending and witness is None:
        state, prefix = pending.popleft()
        for row in range(3):
            successor = model.step(state, row)
            word = prefix + (row + 1,)
            if row != 2 and model.read(successor) == 0:
                original = model.SEED
                for symbol in word:
                    original = model.step(original, symbol - 1)
                assert model.read(original) == 0
                witness = word
                break
            normalized = model.canon(successor)
            if normalized not in discovered:
                pending.append((normalized, word))
                discovered.add(normalized)
    results.append({"residue": residue, "states_seen": len(discovered),
                    "shortest_zero_side": witness, "all_sides_nonzero": witness is None})
assert results[12]["all_sides_nonzero"] and results[12]["states_seen"] == 221
print(json.dumps(results))
