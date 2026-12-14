from collections import deque
from itertools import product
import json

MOD = 25
RET = 12
SEED = (4, 1, 2, 0, 0)
UNITS = [value for value in range(MOD) if value % 5]

def scale(state, unit):
    return tuple(unit * value % MOD for value in state)

def canon(state):
    return min(scale(state, unit) for unit in UNITS)

def step(state, row):
    u, v, z, h, k = state
    t = RET
    s = 1 - t
    if row == 0:
        u, v, z, h, k = s*u+t*h, s*v+t*k, (1-2*t)*z, t*u+s*h, t*v+s*k
    elif row == 1:
        u, v, z, h, k = s*u+t*k, s*v+t*h, (1-2*t)*z, t*v+s*h, t*u+s*k
    else:
        u, v, z, h, k = s*u+t*v, t*u+s*v, z, s*h+t*k, t*h+s*k
    return tuple(value % MOD for value in (u*u+z*z, v*v+z*z, z*(u+v), h*h, k*k))

def read(state):
    u, v, z, h, k = state
    return (10*z - 2*u - 12*v - 7*(h+k)) % MOD

def close(start, normalize):
    seen = {start}
    pending = deque([start])
    while pending:
        state = pending.popleft()
        for row in range(3):
            next_state = normalize(step(state, row))
            if next_state not in seen:
                pending.append(next_state)
                seen.add(next_state)
    return sorted(seen)

def main():
    raw = close(SEED, lambda state: state)
    states = close(canon(SEED), canon)
    assert {canon(state) for state in raw} == set(states)
    indexes = {state: index for index, state in enumerate(states)}
    edges = []
    for state, row in product(states, range(3)):
        successor = step(state, row)
        representative = canon(successor)
        unit = next(unit for unit in UNITS if scale(representative, unit) == successor)
        inverse = pow(unit, -1, MOD)
        assert unit * inverse % MOD == 1
        assert row == 2 or read(successor) != 0
        edges.append((indexes[state], row, indexes[representative], unit, inverse))
    return {"raw_states": len(raw), "unit_orbits": len(states),
            "representatives": states, "edges": edges,
            "seed_index": indexes[canon(SEED)],
            "seed_unit": next(unit for unit in UNITS if scale(canon(SEED), unit) == SEED)}

if __name__ == "__main__":
    print(json.dumps(main(), separators=(",", ":")))
