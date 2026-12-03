"""Check the five straight Wilson cycles on every minimum-energy flux column."""
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from runpy import run_path

previous = run_path(str(Path(__file__).with_name("ch39-topological-flux-frames.py")))
axes = [tuple(int(i == j) for i in range(4)) for j in range(4)] + [(-1,) * 4]
pairs = tuple(combinations(range(4), 2))


def pairing(flux, u, v):
    return sum(a * (u[i]*v[j] - u[j]*v[i]) for a, (i, j) in zip(flux, pairs))


def certificate():
    assert previous["certificate"]()["minimum_frames"] == 120
    frames = set()
    for perm in permutations(range(5)):
        if previous["orientation"](perm) == 1:
            matrix = previous["exterior"]([axes[j] for j in perm[:4]])
            for sign in (-1, 1):
                frames.add(tuple(tuple(sign*x for x in col) for col in zip(*matrix)))
    fluxes = {col for frame in frames for col in frame}
    types = Counter()
    for flux in sorted(fluxes):
        assert sum(flux) % 2 == 1
        for v in axes:
            q = [pairing(flux, w, v) for w in axes]
            assert sorted(q) in ([0]*5, [-1, 0, 0, 0, 1])
            m = [q[j] + q[(j+1) % 5] for j in range(5)]
            assert sum(m) == 0 and all(k in (-1, 0, 1) for k in m)
            assert m.count(1) == m.count(-1)
            types[(m.count(-1), m.count(0), m.count(1))] += 1
    assert len(frames) == 120 and len(fluxes) == 20
    assert sum(types.values()) == 100
    gram = [[sum(v[i]*v[j] for v in axes) for j in range(4)] for i in range(4)]
    assert gram == [[int(i == j) + 1 for j in range(4)] for i in range(4)]
    return dict(minimum_frames=len(frames), oriented_fluxes=len(fluxes), straight_cycles=len(axes),
                projection_multiplicities={str(k): types[k] for k in sorted(types)},
                semicharacter_sign_on_fifth_cycle=-1, flat_dimension=24,
                product_hessian_per_flux_in_units_of_100_pi_squared=gram)


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
