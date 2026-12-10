"""Replay the volume roots and the finite-path estimate for a tilted tube."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "radiation-planar-marked-development":
        "9b049698ae319b37c5be83aeba44d78e52ecac502aa45199d1cbf85748efbe27",
    "radiation-curved-volume-clock-obstruction":
        "aabb4952f6f16e403afc0247ab12e3cbe68a5d7d42265be0b1dfee1cc24916b2",
}


def check_sources():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in SOURCES.items():
        path = root / name / "README.md"
        actual = sha256(path.read_bytes()).hexdigest()
        assert actual == digest, f"{path} has SHA-256 {actual}, expected {digest}"


def check_volume_roots():
    count = 0
    speeds = (Q(i, 7) for i in range(-6, 7))
    for velocity, b, sign in product(speeds, (Q(1, 9), Q(2, 5), Q(5, 6)), (-1, 1)):
        slope = (velocity + sign * b) / (1 + sign * velocity * b)
        assert abs(slope) < 1
        denominator = 1 - velocity * slope
        assert denominator > 0
        assert slope - velocity == sign * b * denominator
        assert (1 - velocity**2) * (1 - slope**2) == (1 - b**2) * denominator**2
        count += 1
    for velocity in (Q(-4, 5), Q(4, 5)):
        branch = -1 if velocity > 0 else 1
        assert (velocity + branch * abs(velocity)) / (1 + branch * velocity * abs(velocity)) == 0
        count += 1
    return count


def active_nodes(path, dt, graph, width):
    return sum(abs(j * dt - graph(x)) <= width for j, x in enumerate(path))


def mesh_paths():
    """Split normalized weights, attaching surviving masses to their paths."""
    paths = {(0,): Q(2), (2,): Q(1), (4,): Q(3, 2)}
    for _ in range(7):
        arrivals = {}
        for path, mass in paths.items():
            site = path[-1]
            for step, portion in ((-1, Q(1, 3)), (1, Q(2, 3))):
                next_path = (*path, site + step)
                arrivals[next_path] = mass * portion
        # Receivers keep a prescribed fraction of each incident total.
        paths = {
            path: mass * (Q(2, 3) if path[-1] % 3 == 0 else 1)
            for path, mass in arrivals.items()
        }
        assert sum(paths.values()) <= Q(9, 2)
    return paths


def check_tilted_tubes():
    dt, p0 = Q(9, 10), Q(4, 5)
    margin = dt - p0
    assert 0 < p0 < dt < 1
    paths = mesh_paths()
    cases = 0
    for width, offset, slope in product(
        (Q(1, 10), Q(2, 5), Q(3, 4)), (Q(-2), Q(0), Q(2)), (-p0, Q(0), p0)
    ):
        def graph(x):
            return offset + slope * x

        maximum = 1 + 2 * width / margin
        visits = {}
        for path in paths:
            shifted_times = [j * dt - graph(x) for j, x in enumerate(path)]
            assert all(b - a >= margin for a, b in zip(shifted_times, shifted_times[1:]))
            visits[path] = active_nodes(path, dt, graph, width)
            assert visits[path] <= maximum
            cases += 1
        assert sum(paths[path] * count for path, count in visits.items()) <= Q(9, 2) * maximum
    # At the excluded Courant boundary a path can stay on the same graph indefinitely.
    same_slope = Q(4, 5)
    path = tuple(range(12))
    assert active_nodes(path, same_slope, lambda x: same_slope * x, Q(0)) == len(path)
    return cases + 1


def main():
    check_sources()
    root_cases = check_volume_roots()
    tube_cases = check_tilted_tubes()
    print(f"{root_cases} exact volume-root cases, {tube_cases} finite-path tube cases passed")


if __name__ == "__main__":
    main()
