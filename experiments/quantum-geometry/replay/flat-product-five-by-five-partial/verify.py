"""Replay the exact R117 cost triangles and refine the R116 midpoint partition."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from multiprocessing import get_context

from support import enclosure

BANDS = (Q(0), Q(1, 2), Q(3, 4), Q(7, 8), Q(15, 16), Q(31, 32), Q(1))
AXES = (0, 2, 4)
OUTER_AXES = (4, 0, 2)
OUTER_DEPTH = 5
COST_DEPTH = 13
FAMILY = "R115_untouched"
FLOOR = Q(1, 10**12)


def complementary_paths(paths, prefix=""):
    if not paths:
        return [prefix]
    if paths == [prefix]:
        return []
    result = []
    for child in (prefix + "0", prefix + "1"):
        result.extend(complementary_paths([p for p in paths if p.startswith(child)], child))
    return result


@lru_cache(maxsize=131072)
def integer_maxima(address):
    # Reconstruct closed simplex vertices with integer barycentric coordinates.
    vertices = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for digit in address:
        a, b, c = vertices
        ab, bc, ca = [tuple(u + v for u, v in zip(x, y)) for x, y in ((a, b), (b, c), (c, a))]
        doubles = [tuple(2 * x for x in v) for v in vertices]
        vertices = ((doubles[0], ab, ca), (ab, doubles[1], bc),
                    (ca, bc, doubles[2]), (ab, bc, ca))[int(digit)]
    scale = 1 << len(address)
    assert all(sum(v) == scale and min(v) >= 0 for v in vertices)
    return tuple(Q(max(column), scale) for column in zip(*vertices))


def support_on_box(bounds, grid, eta):
    sl, _, tl, th, rl, rh = (Q(endpoint, grid) for endpoint in bounds)
    assert 0 < tl < th < rl < rh and th + rh < 1
    assert eta + 3 * sl**2 + Q(43, 2000) - min(th, 2 * th - rl) < 0
    result = enclosure(bounds, eta)
    assert result is not None and result[0] == "projector-support"
    epsilon, margin = result[1]
    assert 0 <= epsilon < 2
    return epsilon, margin


def verify_box(task):
    index, path, bounds, layers, grid, eta = task
    epsilon, margin = support_on_box(bounds, grid, eta)
    count = 0
    minimum = None
    for lo, hi, addresses in zip(BANDS[:-1], BANDS[1:], layers, strict=True):
        assert addresses and addresses == sorted(set(addresses))
        assert all(len(p) <= COST_DEPTH and set(p) <= set("0123") for p in addresses)
        assert all(not b.startswith(a) for a, b in zip(addresses, addresses[1:]))
        assert sum(4**(COST_DEPTH - len(p)) for p in addresses) == 4**COST_DEPTH
        lower, upper = epsilon * lo, epsilon * hi
        count += len(addresses)
        for address in addresses:
            value = margin(*(upper * x for x in integer_maxima(address)), lower)
            assert value is not None and value > FLOOR, (index, path, address, value)
            row = (value, index, path, str(lo), address)
            if minimum is None or row < minimum:
                minimum = row
    return count, minimum


def verify_probe(source, probe, excluded, grid, eta):
    parent, microbox = tuple(probe["open_endpoints"]), tuple(probe["microbox_endpoints"])
    assert any(tuple(bounds) == parent and family == "R115_open_original_probe_1"
               for bounds, _, family in source)
    assert all(parent[i] <= microbox[i] < microbox[i + 1] <= parent[i + 1] for i in AXES)
    # A common face is allowed. The selected microbox interior remains in the residual.
    assert all(any(b[i + 1] <= microbox[i] or microbox[i + 1] <= b[i] for i in AXES)
               for b in excluded)
    epsilon, margin = support_on_box(microbox, grid, eta)
    x, y, z = map(Q, probe["cost_coordinates_on_outward_simplex"])
    assert (x, y, z) == (0, 1, 0)
    # Use the same lower total-cost bound as the inherited R116 probe.
    value = margin(epsilon * x, epsilon * y, epsilon * z, epsilon * Q(3, 4))
    assert Q(probe["new_enclosure_margin"]) < value < 0
    return str(value)


def refine(source, cert, geometry_pin, grid, eta, split, volume, workers, probe):
    assert cert["r116_geometry_sha256"] == geometry_pin["sha256"]
    assert cert["grid"] == grid and Q(cert["threshold"]) == 19 + eta
    assert cert["bands"] == list(map(str, BANDS))
    rows = cert["rows"]
    indices = [row[0] for row in rows]
    assert indices and indices == sorted(set(indices))
    selected = {i: (bounds, parent) for i, (bounds, parent, family) in enumerate(source)
                if family == FAMILY}
    selected_indices = set(indices)
    remaining = [(tuple(b), family) for i, (b, _, family) in enumerate(source)
                 if i not in selected_indices]
    excluded = set()
    tasks = []
    counts = Counter(whole_parents=0, partial_parents=0)

    def descendant(bounds, path):
        for depth, digit in enumerate(path):
            bounds = split(bounds, OUTER_AXES[depth % len(OUTER_AXES)])[int(digit)]
        return bounds

    for index, endpoints, parent, records in rows:
        assert type(index) is int and selected[index] == (endpoints, parent)
        bounds = tuple(endpoints)
        paths = [path for path, _ in records]
        assert paths and paths == sorted(set(paths))
        assert all(len(path) <= OUTER_DEPTH and set(path) <= set("01") for path in paths)
        assert all(not b.startswith(a) for a, b in zip(paths, paths[1:]))
        open_paths = complementary_paths(paths)
        counts["partial_parents" if open_paths else "whole_parents"] += 1
        closed_children = []
        for path, layers in records:
            child = descendant(bounds, path)
            assert child not in excluded
            excluded.add(child)
            closed_children.append(child)
            tasks.append((index, path, child, layers, grid, eta))
        open_children = [descendant(bounds, path) for path in open_paths]
        assert sum(map(volume, closed_children + open_children)) == volume(bounds)
        remaining.extend((child, FAMILY) for child in open_children)

    # The parent partition and prefix-free subdivisions establish disjoint interiors.
    old_volume = sum(volume(b) for b, _, _ in source)
    closed_volume = sum(map(volume, excluded))
    new_volume = sum(volume(b) for b, _ in remaining)
    assert old_volume == closed_volume + new_volume
    family_volume = sum(volume(b) for b, _ in selected.values())
    probe_margin = verify_probe(source, probe, excluded, grid, eta)

    count = 0
    minimum = None
    with get_context("spawn").Pool(workers) as pool:
        for local_count, local_minimum in pool.imap_unordered(verify_box, tasks):
            count += local_count
            if minimum is None or local_minimum < minimum:
                minimum = local_minimum
    root_volume = grid**3 // 8
    report = {
        **counts,
        "parents_with_closures": len(rows),
        "newly_closed_leaves": len(excluded),
        "newly_closed_integer_volume": closed_volume,
        "cost_triangles": count,
        "remaining_box_count": len(remaining),
        "source_family_box_count": len(selected),
        "source_family_integer_volume": family_volume,
        "minimum_margin": [str(minimum[0]), *minimum[1:]],
        "removed_fraction_of_r116_family": str(Q(closed_volume, family_volume)),
        "removed_fraction_of_r116_remainder": str(Q(closed_volume, old_volume)),
        "removed_fraction_of_root": str(Q(closed_volume, root_volume)),
        "updated_remaining_fraction_of_root": str(Q(new_volume, root_volume)),
    }
    return excluded, remaining, report, probe_margin
