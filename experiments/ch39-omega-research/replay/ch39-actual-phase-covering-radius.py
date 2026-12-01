"""Certify continuous L-infinity covering radii of the first 77,152 double clocks."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path

from flint import acb, arb, ctx


PERIOD = 1 << 96
HEIGHT_SCALE = 1 << 80
SLOPE_SCALE = 1 << 144
FROZEN_COUNT = 72152
EXTENSION_COUNT = 5000
HEIGHTS = "ch39-prime-two-zero-heights.u96be"
HEIGHTS_SHA = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
EXTENSION_SHA = "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b"
COVER_SHA = "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"
REFINED_SHA = "f61059d98ea252fae5b8d04ff542773676ffc2401a4e8ba281d4f98401e3e061"
FUNDAMENTAL = (0, PERIOD, 0, PERIOD)
BUCKETS = 32
BUCKET_WIDTH = PERIOD // BUCKETS


def pinned(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"{path}: expected SHA-256 {digest}")
    return raw


def decode_heights(raw, count):
    assert len(raw) == 12 * count
    return [int.from_bytes(raw[i:i + 12], "big") for i in range(0, len(raw), 12)]


def reconstruct_extension():
    last = FROZEN_COUNT + EXTENSION_COUNT
    zeros = acb.zeta_zeros(FROZEN_COUNT + 1, EXTENSION_COUNT)
    heights = [zero.imag for zero in zeros]
    assert len(heights) == EXTENSION_COUNT and all(zero.real == arb(1) / 2 for zero in zeros)
    assert 56000 < heights[0] and all(a < b for a, b in zip(heights, heights[1:]))
    cuts = heights[0].lower() - arb(1) / 1024, heights[-1].upper() + arb(1) / 1024
    assert [int(cut.zeta_nzeros().unique_fmpz()) for cut in cuts] == [FROZEN_COUNT, last]
    codes = [int((height * HEIGHT_SCALE + arb(1) / 2).floor().unique_fmpz()) for height in heights]
    assert all(arb(2 * code, 1).contains(2 * HEIGHT_SCALE * height)
               for code, height in zip(codes, heights, strict=True))
    assert sha256(b"".join(code.to_bytes(12, "big") for code in codes)).hexdigest() == EXTENSION_SHA
    return codes


def clock_centers(heights, extension):
    ctx.prec, ctx.threads = 192, 1
    codes = decode_heights(pinned(heights, HEIGHTS_SHA), FROZEN_COUNT)
    assert 0 < codes[0] and 2 * codes[-1] + 1 < 2 * HEIGHT_SCALE * 56000
    assert arb(56000).zeta_nzeros().unique_fmpz() == FROZEN_COUNT
    if extension is None:
        codes.extend(reconstruct_extension())
    else:
        codes.extend(decode_heights(pinned(extension, EXTENSION_SHA), EXTENSION_COUNT))
    assert all(a < b for a, b in zip(codes, codes[1:]))
    base, a, b = [(1 - arb(chord) / 1734).acos() for chord in (244, 724, 804)]
    slopes = [(angle - base) / (2 * arb.pi()) for angle in (a, b)]
    floors = [int((slope * SLOPE_SCALE).floor().unique_fmpz()) for slope in slopes]
    for floor, old_floor, slope in zip(
        floors, (5196497859748491246312295324, 5898555020299856066413017401), slopes, strict=True
    ):
        assert 0 < floor < floor + 1 < SLOPE_SCALE // 4
        assert floor >> 48 == old_floor
        assert floor < slope * SLOPE_SCALE < floor + 1

    denominator = 2 * HEIGHT_SCALE * SLOPE_SCALE // PERIOD
    centers, error = [], 0
    for code in codes:
        point = []
        for floor in floors:
            lo = (2 * code - 1) * floor // denominator
            upper_product = (2 * code + 1) * (floor + 1)
            hi = -(-upper_product // denominator)
            midpoint = (lo + hi) // 2
            error = max(error, midpoint - lo, hi - midpoint)
            point.append(midpoint % PERIOD)
        centers.append(tuple(point))
    return centers, error, floors


def reflect_boxes(boxes, denominator, count, area_numerator):
    assert len(boxes) == len(set(boxes)) == count
    assert all(0 <= a < b <= denominator // 2 and 0 <= c < d <= denominator
               for a, b, c, d in boxes)
    assert all(max(a, e) >= min(b, f) or max(c, g) >= min(d, h)
               for i, (a, b, c, d) in enumerate(boxes) for e, f, g, h in boxes[:i])
    assert 2 * sum((b - a) * (d - c) for a, b, c, d in boxes) == area_numerator
    boxes += [(denominator - b, denominator - a, denominator - d, denominator - c)
              for a, b, c, d in boxes]
    factor = PERIOD // denominator
    return [tuple(value * factor for value in box) for box in boxes]


def original_boxes(path):
    slab, = json.loads(pinned(path, COVER_SHA).splitlines()[-1])["slabs"]
    assert slab["grid"] == 1024 and slab["strength"] == ["0", "1"]
    boxes = [(x, x + s, y, y + s) for x, y, s in slab["target_partition"]["remaining"]]
    return reflect_boxes(boxes, 1024, 431, 431 * 128)


def refined_boxes(path):
    cover = json.loads(pinned(path, REFINED_SHA).splitlines()[-1])
    assert cover["rectangle_denominator"] == 32768 and cover["strength"] == ["0", "1"]
    assert cover["input_sha256"]["cover.jsonl"] == COVER_SHA
    boxes = [tuple(box) for row in cover["remaining"] for box in row["target_closed_rectangles"]]
    return reflect_boxes(boxes, 32768, 247, 115815 * 32)


class PeriodicCenters:
    def __init__(self, points):
        self.buckets = {}
        for x, y in points:
            key = x // BUCKET_WIDTH, y // BUCKET_WIDTH
            self.buckets.setdefault(key, []).append((x, y))

    def near(self, box, radius):
        left, right, bottom, top = box
        left, right, bottom, top = left - radius, right + radius, bottom - radius, top + radius
        x_buckets = range(left // BUCKET_WIDTH, right // BUCKET_WIDTH + 1)
        y_buckets = range(bottom // BUCKET_WIDTH, top // BUCKET_WIDTH + 1)
        for i, j in product(x_buckets, y_buckets):
            kx, ix = divmod(i, BUCKETS)
            ky, iy = divmod(j, BUCKETS)
            dx, dy = kx * PERIOD, ky * PERIOD
            for x, y in self.buckets.get((ix, iy), ()):
                if left <= x + dx <= right and bottom <= y + dy <= top:
                    yield x + dx, y + dy


class MinimumCover:
    """Range-add tree over the elementary open y intervals."""

    def __init__(self, size):
        self.size = size
        self.minimum = [0] * (4 * size)
        self.added = [0] * (4 * size)

    def add(self, first, last, delta, node, lo, hi):
        if first <= lo and hi <= last:
            self.minimum[node] += delta
            self.added[node] += delta
            return
        mid = (lo + hi) // 2
        left = 2 * node
        if first < mid:
            self.add(first, last, delta, left, lo, mid)
        if mid < last:
            self.add(first, last, delta, left + 1, mid, hi)
        self.minimum[node] = self.added[node] + min(self.minimum[left], self.minimum[left + 1])

    def empty_leaf(self):
        node, lo, hi = 1, 0, self.size
        while hi - lo > 1:
            mid = (lo + hi) // 2
            node *= 2
            if self.minimum[node] <= self.minimum[node + 1]:
                hi = mid
            else:
                node += 1
                lo = mid
        return lo


def sweep(box, points, radius):
    """Return an uncovered point in doubled ticks, or None, and the slab count."""
    left, right, bottom, top = box
    events = [(left, 0, bottom, bottom), (right, 0, bottom, bottom)]
    ys = {bottom, top}
    for x, y in points:
        x0, x1 = max(left, x - radius), min(right, x + radius)
        y0, y1 = max(bottom, y - radius), min(top, y + radius)
        if x0 < x1 and y0 < y1:
            events.extend(((x0, 1, y0, y1), (x1, -1, y0, y1)))
            ys.update((y0, y1))
    ys = sorted(ys)
    ranks = {y: i for i, y in enumerate(ys)}
    tree = MinimumCover(len(ys) - 1)
    previous, slabs = left, 0
    for x, group in groupby(sorted(events), key=lambda row: row[0]):
        if previous < x:
            slabs += 1
            if tree.minimum[1] == 0:
                leaf = tree.empty_leaf()
                return (previous + x, ys[leaf] + ys[leaf + 1]), slabs
        for _, delta, y0, y1 in group:
            if delta:
                tree.add(ranks[y0], ranks[y1], delta, 1, 0, tree.size)
        previous = x
    assert previous == right and tree.minimum[1] == 0
    return None, slabs


def find_radius(boxes, index):
    ceiling = PERIOD // 32
    best, witness = 0, None
    for box in boxes:
        points = list(index.near(box, ceiling))
        gap, _ = sweep(box, points, best)
        if gap is None:
            continue
        lo, hi = best, ceiling
        assert sweep(box, points, hi)[0] is None
        while hi - lo > 1:
            mid = (lo + hi) // 2
            missing, _ = sweep(box, points, mid)
            if missing is None:
                hi = mid
            else:
                lo, gap = mid, missing
        best, witness = hi, gap
    assert witness is not None
    return best, witness


def certify_upper(boxes, index, radius):
    slabs, copies = 0, 0
    for box in boxes:
        points = list(index.near(box, radius))
        gap, count = sweep(box, points, radius)
        assert gap is None, (box, radius, gap)
        slabs += count
        copies += len(points)
    return {"rectangles": len(boxes), "slabs": slabs, "periodic_center_visits": copies}


def witness_distance(witness, centers):
    wx, wy = witness
    period = 2 * PERIOD
    distances = []
    for number, (x, y) in enumerate(centers, start=1):
        dx, dy = abs(wx - 2 * x), abs(wy - 2 * y)
        distances.append((max(min(dx, period - dx), min(dy, period - dy)), number))
    distance = min(dist for dist, _ in distances)
    nearest = [number for dist, number in distances if dist == distance]
    return distance, nearest


def certificate(search_boxes, boxes, centers, index, error):
    nominal_upper, witness = find_radius(search_boxes, index)
    assert any(2 * a <= witness[0] <= 2 * b and 2 * c <= witness[1] <= 2 * d
               for a, b, c, d in boxes)
    sweep_counts = certify_upper(boxes, index, nominal_upper)
    distance, nearest = witness_distance(witness, centers)
    assert 2 * (nominal_upper - 1) < distance <= 2 * nominal_upper
    lower = distance - 2 * error - 1
    upper = 2 * (nominal_upper + error) + 1
    assert 0 < lower < upper < PERIOD
    return {
        "lower": lower, "upper": upper, "empty_closed_square_center": witness,
        "empty_closed_square_radius": lower, "nominal_witness_distance": distance,
        "nominal_nearest_indices": nearest, "nominal_closed_upper_in_grid_ticks": nominal_upper,
        "closed_sweep": sweep_counts,
    }


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions to be enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--heights", type=Path, default=Path(__file__).with_name(HEIGHTS))
    parser.add_argument("--extension", type=Path, help="pinned extension, otherwise rebuild with Arb")
    parser.add_argument("--cover", type=Path, help="pinned original all-strength cover JSONL")
    parser.add_argument("--refined-cover", type=Path, help="pinned refined all-strength cover JSONL")
    args = parser.parse_args()
    centers, error, slopes = clock_centers(args.heights, args.extension)
    index = PeriodicCenters(centers)
    tiles = [(i * BUCKET_WIDTH, (i + 1) * BUCKET_WIDTH, j * BUCKET_WIDTH, (j + 1) * BUCKET_WIDTH)
             for i, j in product(range(BUCKETS), repeat=2)]
    domains = {"torus": certificate(tiles, [FUNDAMENTAL], centers, index, error)}
    for name, path, load in (("original_cover", args.cover, original_boxes),
                             ("refined_cover", args.refined_cover, refined_boxes)):
        if path is not None:
            boxes = load(path)
            domains[name] = certificate(boxes, boxes, centers, index, error)
    packed = b"".join(value.to_bytes(12, "big") for point in centers for value in point)
    print(json.dumps({
        "phase_count": len(centers), "phase_centers_sha256": sha256(packed).hexdigest(),
        "center_grid_denominator": PERIOD, "max_center_error_in_grid_ticks": error,
        "certificate_denominator": 2 * PERIOD, "slope_floors_at_2_to_144": slopes,
        "domains": domains,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
