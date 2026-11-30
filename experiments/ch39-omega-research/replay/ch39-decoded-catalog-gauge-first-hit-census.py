"""在认证的 72152 个高度上计数原规范闭窗的已证根、排除与未判。"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby, product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent


def ranges(seq):
    return [(block[0], block[-1]) for _, rows in groupby(enumerate(sorted(seq)), lambda p: p[1]-p[0])
            if (block := [n for _, n in rows])]


def longest(seq):
    return max(ranges(seq), key=lambda ab: (ab[1]-ab[0], -ab[0]))


def geometry():
    source = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
    domain = set()
    for width, group in source["BOXES"].items():
        for i, j in group:
            for a, b in ((i, j), ((-i-width) % 256, (-j-width) % 256)):
                domain.update(product(range(a, a+width), range(b, b+width)))
    # 六组闭方格是 ch39-cyclic-wilson-gauge-fibers.py 已逐组全窗排除的输入。
    excluded = set()
    for xs, ys in ((range(4), range(13, 16)), (range(13, 16), range(4)),
                   (range(2), range(141, 144)), (range(2), range(112, 115)),
                   (range(13, 16), range(127, 129)), (range(112, 115), (255, 0))):
        for i, j in product(xs, ys):
            excluded.update(((i, j), (255-i, 255-j)))
    assert len(excluded) == 96
    return domain, excluded


def catalog(model, codes):
    domain, excluded = geometry()
    tau = 2*arb.pi()
    angles = {}
    old = set()
    for n, code in enumerate(codes, 1):
        h = arb(2*code, 1)/2**81
        turns = [h*model[k]/tau for k in ("a", "b")]
        cells = []
        for t in turns:
            value = 256*t
            k = int(value.floor().unique_fmpz())
            assert k < value < k+1
            cells.append(k % 256)
        if tuple(cells) in domain:
            old.add(n)
            if tuple(cells) not in excluded:
                angles[n] = tuple((t-t.floor())*tau for t in turns)
    assert len(old) == 3996 and len(angles) == 3895
    return angles


def phase_boxes(model, codes, angles):
    tau = 2*arb.pi()
    def actual(n):
        h = arb(2*codes[n-1], 1)/2**81
        return tuple(model[k]*h for k in ("a", "b"))
    boxes = [(actual(10594), ".008", True), (actual(10593), ".001", False),
             (actual(48067), ".006", True), (actual(48068), ".006", True),
             (tuple((arb(k)+arb(1)/2)*tau/2**24 for k in (16491493, 154265)), ".001", True)]
    boxes += [((a*arb.pi(), b*arb.pi()), ".008", False) for a, b in product(range(2), repeat=2)]
    result = {False: set(), True: set()}
    for center, radius, positive in boxes:
        for sign in (-1, 1):
            for n, xy in angles.items():
                difference = []
                for x, c in zip(xy, center):
                    gap = (x-sign*c)/tau
                    nearest = int((gap+arb(1)/2).floor().unique_fmpz())
                    difference.append(abs((gap-nearest)*tau))
                bound = difference[0].max(difference[1])
                if bound < arb(radius):
                    result[positive].add(n)
                else:
                    assert bound > arb(radius)
    return result


def first_root(codes, angles):
    decade = run_path(str(ROOT / "ch39-charged-unification-decade.py"))
    charged = decade["charged"]
    model = charged["equal"]["shell"]()[0]
    ref = charged["spectra"](model, 35)
    tested = {}
    for n in sorted(angles):
        height = arb(2*codes[n-1], 1)/2**81
        target = charged["phase_spectra"](model, model["phases"](height))
        tables = [r+12*t for r, t in zip(ref, target)]
        boxes = []
        def certify(levels, w, ell):
            box = decade["branches"]["root_box"](
                levels, w.mid().str(16, radius=False), ell.mid().str(16, radius=False), 117)
            assert box[0].contains(w) and box[1].contains(ell)
            boxes.append(box)
            return box
        exc, hit = decade["classify"](tables, None, certify_small=certify)
        assert bool(boxes) == bool(hit) and len(boxes) <= 1
        tested[n] = bool(boxes)
        print("首段逐枚原窗检查", n, exc, hit, flush=True)
        if boxes:
            w, ell = boxes[0]
            assert arb("-.4310") < w < arb("-.4309")
            assert arb("2.73e15") < 1000*ell.exp() < arb("2.74e15")
            print("首个交点的 w 与能标", w.str(12), (1000*ell.exp()).str(12), flush=True)
            break
    assert list(tested) == [4, 11, 14, 33, 36] and sum(tested.values()) == 1
    return tested


def evaluate_group(items):
    """先用全谱对数投影排除，余下相位交原全窗分类。"""
    area = run_path(str(ROOT / "ch39-joint-gauge-chiral-index-area.py"))
    gauge = area["gauge"]
    tower, square, charges = gauge["tower"], gauge["square"], gauge["charges"]
    model, reference = square["geometry"](acb.zeta_zero(35).imag)
    ctx.prec = 160
    degree = 9
    from flint import acb_mat
    values = {n: [] for n, _ in items}
    local_bands = {}
    for q in charges:
        base, moving = tower["fixed_and_moving"](model, q)
        for i, j, _, _ in moving:
            base[i, i] += 1
            base[j, j] += 1
        lows = [arb(20)] * degree
        highs = [arb(0)] * degree
        for n, code in items:
            angles = model["phases"](arb(2*code, 1)/2**81)
            powers = (angles[724]**q, angles[804]**q)
            mat = acb_mat(base)
            for i, j, axis, phase in moving:
                mat[i, j] = phase * powers[axis]
                mat[j, i] = mat[i, j].conjugate()
            levels = tower["ordered_eigenvalues"](mat)
            low = [((x-arb(".00007"))/arb("1.001")).lower() for x in levels]
            high = [x.upper() for x in levels]
            assert all(0 < a <= b for a, b in zip(low, high))
            lows = [min(a, b) for a, b in zip(lows, low)]
            highs = [max(a, b) for a, b in zip(highs, high)]
            values[n].append(sum(a.union(b).log() for a, b in zip(low, high)))
        local_bands[q] = list(zip(lows, highs))
    with patch.dict(gauge["compensated_boxes"].__globals__, {"cuts": (arb(0),), "parts": 8, "steps": 256}):
        constants, weights = gauge["compensated_boxes"](reference, local_bands)
    surviving = []
    for n, code in items:
        scores = [6*gauge["dot"](w, values[n]) for w in weights]
        if any(all((offset+s).contains(0) for offset, s in zip(row, scores)) for row in constants[0]):
            surviving.append((n, code))
    return surviving


def precise_case(item):
    n, code = item
    decade, model, reference = NATIVE
    charged = decade["charged"]
    h = arb(2*code, 1)/2**81
    target = charged["phase_spectra"](model, model["phases"](h))
    tables = [r + 12*t for r, t in zip(reference, target)]
    boxes = []
    def certify(levels, w, ell):
        box = decade["branches"]["root_box"](
            levels, w.mid().str(16, radius=False), ell.mid().str(16, radius=False), 117)
        assert box[0].contains(w) and box[1].contains(ell)
        boxes.append(box)
        return box
    excluded, hit = decade["classify"](tables, None, certify_small=certify)
    assert excluded + hit > 0 and len(boxes) == int(bool(hit))
    return n, bool(hit)


def initialize_worker():
    global NATIVE
    decade = run_path(str(ROOT / "ch39-charged-unification-decade.py"))
    ctx.prec = 192
    model = decade["charged"]["equal"]["shell"]()[0]
    reference = decade["charged"]["spectra"](model, 35)
    NATIVE = decade, model, reference


def collect_case(item):
    try:
        return precise_case(item)
    except (AssertionError, ArithmeticError, ValueError) as error:
        return item[0], (type(error).__name__, str(error))


def complete(angles, codes, unknown, workers):
    buckets = {}
    for n in sorted(unknown):
        x, y = angles[n]
        # 同时反号保持各荷的谱，按最近的四分之一圈对称分区。
        if x > arb.pi():
            x, y = 2*arb.pi()-x, 2*arb.pi()-y
        key = tuple(int((2*v/arb.pi()+arb(1)/2).floor().unique_fmpz()) for v in (x, y))
        buckets.setdefault(key, []).append((n, codes[n-1]))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        groups = list(pool.map(evaluate_group, buckets.values()))
    survivors = sorted(item for group in groups for item in group)
    print("按实角谱与全窗投影分组剩余", len(survivors), [(k, len(g)) for k, g in zip(buckets, groups)], flush=True)
    hits, failed = [], []
    with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker) as pool:
        for count, (n, yes) in enumerate(pool.map(collect_case, survivors), 1):
            if isinstance(yes, tuple):
                failed.append((n, yes))
                print("需重新核验", n, yes, flush=True)
            elif yes:
                hits.append(n)
            if count % 128 == 0:
                print("原全窗编号已分类", count, "目前最后编号", n, "其中命中", len(hits), flush=True)
    print("逐号输出的新命中和未决编号", hits, failed, flush=True)
    assert not failed
    return set(hits)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="继续分类全部剩余候选")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    model = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
    table = run_path(str(ROOT / "ch39-tripled-clock-height-decoding.py"))
    codes = table["read_catalog"]()
    ctx.prec = 192
    angles = catalog(model, codes)
    sets = phase_boxes(model, codes, angles)
    print("根方盒匹配", sorted(sets[True]), "无根盒匹配", len(sets[False]), flush=True)
    ref = run_path(str(ROOT / "ch39-finite-prime-character-labels.py"))["hits"]
    positives = sets[True] | ref
    negatives = sets[False] | (set(range(10001, 13001)) - ref)
    certified = first_root(codes, angles)
    positives.update(n for n, hit in certified.items() if hit)
    negatives.update(n for n, hit in certified.items() if not hit)
    assert positives <= angles.keys() and positives.isdisjoint(negatives)
    possible = set(angles) - negatives
    zero = set(range(1, len(codes)+1)) - possible
    print("已证命中、无根、未判；命中数上界", len(positives), len(zero), len(possible-positives), len(possible))
    for label, seq in (("连续已证有根", positives), ("连续已证无根", zero),
                       ("连续允许有根", possible), ("连续尚无已证命中", set(range(1, len(codes)+1))-positives)):
        print(label, longest(seq))
    print("最长候选阳性段", sorted(ranges(possible), key=lambda ab: ab[0]-ab[1])[:10])
    if args.all:
        positives.update(complete(angles, codes, possible - positives, args.workers))
        zeros = set(range(1, len(codes)+1)) - positives
        print("全部有根编号", sorted(positives), flush=True)
        print("全目录命中、无根、连续命中和连续无根", len(positives), len(zeros),
              longest(positives), longest(zeros), flush=True)


if __name__ == "__main__":
    main()
