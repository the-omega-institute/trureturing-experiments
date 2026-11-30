"""在固定的两条引力曲线下，原壳随零点改变强制的标量谱权。"""
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("ch39-common-color-background.py")))
six = source["six"]


def geometry():
    source["native"]["refresh_geometry"]()
    grids = six["grids"](37257, (632, 804)) + six["grids"](78597, (632, 724, 804))
    heights = range(36, 44)
    ref_locations = [set() for _ in grids]
    targets = {h: [set() for _ in grids] for h in heights}
    coordinates = []
    for g, (scale, far) in enumerate(grids):
        reference = six["spectrum"](scale, 35, far)
        unit = (sum(x.log() for x in reference[:9])/9).exp()
        for h in (35, *heights):
            values = reference if h == 35 else six["spectrum"](scale, h, far)
            assert len(values) == (43 if g < 4 else 37)
            locations = ref_locations[g] if h == 35 else targets[h][g]
            for value in values:
                locations.add(len(coordinates))
                coordinates.append(unit/value)
    return coordinates, ref_locations, targets


def verify():
    coordinates, ref_locations, targets = geometry()
    ordered = sorted(coordinates, key=lambda x: x.mid())
    assert ordered[0] > 0 and all(a < b for a, b in zip(ordered, ordered[1:]))
    total = set(range(len(ordered)))
    all_reference = set.union(*ref_locations)
    all_target = total - all_reference
    assert len(total) == 4212 and len(all_target) == 3744
    for h in targets:
        height_target = set.union(*targets[h])
        excluded = (all_target - height_target)
        # 非活跃位置在约束中是公共项，可以分给任一种标量。
        assert len(excluded) == 3276
        for ref, target in zip(ref_locations, targets[h]):
            charged = (height_target - target) | ref
            neutral = (all_reference - ref) | target
            assert len(charged) == len(neutral) == 468
            assert charged.isdisjoint(neutral) and charged | neutral == total - excluded
            assert len(charged | excluded) == 3744
    print("35 至 43 枚的互异阈值", len(total))
    print("八个目标高度共用的最小总标量权", len(total))
    print("八个高度同时固定规范背景所需的带电、中性权", len(all_target), len(all_reference))
    return ordered


if __name__ == "__main__":
    verify()
