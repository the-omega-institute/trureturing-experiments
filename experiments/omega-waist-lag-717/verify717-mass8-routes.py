from collections import Counter
from itertools import product
from pathlib import Path
from re import fullmatch, search

ranges = [(1, 1723), (1724, 4329), (4330, 5000), (5001, 7430),
          (7431, 8500), (8501, 8629), (8630, 10000), (10001, 11603),
          (11604, 12000), (12001, 12434), (12435, 13876)]

def word_masks():
    for ordered in product(range(3), repeat=12):
        d = ordered[::-1]
        if sum(d) != 8:
            continue
        masks = tuple(sum(int(test(x)) << j for j, x in enumerate(d))
                      for test in (lambda x: x > 0, lambda x: x == 2))
        reverse = tuple(int(format(mask, "012b")[::-1], 2) for mask in masks)
        if masks > reverse:
            continue
        if any(sum(max(0, u + v - 2) for u, v in zip(d, d[lag:]))
               > 30 - 4 * min(lag, 7) for lag in range(1, 12)):
            continue
        yield masks

def tail(path):
    return path.read_text().splitlines()[-1]

def number(line, key):
    return int(search(rf"(?:^| ){key}=(\d+)(?: |$)", line)[1])

def split_ok(line):
    assert number(line, "split_survivors") == 0
    match = search(r"\bsplit_max=(None|Some\((\d+)\))", line)
    assert match and (match[2] is None or int(match[2]) < 540)

masks = list(word_masks())
assert len(masks) == 13876
coverage = Counter()
for first, last in ranges:
    stem = f"mass8-route-{first}-{last}"
    route = Path(stem + ".txt").read_text().splitlines()
    assert route[-1] == f"complete mass-eight interval {first} through {last}", stem
    start = first
    largest = 0
    singletons = 0
    for line in route[:-1]:
        if (interval := fullmatch(r"closed interval (\d+) through (\d+)", line)):
            i, j = map(int, interval.groups())
            assert i == start and i <= j <= last
            scan = tail(Path(f"{stem}-scan-{i}.txt"))
            if scan.startswith("m=8 "):
                assert number(scan, "anchor_start") == i - 1
                assert number(scan, "anchor_stop") == j == last
                split_ok(scan)
            else:
                assert scan.startswith("first_residual ")
                assert number(scan, "representative") == j + 1
            coverage.update(range(i, j + 1))
            start = j + 1
            continue
        found = fullmatch(r"closed anchor (\d+) occupied=(\d+) doubled=(\d+)", line)
        assert found
        index, occupied, doubled = map(int, found.groups())
        assert start == index <= last and (occupied, doubled) == masks[index - 1]
        stem_anchor = f"{stem}-anchor-{index}"
        exact_prefix = Path(f"{stem}-scan-{index}.txt")
        if exact_prefix.exists():
            scan = tail(exact_prefix)
        assert scan.startswith("first_residual ")
        assert (number(scan, "representative"), number(scan, "occupied"),
                number(scan, "doubled")) == (index, occupied, doubled)
        bound6 = tail(Path(f"{stem_anchor}-cap6.txt"))
        assert (number(bound6, "anchor_start"), number(bound6, "anchor_stop")) == (index - 1, index)
        split_ok(bound6)
        far7 = tail(Path(f"{stem_anchor}-far7.txt"))
        assert far7.startswith(f"first=Word {{ positive: {occupied}, double: {doubled} }} attained_far=7 ")
        upper = number(far7, "maximum")
        if upper >= 540:
            refined = tail(Path(f"{stem_anchor}-refined.txt"))
            assert refined.startswith(f"first=Word {{ positive: {occupied}, double: {doubled} }} ")
            assert number(refined, "branches") == number(far7, "branches")
            assert number(refined, "remaining") == 0
            upper = number(refined, "maximum")
        assert upper < 540
        largest = max(largest, upper)
        singletons += 1
        coverage[index] += 1
        start = index + 1
    assert start == last + 1
    print(f"{first}-{last} representatives={last-first+1} targeted={singletons} targeted_max={largest}")
assert coverage == Counter({i: 1 for i in range(1, 13877)})
print(f"coverage={len(coverage)} missing=0 duplicated=0")
