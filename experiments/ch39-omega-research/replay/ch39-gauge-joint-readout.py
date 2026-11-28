"""Resolve all pairs of centered scale and strong-coupling rectangles."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import ctx

multiplicity = run_path(str(Path(__file__).with_name("ch39-gauge-spectrum-multiplicity.py")))
ladder = multiplicity["ladder"]


def certify_spectrum(index):
    return multiplicity["certify"](index, include_scale=True)


def verify():
    ctx.prec = 192
    indices = (*ladder["FIT"], *ladder["hold"]["HOLD"])
    with ProcessPoolExecutor(max_workers=4) as pool:
        rectangles = {n: tuple(map(ladder["dec"], box))
                      for n, box in zip(indices, pool.map(certify_spectrum, indices))}
    overlaps = [set(), set()]
    for i, j in combinations(sorted(indices), 2):
        for coordinate in (0, 1):
            if rectangles[i][coordinate].overlaps(rectangles[j][coordinate]):
                overlaps[coordinate].add((i, j))
    possible = overlaps[0] & overlaps[1]
    assert len(overlaps[0]) == 11 and len(overlaps[1]) == 6
    assert possible == {(11661, 28325), (11934, 12610), (12207, 12336),
                        (12207, 13699), (12336, 13699), (48067, 95478)}
    left, bottom = ([box[k].lower() for box in rectangles.values()] for k in (0, 1))
    depth = max(sum(a.overlaps(x) and b.overlaps(y) for a, b in rectangles.values())
                for x, y in product(left, bottom))
    witness = (11661, 11934, 12207, 12886, 13291, 19872, 22027, 48067, 58214)
    assert all(pair not in possible for pair in combinations(witness, 2))
    assert depth == 3
    print("strong-only unresolved", len(overlaps[0]), "scale-only unresolved", len(overlaps[1]),
          "both unresolved", sorted(possible), "depth", depth, "disjoint witness", witness)


if __name__ == "__main__":
    verify()
