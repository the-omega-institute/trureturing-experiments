"""Certify complete conditional fibers of both curvature signs with perturbed exterior edges."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx, fmpq

geometry = run_path(str(Path(__file__).with_name("ch39-regge-shape-support.py")))
FACES = geometry["FACES"]
PROFILES = geometry["PROFILES"]
WIDTH = fmpq(1, 10**8)
CHANGE = arb_mat([[-1] * 4] + [[int(i == j) for j in range(4)] for i in range(4)])


def simplex(t, parity, profile):
    lengths, amplitude = PROFILES[profile]
    free = (0, 3) if parity == 1 else (1, 4)
    edges = [[arb(0) for _ in range(5)] for _ in range(5)]
    max_lower = t.lower()
    for i, j in combinations(range(5), 2):
        base = lengths[j-i-1] * (1 + amplitude*parity*((-1)**i + (-1)**j))
        edge = t if (i, j) == free else arb(base, WIDTH)
        edges[i][j] = edges[j][i] = edge
        max_lower = max(max_lower, edge.lower())
    gram = arb_mat([[(edges[0][i] + edges[0][j] - edges[i][j])/2 for j in range(1, 5)]
                    for i in range(1, 5)])
    det = gram.det()
    if 16*det < max_lower**4:
        return None
    if not det > 0:
        return False
    try:
        normals = CHANGE * gram.inv() * CHANGE.transpose()
    except ZeroDivisionError:
        return False
    score = arb(0)
    for i, j, a, b, c, valence in FACES:
        x, y, z = edges[a][b], edges[a][c], edges[b][c]
        area = (4*x*y - (x+y-z)**2).sqrt()/4
        cosine = -normals[i, j] / (normals[i, i]*normals[j, j]).sqrt()
        if not -1 < cosine < 1:
            return False
        score += area*(2*arb.pi()/valence - cosine.acos())
    return score, det.sqrt()/24


def verify(profile, target):
    # The fixed-edge maximum is < 2. The one-free-edge fatness bound gives
    # t < (49/32)*2 < 4. Use exactly representable dyadic endpoints.
    todo = [(arb(0), arb(4))]
    kept = excluded = 0
    while todo:
        left, right = todo.pop()
        mid = (left + right)/2
        t = arb(mid, (right-left)/2)
        pair = [simplex(t, parity, profile) for parity in (1, -1)]
        if None in pair:
            excluded += 1
            continue
        if all(isinstance(item, tuple) for item in pair):
            (a, v), (b, w) = pair
            # The 3072 even-odd pairs can each take a different t.
            # Uniform score and volume bounds can be summed separately.
            if target > 0:
                passed = a+b > arb(".005") and v+w < arb(".075")
            else:
                passed = a+b < arb("-.064") and v+w < arb(".049")
            if passed:
                kept += 1
                continue
        assert right-left > arb(2)**-25, (profile, t, pair)
        todo.extend([(left, mid), (mid, right)])
    print(profile, kept, "certified signed intervals,", excluded, "fatness exclusions")


def verify_interior(profile):
    # The same neighborhood has nonzero conditional volume. Perturbing even
    # the selected coordinates in this smaller box preserves strict fatness.
    for parity in (1, -1):
        geometry["chain"](parity, WIDTH, profile)


if __name__ == "__main__":
    ctx.prec = 128
    for name, target in [("positive", 1), ("equilateral", -1)]:
        verify_interior(name)
        verify(name, target)
    assert arb(".005")*(3072/arb(".075")).sqrt() > 1
    assert arb("-.064")*(3072/arb(".049")).sqrt() < -16
