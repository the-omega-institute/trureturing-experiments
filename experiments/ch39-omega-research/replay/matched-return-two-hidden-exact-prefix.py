"""Verify the sharp full conditional radius through 512 actual positive zeros."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
AXES = ((1, 0), (-1, 0), (0, 1), (0, -1))
SIGN_CORNERS = {(x, y, 1) for x, y in product((-1, 1), repeat=2)}
MAX_SLOPE = Fraction(3, 50)


def oriented_rows(cells):
    """Use either sign for an absolute reading and orient nonzero axial rows upward."""
    return {
        tuple(Fraction(value if z >= 0 else -value, count) for value in (x, y, z))
        for count, x, y, z in cells.values()
    }


def nearest_axis_upper_bound(rows, limit):
    return any(
        all(max(abs(z), abs(z + MAX_SLOPE * (u * x + v * y))) <= limit for x, y, z in rows)
        for u, v in AXES
    )


def top_face_inradius_squared(rows):
    """Enumerate supporting edges of the horizontal polygon at axial height one."""
    points = sorted((x, y) for x, y, z in rows if z == 1)
    assert len(points) >= 3 and (0, 0) in points
    assert any(
        (b[0] - points[0][0]) * (c[1] - points[0][1])
        != (b[1] - points[0][1]) * (c[0] - points[0][0])
        for b, c in combinations(points[1:], 2)
    )
    distances = []
    for first, second in combinations(points, 2):
        for sign in (-1, 1):
            u = sign * (second[1] - first[1])
            v = sign * (first[0] - second[0])
            height = u * first[0] + v * first[1]
            if all(u * x + v * y <= height for x, y in points):
                assert height >= 0
                distances.append(height**2 / (u * u + v * v))
    return min(distances)


def verify_before_19(prefix, rows):
    unsigned = rows | {(-x, -y, -z) for x, y, z in rows}
    if prefix == 1:
        assert unsigned == {(0, 1, 0), (0, -1, 0)}
        return (0, 0)
    if prefix < 5:
        assert {(1, 0, 0), (0, 1, 0)} <= unsigned
        assert all(z == 0 and abs(x - y) <= 1 for x, y, z in rows)
        return (0, Fraction(1, 2))
    if prefix < 7:
        assert {(1, 1, 0), (-1, -1, 1)} <= unsigned
        assert all(abs(z + (x + y) / 4) <= Fraction(1, 2) for x, y, z in rows)
        return (Fraction(1, 2), 0)
    assert (0, 0, 1) in rows
    if prefix == 18:
        assert all(max(abs(z), abs(z + MAX_SLOPE * (x - y))) <= 1 for x, y, z in rows)
    else:
        assert all(max(abs(z), abs(z + MAX_SLOPE * x)) <= 1 for x, y, z in rows)
    return (1, 0)


def verify_later(prefix, rows):
    c = max(z for _, _, z in rows)
    if c == 2:
        assert (0, 0, 2) in rows
        assert all(abs(z) + abs(x) <= 2 for x, _, z in rows)
        return (2, 0)
    if c == 1:
        if SIGN_CORNERS <= rows:
            # Convexity gives |b_z|+|b_x|<=2, so (R,0,d) is sharp.
            assert all(abs(z) + abs(x) <= 2 for x, _, z in rows)
            return (1, 1)
        assert prefix < 142
        assert all(z == 1 or z <= Fraction(1, 2) for _, _, z in rows)
        assert all(abs(x) <= 2 and abs(y) <= 2 for x, y, _ in rows)
        return (1, top_face_inradius_squared(rows))
    assert prefix >= 142 and c == Fraction(3, 2)
    if (0, 0, c) in rows:
        assert nearest_axis_upper_bound(rows, c)
        return (c, 0)
    top = {(x, y) for x, y, z in rows if z == c}
    assert len(top) == 1 and max(map(abs, next(iter(top)))) == Fraction(1, 2)
    assert SIGN_CORNERS <= rows
    limit = Fraction(4, 3)
    assert any(
        all(abs(z + (u * x + v * y) / 3) <= limit for x, y, z in rows)
        for u, v in AXES
    )
    return (limit, 0)


def main():
    prefix = run_path(str(ROOT / "matched-return-two-hidden-axial-prefix.py"))
    normalizer = run_path(str(ROOT / "matched-return-one-hidden-phase.py"))["normalized_row"]
    words = prefix["sign_words"]()
    actual_rows = [normalizer(word) for word in words]

    # R/d < 3/50 and the closest-latitude maximum horizontal length
    # divided by d is at least cot(lambda/2), hence greater than one.
    assert 1 - Fraction(405317, 30313442) > Fraction(2491, 2509)**2
    assert 8 * MAX_SLOPE**2 < Fraction(1, 4)
    sharp = Counter()
    early = defaultdict(list)
    for first, second in combinations(range(12), 2):
        cells = {}
        for count, (word, (x, y, z)) in enumerate(zip(words, actual_rows), 1):
            key = word[:first] + word[first+1:second] + word[second+1:]
            n, sx, sy, sz = cells.get(key, (0, 0, 0, 0))
            cells[key] = n + 1, sx + x, sy + y, sz + z
            rows = oriented_rows(cells)
            if count < 19:
                verify_before_19(count, rows)
                continue
            radius = verify_later(count, rows)
            if count >= 142:
                sharp[radius] += 1
            elif radius != (1, 1):
                early[(first+1, second+1, radius[1])].append(count)
    assert sharp == Counter({
        (2, 0): 66 * (512 - 141) - 909,
        (Fraction(3, 2), 0): 567,
        (Fraction(4, 3), 0): 140,
        (1, 1): 202,
    })
    assert early == {
        (4, 7, Fraction(1, 2)): list(range(68, 79)),
        (6, 9, Fraction(2, 5)): list(range(44, 79)),
        (11, 12, 0): list(range(23, 26)),
        (11, 12, Fraction(1, 5)): list(range(26, 60)),
        (11, 12, Fraction(1, 2)): list(range(60, 88)),
    }
    print("Confirmed sharp full conditional radii for all 33,792 pairs and prefixes.")
    print("Exceptional prefixes after 141: 567 at 3wd/2, 140 at 4wd/3, and 202 at w(d+R).")
    for (i, j, q_squared), counts in early.items():
        print(f"Hidden primes {PRIMES[i-1]}, {PRIMES[j-1]}, prefixes {counts[0]}–{counts[-1]}: w(d + sqrt({q_squared}) R)")


if __name__ == "__main__":
    main()
