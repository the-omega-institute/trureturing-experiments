"""Bound first-frame recovery from an eight-state memory on the spherical octant.

The 64 blueprint gates are labeled center first, with the selected corner
rotated into slot zero. All probabilities use normalized solid angle for a
single measured direction. Run with Python and python-flint 0.9.0.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


geometry = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))
add, dot, cross = (geometry[name] for name in ("add", "dot", "cross"))
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
# Every unlisted gate also sends symbol zero. The decoder only guesses the
# listed gates, so its success probability is achievable with eight symbols.
GROUPS = (
    (0, 1, 25), (3, 20, 37, 48), (4, 21), (2, 8, 61),
    (5, 16, 36), (9, 32), (13, 52), (12, 53),
)


def children(vertices, *, integration_mesh=False):
    a, b, c = vertices
    ab, bc, ca = add(a, b), add(b, c), add(c, a)
    if integration_mesh:
        # Ordinary planar midpoints. All four triangles share denominator 2.
        a, b, c = add(a, a), add(b, b), add(c, c)
    return ((ab, bc, ca), (a, ab, ca), (b, bc, ab), (c, ca, bc))


def frame(vertices, gate):
    for digit in (gate // 16, gate // 4 % 4, gate % 4):
        vertices = children(vertices)[digit]
    return vertices


def gram(vertices):
    a, b, c = vertices
    return (dot(a, a), dot(b, b), dot(c, c), dot(a, b), dot(b, c), dot(c, a))


def mass(vertices):
    a, b, c = vertices
    aa, bb, cc, ab, bc, ca = gram(vertices)
    la, lb, lc = (arb(x).sqrt() for x in (aa, bb, cc))
    denominator = la * lb * lc + ab * lc + bc * la + ca * lb
    return 4 * arb.atan2(arb(abs(dot(a, cross(b, c)))), denominator) / arb.pi()


def no_larger_form(left, right, det_left, det_right):
    """Test the six cubed Gram coefficients after determinant normalization."""
    return all(a * det_right <= b * det_left for a, b in zip(left, right))


def group_success(cells, remaining_digits):
    # Comparing the candidate densities over the entire observed tail cell
    # can settle a group before visiting its subsequent 64-way branches.
    scores = [tuple(value ** 3 for value in gram(cell)) for cell, _ in cells]
    winners = []
    for i, (cell, det2) in enumerate(cells):
        for j, (_, other_det2) in enumerate(cells):
            if i == j or not no_larger_form(scores[j], scores[i], other_det2, det2):
                continue
            # Break exact ties by label order so at least one survives.
            if j < i or not no_larger_form(scores[i], scores[j], det2, other_det2):
                break
        else:
            winners.append((cell, det2))
    if len(winners) == 1:
        return mass(winners[0][0])
    if not remaining_digits:
        best = arb(0)
        for cell, _ in winners:
            best = best.max(mass(cell))
        return best
    descendants = [(children(cell), det2) for cell, det2 in winners]
    return sum(group_success([(parts[k], det2) for parts, det2 in descendants],
                             remaining_digits - 1) for k in range(4))


def density_classes():
    # Equal Gram matrices and absolute determinants give the same density for
    # every local direction. Keep multiplicity since the list counts labels.
    classes = {}
    for digits in product(range(4), repeat=3):
        cell = ROOT
        for digit in digits:
            cell = children(cell)[digit]
        det = 2 ** digits.count(0)
        key = gram(cell), det
        representative, _, count = classes.get(key, (cell, det, 0))
        classes[key] = (representative, det, count + 1)
    return list(classes.values())


def top_eight(cells, depth, limit):
    """Return lower and upper integrals on one planar integration triangle."""
    grams = [gram(cell) for cell, _, _ in cells]
    det_squared = [det * det for _, det, _ in cells]
    # At the barycenter, cubing the positive quadratic form removes all
    # radicals from the density ranking. A smaller scaled form wins.
    scores = [
        Fraction((sum(g[:3]) + 2 * sum(g[3:])) ** 3, det_squared[i])
        for i, g in enumerate(grams)
    ]
    chosen = []
    excluded = []
    slots = 8
    for i in sorted(range(len(cells)), key=scores.__getitem__):
        multiplicity = cells[i][2]
        count = min(slots, multiplicity)
        if count:
            chosen.append((i, count))
        if count < multiplicity:
            excluded.append(i)
        slots -= count

    cubes = [tuple(x ** 3 for x in g) for g in grams]
    # Comparing the six coefficients of the quadratic forms certifies their
    # order for every nonnegative barycentric coordinate on this triangle.
    certified = all(
        i == j or no_larger_form(cubes[i], cubes[j], det_squared[i], det_squared[j])
        for i, _ in chosen for j in excluded
    )
    if certified or depth == limit:
        lower = sum(n * mass(cells[i][0]) for i, n in chosen)
        if certified:
            return lower, lower
        # The Gram entries use a common denominator 2^(2*depth).
        # The integration triangle occupies 4^(-depth) of root planar area.
        bounds = []
        for g, (_, det, multiplicity) in zip(grams, cells):
            minimum = arb(min(g))
            bound = det * 2 ** depth / (arb.pi() * minimum * minimum.sqrt())
            bounds.extend([bound.upper()] * multiplicity)
        return lower, sum(sorted(bounds, reverse=True)[:8])

    partitions = [children(cell, integration_mesh=True) for cell, _, _ in cells]
    lower = upper = arb(0)
    for digit in range(4):
        descendants = [(parts[digit], det, n)
                       for parts, (_, det, n) in zip(partitions, cells)]
        lo, hi = top_eight(descendants, depth + 1, limit)
        lower += lo
        upper += hi
    return lower, upper


def main():
    ctx.prec = 192
    first = [frame(ROOT, gate) for gate in range(64)]
    assert sum(map(mass, first)).contains(1)
    groups = [[(first[w], dot(first[w][0], cross(*first[w][1:])) ** 2) for w in words]
              for words in GROUPS]
    one, two, four = [sum(group_success(group, 3 * frames) for group in groups)
                      for frames in (1, 2, 4)]
    print("Fixed encoding after one further frame:", one)
    print("Fixed encoding after two further frames:", two)
    assert arb("0.26381106577965") < one < arb("0.26381106577967")
    print("Fixed encoding after four further frames:", four)
    assert arb("0.26441337099253") < two < arb("0.26441337099254")
    assert arb("0.2644454") < four < arb("0.26451")
    classes = density_classes()
    assert len(classes) == 22 and sum(n for _, _, n in classes) == 64
    lower, upper = top_eight(classes, 0, 10)
    print("Full-tail eight-candidate list, lower integral:", lower)
    print("Full-tail eight-candidate list, upper integral:", upper)
    assert arb("0.2645098772") < lower <= upper < arb("0.2645123132")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled to verify the bounds")
    main()
