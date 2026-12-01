"""Arb certificate for the closed overlap window of a periodic five-link pair."""

from collections import Counter
from itertools import combinations, product
from math import gcd

from flint import acb, arb, ctx

SIZE = 5
LABELS = tuple(product(range(SIZE), repeat=4))
ALL_EQUAL = {(0, 0, 0, 0), (1, 1, 1, 1), (4, 4, 4, 4)}
SAME_DIRECTION = {(1, 4, 0, 0), (4, 1, 0, 0)}
HEIGHT_WITNESSES = (
    (2044, 168, "2561.40563574757331", "2561.40563574757334",
     "0.0006028534999", "0.0006028535002"),
    (2368, 190, "2896.82540516824753", "2896.82540516824757",
     "-0.0003060923855", "-0.0003060923853"),
    (4522, 328, "5000.83438143241259", "5000.83438143241264",
     "-0.0009631275456", "-0.0009631275452"),
)


def center(entries):
    mean = sum(entries) / 5
    return tuple(entry - mean for entry in entries)


def norm_squared(entries):
    return sum((value * value).nonnegative_part() for value in entries)


def gram_determinant(first, second):
    return norm_squared(
        first[i] * second[j] - first[j] * second[i]
        for i, j in combinations(range(len(first)), 2)
    )


def fifth_roots():
    """Return (sine, cosine) with the signs of primitive roots fixed."""
    zero, one = arb(0), arb(1)
    c1 = (arb(5).sqrt() - 1) / 4
    c2 = (-arb(5).sqrt() - 1) / 4
    s1, s2 = ((1 - cosine**2).sqrt() for cosine in (c1, c2))
    return ((zero, one), (s1, c1), (s2, c2), (-s2, c2), (-s1, c1))


def bloch_coefficients(label, roots, cosine_t):
    angles = (*label, -sum(label) % SIZE)
    sines, cosines = zip(*(roots[j] for j in angles))
    s1, s2, *s_tail = sines
    c1, c2, *c_tail = cosines
    even = center((cosine_t * s1, cosine_t * s2, *s_tail))
    odd = center((c1, -c2, 0, 0, 0))
    even_mass = arb(61) / 40 - cosine_t * (c1 + c2) - sum(c_tail)
    odd_mass = s1 - s2
    return (*even, even_mass), (*odd, odd_mass)


def verify_windows():
    radius = arb(1) / 1000
    cutoff = arb(142283467) / 10**8
    cosine_t = arb(1).union(radius.cos())
    sine_t = arb(0, radius.sin())
    roots = fifth_roots()
    dirac_labels, wilson_labels = set(), set()
    dirac_noncollinear, wilson_noncollinear = set(), set()
    bounds = {"gap": [], "dirac_in": [], "dirac_out": [],
              "wilson_in": [], "wilson_out": [], "dirac_gram": [], "wilson_gram": []}

    for label in LABELS:
        even, odd = bloch_coefficients(label, roots, cosine_t)
        vector = tuple(a + sine_t * b for a, b in zip(even, odd, strict=True))
        gap = norm_squared(vector).sqrt()
        assert gap > arb(1) / 50, (label, gap)
        bounds["gap"].append(gap.lower())
        dirac_squared = 2 + 2 * vector[5] / gap
        if dirac_squared < cutoff**2:
            dirac_labels.add(label)
            bounds["dirac_in"].append(dirac_squared.upper())
        else:
            assert dirac_squared > cutoff**2, (label, dirac_squared)
            bounds["dirac_out"].append(dirac_squared.lower())
        if gap < cutoff:
            wilson_labels.add(label)
            bounds["wilson_in"].append(gap.upper())
        else:
            assert gap > cutoff, (label, gap)
            bounds["wilson_out"].append(gap.lower())

        if label in dirac_labels | wilson_labels:
            determinant = gram_determinant(even, odd)
            assert determinant > arb(7) / 10**5, (label, determinant)
            wilson_noncollinear.add(label)
            bounds["wilson_gram"].append(determinant.lower())
        if label in dirac_labels and label not in ALL_EQUAL | SAME_DIRECTION:
            determinant = gram_determinant(even[:5], odd[:5])
            assert determinant > arb(1) / 3, (label, determinant)
            dirac_noncollinear.add(label)
            bounds["dirac_gram"].append(determinant.lower())

    assert len(dirac_labels) == 113 and len(wilson_labels) == 182
    assert ALL_EQUAL | SAME_DIRECTION <= dirac_labels
    assert len(dirac_noncollinear) == 108
    assert wilson_noncollinear == dirac_labels | wilson_labels
    assert max(bounds["dirac_in"]) < arb("1.590")
    assert min(bounds["dirac_out"]) > arb("2.335")
    assert max(bounds["wilson_in"]) < arb("1.376")
    assert min(bounds["wilson_out"]) > arb("2.029")
    for labels in (dirac_labels, wilson_labels):
        assert gcd(len(labels), SIZE) == 1
        assert {tuple(-j % SIZE for j in label) for label in labels} == labels
    dirac_types = Counter(tuple(sorted((*k, -sum(k) % SIZE))) for k in dirac_labels)
    assert dirac_types == {
        (0, 0, 0, 0, 0): 1, (0, 0, 0, 1, 4): 20, (0, 0, 1, 1, 3): 30,
        (0, 0, 2, 4, 4): 30, (0, 1, 1, 4, 4): 30,
        (1, 1, 1, 1, 1): 1, (4, 4, 4, 4, 4): 1,
    }
    for name, direction in (("gap", min), ("dirac_in", max), ("dirac_out", min),
                            ("wilson_in", max), ("wilson_out", min),
                            ("dirac_gram", min), ("wilson_gram", min)):
        # The individual bounds are exact dyadic endpoints. String output is for display.
        print(name, direction(bounds[name]).str(13))
    print("columns Dirac/Wilson", len(dirac_labels), len(wilson_labels))
    print("Dirac +i shared directions", sorted(SAME_DIRECTION))
    print("Dirac +i exceptional unshared directions", sorted(ALL_EQUAL))
    print("Dirac 113 columns by first momentum coordinate",
          sorted(Counter(label[0] for label in dirac_labels).items()))
    print("case: rank A/B; onsite defining doublets A/B")
    print("|D| full spin:", (8 * len(dirac_labels),) * 2, (4 * len(dirac_labels),) * 2)
    print("|D| with either ordinary chirality:", (4 * len(dirac_labels),) * 2,
          (2 * len(dirac_labels),) * 2)
    print("|D| with positive H:", (4 * len(dirac_labels),) * 2, (2 * len(dirac_labels), 0))
    print("|D| with Im D > 0:", (4 * len(dirac_labels),) * 2,
          (2 * len(dirac_labels), 2 * len(SAME_DIRECTION)))
    print("positive H with H cutoff:", (4 * len(wilson_labels),) * 2,
          (2 * len(wilson_labels), 0))


def verify_heights():
    """Certify the selected actual zero intervals and the wrapped one-clock angle."""
    frequency = (1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()
    for n, winding, height_lo, height_hi, angle_lo, angle_hi in HEIGHT_WITNESSES:
        zero = acb.zeta_zero(n)
        lower, upper = arb(height_lo), arb(height_hi)
        assert zero.real == arb(1) / 2 and lower < zero.imag < upper
        assert lower.zeta_nzeros() == n - 1 and upper.zeta_nzeros() == n
        angle = frequency * lower.union(upper) - 2 * arb.pi() * winding
        left, right = arb(angle_lo), arb(angle_hi)
        assert left < angle < right
        assert (0 < left < right <= arb(1) / 1000
                or -arb(1) / 1000 <= left < right < 0)
        print("zeta height", n, (height_lo, height_hi), "winding", winding,
              "angle", (angle_lo, angle_hi))


if __name__ == "__main__":
    ctx.prec = 160
    verify_windows()
    verify_heights()
