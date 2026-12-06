"""Certify the two-frequency gain for the signed nodes ±1/2 and ±1."""

from fractions import Fraction

from flint import acb, arb, ctx


ctx.prec = 96
LOWER = Fraction(108849, 100000)
UPPER = Fraction(2177, 2000)
WITNESS = (Fraction(-229, 20000), Fraction(154893, 200000))


def blocks(x, y):
    """Real Gram blocks in the even and odd orthonormal bases."""
    x2, y2 = x**2, y**2
    u, v = 1 - x2, 1 - y2
    z, w = 2 * x2 - 1, 2 * y2 - 1
    even = (2 * (x2 + y2), 2 * (z**2 + w**2), 2 * (x * z + y * w))
    odd = (2 * (u + v), 8 * (x2 * u + y2 * v), 4 * (x * u + y * v))
    return even, odd


def shifted_det(block, bound):
    a, b, c = block
    return (a - bound) * (b - bound) - c**2


def as_arb(value):
    return arb(value.numerator) / value.denominator


def certify_witness():
    for block in blocks(*WITNESS):
        assert all(diagonal > LOWER for diagonal in block[:2])
        assert shifted_det(block, LOWER) > 0


def bisect(box):
    xl, xh, yl, yh, denominator = box
    d = 2 * denominator
    if xh - xl >= yh - yl:
        return ((2 * xl, xl + xh, 2 * yl, 2 * yh, d),
                (xl + xh, 2 * xh, 2 * yl, 2 * yh, d))
    return ((2 * xl, 2 * xh, 2 * yl, yl + yh, d),
            (2 * xl, 2 * xh, yl + yh, 2 * yh, d))


def certify_upper():
    bound = as_arb(UPPER)
    pending = [(0, 1, -1, 1, 1)]
    inspected = 0
    while pending:
        box = pending.pop()
        xl, xh, yl, yh, d = box
        inspected += 1
        # Exchange and simultaneous reflection allow x >= |y|.
        if xh < max(yl, -yh):
            continue
        x = arb(xl + xh, xh - xl) / (2 * d)
        y = arb(yl + yh, yh - yl) / (2 * d)
        even, odd = blocks(x, y)
        if any(diagonal < bound for block in (even, odd) for diagonal in block[:2]):
            continue
        if any(shifted_det(block, bound) < 0 for block in (even, odd)):
            continue
        # The two-by-two row determinants give tighter interval forms
        # in some boxes. Both formulas enclose the same shifted determinants.
        separation = (y - x)**2
        even_det = 4 * separation * (1 + 2 * x * y)**2
        odd_det = 16 * (1 - x**2) * (1 - y**2) * separation
        if even_det - bound * sum(even[:2]) + bound**2 < 0:
            continue
        if odd_det - bound * sum(odd[:2]) + bound**2 < 0:
            continue
        assert d < 2**52, box
        pending.extend(bisect(box))
    return inspected


def hardy_z(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
    return (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real


def certify_ordinates():
    brackets = ((648088593, 648088594), (280545230, 280545231))
    width = 50000
    ideal_gain = as_arb(LOWER).sqrt()
    actual_cosines = []
    for contact_cosine, (left, right) in zip(WITNESS, brackets):
        target = 2 * as_arb(contact_cosine).acos()
        assert target > 1 and target < arb(633) / 200
        lo, hi = arb(left) / 4096, arb(right) / 4096
        low_z, high_z = hardy_z(lo), hardy_z(hi)
        assert low_z * high_z < 0
        assert abs(target - lo / width) < arb(1) / 200000
        assert abs(target - hi / width) < arb(1) / 200000
        actual_cosines.append((arb(left + right, right - left) / (8192 * 2 * width)).cos())
    assert ideal_gain - arb(5).sqrt() / 1000 > arb(1041) / 1000
    actual_bound = arb(1088497) / 1000000
    for block in blocks(*actual_cosines):
        assert all(diagonal > actual_bound for diagonal in block[:2])
        assert shifted_det(block, actual_bound) > 0


if __name__ == "__main__":
    certify_witness()
    inspected = certify_upper()
    certify_ordinates()
    print(f"The optimal squared two-frequency gain lies in ({LOWER}, {UPPER}).")
    print(f"Certified upper bound by {inspected} dyadic boxes.")
    print("Both Hardy Z bracket sign changes and the perturbed gain bounds passed.")
