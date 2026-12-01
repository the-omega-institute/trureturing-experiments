"""Check four exchangeable frequency positions by enumerating 24 ordered routes."""
from fractions import Fraction
from itertools import permutations, product

from flint import acb, arb, ctx


def reject(contrast):
    return (1 - (contrast / 100).sinc()) / 2


def certify():
    ctx.prec = 192
    heights = [zero.imag for zero in acb.zeta_zeros(1, 10)]
    assert all(x < y and ((x + y) / 2).zeta_nzeros() == i
               for i, (x, y) in enumerate(zip(heights, heights[1:]), start=1))
    assert (heights[0] / 2).zeta_nzeros() == 0
    heights.append(acb.zeta_zero(200).imag)
    assert (heights[-1] - heights[4]) / 100 > arb.pi() / 2
    gaps = [y - x for x, y in zip(heights[:5], heights[1:6], strict=True)]
    gap = gaps[3]
    assert gap < 3 and all(gap < gaps[i] for i in (0, 1, 2, 4))
    print("first five successive gaps:", [x.str(14) for x in gaps])

    assert arb(19) / 480 * (arb.pi() / 8)**2 > 3 * gap**2 / 120000
    routes = list(permutations(range(4), 3))
    levels = range(len(heights))
    for s, rounded in ((Fraction(1, 4), "46879.97475779"),
                       (Fraction(1, 3), "48972.77720023"),
                       (Fraction(1, 2), "50786.53931692")):
        split = arb(s.numerator) / s.denominator
        cost = (reject(gap) + reject(split * gap) + reject((1 - split) * gap)) / 4
        sharp = 1 / cost
        assert abs(sharp - arb(rounded)) < arb(".000000005")
        table = {(i, j, k): reject(heights[i] - split * heights[j] - (1 - split) * heights[k])
                 for i, j, k in product(levels, repeat=3)}
        regression_count = 0
        witness_count = 0
        least_excess = None
        for row in product(levels, repeat=4):
            if min(row) >= 5 or len(set(row)) == 1:
                continue
            mean = sum((table[row[i], row[j], row[k]] for i, j, k in routes), arb(0)) / len(routes)
            if set(row) == {3, 4} and row.count(3) in (1, 3):
                assert mean.overlaps(cost)
                witness_count += 1
            else:
                assert mean > cost, (s, row)
                excess = mean - cost
                if least_excess is None or excess.lower() < least_excess.lower():
                    least_excess = excess
            regression_count += 1
        assert witness_count == 8 and regression_count == 13340
        assert least_excess > arb(".00000656")
        print("split", s, "regression rows", regression_count, "minimum witnesses", witness_count,
              "nearest other excess", least_excess.str(14), "sharp multiplier", sharp.str(20))


if __name__ == "__main__":
    certify()
