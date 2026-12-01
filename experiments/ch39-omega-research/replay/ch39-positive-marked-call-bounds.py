"""Certify deterministic call-cap lower bounds for nonnegative marked-score readings."""
from fractions import Fraction
from flint import arb, ctx


def ball(value):
    return arb(value.numerator) / value.denominator


def moment(base, alternative, order):
    """Order-k likelihood ratio moment under the base response."""
    return sum(q * (p / q)**order for q, p in zip(base, alternative, strict=True))


def radial(weight):
    click = weight / (1 + weight)
    return click, 1 - click


def certify():
    ctx.prec = 256
    epsilon = Fraction(1, 10**10)
    threshold = Fraction(1, 32)
    reference = [threshold] * 32
    designs = (
        (1, 4 * epsilon / threshold, (4_961_229_076_347, 4_960_745_363_857)),
        (16, 8 * epsilon, (40_970_321_850_517, 40_966_333_666_590)),
    )
    for count, increment, caps in designs:
        heavy = threshold + increment
        light = threshold - count * increment / (32 - count)
        alternative = [heavy] * count + [light] * (32 - count)
        assert sum(alternative) == 1 and 0 < light < threshold < heavy < Fraction(17, 512)
        score = sum(p * max(p - threshold, 0) for p in alternative)
        assert score == count * heavy * increment
        for x in (heavy, light):
            # One common stochastic channel works at the two candidate laws.
            miss = threshold * x / ((1 + threshold) * (1 + x))
            hit = (1 + threshold * x) / ((1 + threshold) * (1 + x))
            assert 0 <= miss < hit <= 1
            for weight in (threshold, x):
                assert weight * hit + (1 - weight) * miss == radial(weight)[0]

        for order, cap in zip((41, 42), caps, strict=True):
            cost = moment(reference, alternative, order)
            for weight in (heavy, light):
                assert moment(radial(threshold), radial(weight), order) <= cost
            required = (score - epsilon)**order / epsilon**(order - 1)
            real_bound = ball(required).log() / ball(cost).log()
            assert cap - 1 < real_bound < cap
            print(f"{count} heavy labels, order {order}: {real_bound.str(24)}, cap >= {cap}")


if __name__ == "__main__":
    certify()
