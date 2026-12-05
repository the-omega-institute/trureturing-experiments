"""Certify exact comma fractions and continued-fraction inequalities."""
from math import prod

from flint import arb

from certification import continued_fraction, start


def main():
    records = start("suite1")
    log2, log3 = arb(2).log(), arb(3).log()
    alpha = log3 / log2
    records.ball("alpha", alpha)

    for name, powers in (
        ("pythagorean", (-19, 12, 0)),
        ("syntonic", (-4, 4, -1)),
        ("schisma", (-15, 8, 1)),
        ("diesis", (7, 0, -3)),
    ):
        a = prod(p**k for p, k in zip((2, 3, 5), powers) if k > 0)
        b = prod(p**-k for p, k in zip((2, 3, 5), powers) if k < 0)
        assert a > b
        gap = (arb(a - b) / b).log1p()
        bound = (arb(1) / b).log1p()
        key = "comma/" + name
        records.exact(key, f"{powers},{a},{b},{a-b}")
        records.ball(key + "/log_gap", gap)
        records.ball(key + "/period", 2 * arb.pi() / gap)
        records.ball(key + "/integer_bound", bound)
        if a - b == 1:
            records.exact(key + "/ratio", 1)
        else:
            assert bound < gap
            records.ball(key + "/ratio", gap / bound)

    convergents = continued_fraction(alpha, 12, records)
    assert [a for a, _, _ in convergents] == [1, 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1]
    for index in range(4, len(convergents) - 1):
        _, p, q = convergents[index]
        next_a = convergents[index + 1][0]
        gap = abs(q * log3 - p * log2)
        lower = log2 / ((next_a + 2) * q)
        upper = log2 / (next_a * q)
        assert lower < gap < upper, (p, q)
        two_power, three_power = 2**p, 3**q
        assert two_power != three_power
        bound = (arb(1) / min(two_power, three_power)).log1p()
        key = f"diophantine/{index:02d}"
        records.exact(key, f"{p}/{q},a_next={next_a},2^p<3^q={two_power < three_power}")
        records.ball(key + "/gap", gap)
        records.ball(key + "/cf_lower", lower)
        records.ball(key + "/cf_upper", upper)
        records.ball(key + "/integer_bound", bound)
        records.ball(key + "/log10_integer_bound", bound.log() / arb.const_log10())

    records.save()


if __name__ == "__main__":
    main()
