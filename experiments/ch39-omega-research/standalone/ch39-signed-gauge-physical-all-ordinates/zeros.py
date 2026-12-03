"""Isolate the positive ordinates and certify the full-strip counts."""
from flint import acb, arb, ctx

HEIGHT = 40_000
COUNT = 49_395
BLOCK = 4096
HEIGHT_BITS = 44
HEIGHT_SCALE = 1 << HEIGHT_BITS


def integer(value):
    return int(value.unique_fmpz())


def ticks(value):
    return (integer((value.lower() * HEIGHT_SCALE).floor()),
            integer((value.upper() * HEIGHT_SCALE).ceil()))


def height_box(left, right):
    return (arb(left) / HEIGHT_SCALE).union(arb(right) / HEIGHT_SCALE)


def count_at(cut, expected):
    assert cut.is_exact() and cut.zeta_nzeros() == expected, (cut, expected)


def ordinate_blocks():
    assert __debug__
    previous = arb(0)
    for first in range(1, COUNT + 1, BLOCK):
        with ctx.workprec(96):
            size = min(BLOCK, COUNT - first + 1)
            zeros = acb.zeta_zeros(first, size)
            assert len(zeros) == size
            block = []
            for zero in zeros:
                assert zero.real == arb(1) / 2 and zero.imag.is_finite()
                endpoints = ticks(zero.imag)
                box = height_box(*endpoints)
                assert box.contains(zero.imag) and previous < box < HEIGHT
                if not block:
                    separator = ((previous.upper() + box.lower()) / 2).mid()
                    assert previous < separator < box
                    count_at(separator, first - 1)
                previous = box
                block.append(endpoints)
        yield first, block
    with ctx.workprec(96):
        count_at(arb(HEIGHT), COUNT)
        count_at(arb(HEIGHT) + arb(1) / 1024, COUNT)


if __name__ == "__main__":
    import json

    for number, rows in ordinate_blocks():
        print(json.dumps([number, rows], separators=(",", ":")), flush=True)
