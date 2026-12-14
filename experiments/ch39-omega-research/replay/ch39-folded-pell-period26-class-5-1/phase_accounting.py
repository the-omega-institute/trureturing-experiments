"""Join the inherited census, station mask and survivor rosters by ordinal."""
from collections import Counter
import csv
import gzip
from itertools import combinations
from math import comb

from audit import MIRROR, read_phases

STAGES = ("raw", "r515_uniform", "r515_station", "r516", "r517", "r518")


def compositions(total, size):
    for cuts in combinations(range(1, total), size - 1):
        ends = (0, *cuts, total)
        yield tuple(b - a for a, b in zip(ends, ends[1:]))


def decode(ordinal, sides, gaps, masks):
    # The mask uses the reverse order of ordinal digits within a C++ bitset.
    block, side_index = divmod(ordinal, len(sides))
    block, mask_index = divmod(block, len(masks))
    direct, gap_index = divmod(block, len(gaps))
    lengths = sides[side_index]
    mask = masks[mask_index]
    gap_lengths = iter(enumerate(gaps[gap_index]))
    side = "2"
    parts = [side * lengths[0]]
    for position, count in enumerate(lengths[1:]):
        if position == direct:
            side = side.translate(MIRROR)
        else:
            index, gap = next(gap_lengths)
            parts.append("3" * gap)
            if mask & (1 << index):
                side = side.translate(MIRROR)
        parts.append(side * count)
    word = "".join(parts) + "3"
    return word[1:] + word[0], sum(n > 1 for n in lengths), 1 + mask.bit_count()


def strata_of_mask(bits, side_sizes, masks):
    counts = Counter()
    width = len(side_sizes)
    for block, start in enumerate(range(0, len(bits), width)):
        f = 1 + masks[block % len(masks)].bit_count()
        counts.update((k, f) for k, digit in zip(side_sizes, bits[start:start + width], strict=True)
                      if digit == ord("1"))
    return counts


def verify(inputs, witnesses):
    with (inputs / "phase-strata.tsv").open(newline="") as stream:
        data = list(csv.DictReader(stream, delimiter="\t"))
    strata = {(int(row["k"]), int(row["f"])): row for row in data}
    assert len(data) == len(strata) == 18
    expected = {
        stage: Counter({key: int(row[stage]) for key, row in strata.items() if int(row[stage])})
        for stage in STAGES
    }
    for (k, f), row in strata.items():
        values = [int(row[stage]) for stage in STAGES]
        assert values[0] == 5 * comb(7, 3) * comb(4, f - 1) * comb(6, k) * comb(10, k - 1)
        assert all(a >= b >= 0 for a, b in zip(values, values[1:]))
        assert int(row["cumulative_excluded"]) == values[0] - values[-1]

    sides = list(compositions(17, 6))
    gaps = list(compositions(8, 4))
    masks = [mask for mask in range(16) if mask.bit_count() % 2 == 0]
    raw = 5 * len(sides) * len(gaps) * len(masks)
    assert raw == expected["raw"].total() == 6_115_200
    with gzip.open(inputs / "r515-retained.bits.gz", "rb") as stream:
        digits = stream.read()
    assert len(digits) == raw + 1 and digits[-1:] == b"\n"
    bits = digits[-2::-1]
    assert bits.count(b"0") + bits.count(b"1") == raw
    assert strata_of_mask(bits, [sum(n > 1 for n in side) for side in sides], masks) == expected["r515_station"]

    phases = read_phases()
    with gzip.open(inputs / "r516-phases.tsv.gz", "rt", newline="") as stream:
        earlier_counts, inherited = Counter(), {}
        previous = -1
        for row in csv.DictReader(stream, delimiter="\t"):
            ordinal = int(row["ordinal"])
            k, f = int(row["k"]), int(row["f"])
            canonical = row["suffix_132"]
            assert previous < ordinal < raw and bits[ordinal] == ord("1")
            assert (canonical, k, f) == decode(ordinal, sides, gaps, masks)
            assert row["suffix_231"] == canonical.translate(MIRROR)
            assert int(row["unresolved_boxes"]) > 0
            earlier_counts[k, f] += 1
            if ordinal in phases:
                inherited[ordinal] = (canonical, row["suffix_231"], k, f)
            previous = ordinal
    assert earlier_counts == expected["r516"]
    assert inherited == {ordinal: (word, mirror, k, f)
                         for ordinal, (word, mirror, _, k, f) in phases.items()}
    assert Counter((k, f) for _, _, k, f in inherited.values()) == expected["r517"]
    assert Counter(inherited[ordinal][2:] for ordinal in witnesses) == expected["r518"]
    totals = [expected[stage].total() for stage in STAGES]
    assert totals == [6_115_200, 1_410_329, 1_340_517, 113_276, 40, 28]

    result = []
    for stage, before, after in zip(STAGES[1:], totals[:-1], totals[1:], strict=True):
        row = {"input": before, "remaining": after, "newly_excluded": before - after,
               "cumulative_excluded": raw - after}
        result.append({"stage": stage, "per_orientation": row,
                       "both_orientations": {field: 2 * count for field, count in row.items()}})
    return result, phases
