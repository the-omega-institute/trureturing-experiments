"""Recount actual adjacent labels and certify the clock-window margins."""

import json
from argparse import ArgumentParser
from hashlib import sha256
from itertools import groupby, pairwise, product
from math import isqrt, prod
from pathlib import Path
from re import DOTALL, MULTILINE, findall

ROOT = Path(__file__).resolve().parent
HEIGHTS = "ch39-prime-two-zero-heights.u96be"
CATALOG = "ch39-decoded-catalog-gauge-first-hit-counts.md"
MATTER = "ch39-full-catalog-gauge-yukawa-results.json"
FIRST_GAUGE = "ch39-next-thousand-secant-verification.md"
FIRST_JOINT = "ch39-next-thousand-gauge-yukawa.md"
SECOND = "ch39-prospective-joint-second-thousand-verification.md"
TAIL = (
    "ch39-prime-sum-third-thousand-verification.md",
    "ch39-rational-grid-fourth-thousand-verification.md",
    "ch39-prime-square-fifth-thousand-verification.md",
)
INPUTS = {
    HEIGHTS: "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    CATALOG: "183e0911610e3cdc79895a6e9cfc7733c28d6e79af59b15e6e13f337ff0faf5f",
    MATTER: "1a8ae1ae6f820789bd73a23a3373c5f9b240f6e90a83bff7420cfd62d93d5e8c",
    FIRST_GAUGE: "f6df16837107c6ff618c759ca184322a1cdd819e2e62691a284f8ffda17c79e0",
    FIRST_JOINT: "0a2fdc8200309c046cdb9de292aeaa9961aaaf3b9d72472e9b4f87f804116d8e",
    SECOND: "c604b036bb31e1bd6a076644502cc5b70afd1cf84e5a45dfc6480eb8c525fcc8",
    TAIL[0]: "9b5180348794d285ad4f4c5f4de4d678a42e6bcfa082e9847120028b468031fe",
    TAIL[1]: "578fd7113cc69cf1861b1d3a382a0733998dd8f87752d6a72d774fd0ad86aa03",
    TAIL[2]: "62170098bcbd536744c1543ddaf8d8dbd115af6448fa52d0eee07d1b153d54de",
}
THRESHOLD = 491960000000000
EVENTS = ("gauge", "joint")


def read_inputs():
    files = {name: (ROOT / name).read_bytes() for name in INPUTS}
    for name, data in files.items():
        assert sha256(data).hexdigest() == INPUTS[name], name
    return files


def markdown_json(data):
    [block] = findall(rb"^(?:`{3}|~{3})json\n(\{.*?\})\n(?:`{3}|~{3})$",
                      data, flags=MULTILINE | DOTALL)
    return json.loads(block)


def labels(first, last, hits):
    assert hits == sorted(set(hits))
    assert all(first <= index <= last for index in hits)
    hit_set = set(hits)
    return tuple(index in hit_set for index in range(first, last + 1))


def verify_bitmap(bits, record):
    value = bytearray((len(bits) + 7) // 8)
    for index, bit in enumerate(bits):
        value[index // 8] |= bit << (7 - index % 8)
    assert sha256(value).hexdigest() == record["sha256"]
    if "hex" in record:
        assert value == bytes.fromhex(record["hex"])


def joint_from_intervals(gauge, rows, index_key):
    assert [row[index_key] for row in rows] == gauge
    result = []
    for row in rows:
        lower, upper = row["J"]
        assert type(lower) is type(upper) is int and lower <= upper
        assert upper < THRESHOLD or lower > THRESHOLD
        if lower > THRESHOLD:
            result.append(row[index_key])
    return result


def certified_block(first, last, hits, bitmaps, matter, index_key):
    assert joint_from_intervals(hits["gauge"], matter, index_key) == hits["joint"]
    block = {}
    for event in EVENTS:
        block[event] = labels(first, last, hits[event])
        verify_bitmap(block[event], bitmaps[event])
    return block


def published_blocks(files):
    manifest = markdown_json(files[CATALOG])
    catalog = json.loads(files[MATTER])
    assert manifest["unresolved"] == 0
    assert manifest["total"] == catalog["height_catalog_size"] == 72152
    assert catalog["complete_subset"] and catalog["reference_index"] == 35
    assert catalog["target_tower_copies"] == 12
    assert catalog["J_threshold"] == ".49196"
    assert catalog["interval_denominator"] == 10**15
    assert catalog["summary"]["counts"]["unresolved"] == 0
    base_hits = dict(gauge=manifest["hit_indices"], joint=catalog["summary"]["indices"]["pass"])
    base_bitmaps = dict(gauge={"sha256": manifest["bitmap_sha256"]},
                        joint={"sha256": catalog["summary"]["pass_bitmap_sha256"]})
    yield 1, 72152, certified_block(1, 72152, base_hits, base_bitmaps, catalog["rows"], "index")

    gauge1 = markdown_json(files[FIRST_GAUGE])
    joint1 = markdown_json(files[FIRST_JOINT])
    assert gauge1["unresolved"] == [] and gauge1["direct_full_window_cases"] == 1000
    assert gauge1["inclusive_indices"] == joint1["inclusive_indices"] == [72153, 73152]
    assert gauge1["actual_heights"]["endpoint_counts"] == [72152, 73152]
    assert joint1["threshold"] == "0.49196" and joint1["interval_denominator"] == 10**15
    hits1 = dict(gauge=gauge1["score"]["actual_hits"],
                 joint=joint1["result"]["summary"]["joint_hits"]["actual"])
    matter1 = [row for row in joint1["result"]["rows"] if row["model"] == "actual"]
    assert all(row["gauge_root"] for row in matter1)
    assert hits1["gauge"] == hits1["joint"]
    bitmap1 = {"sha256": gauge1["score"]["actual_bitmap_sha256"]}
    block1 = certified_block(72153, 73152, hits1, dict.fromkeys(EVENTS, bitmap1), matter1, "index")
    yield 72153, 73152, block1

    second = markdown_json(files[SECOND])
    assert second["indices"] == [73153, 74152] and second["unresolved"] == []
    score2 = second["result"]["score"]
    assert second["result"]["heights"]["endpoint_counts"] == [73152, 74152]
    block2 = certified_block(73153, 74152, score2["hits"], score2["bitmaps"],
                             second["result"]["matter"], "n")
    yield 73153, 74152, block2

    for first, name in zip(range(74153, 77153, 1000), TAIL, strict=True):
        last = first + 999
        direct, alternate = [json.loads(line[7:]) for line in files[name].splitlines()
                             if line.startswith(b"RESULT ")]
        assert direct["route"] == "batch-full" and direct["direct_gauge_cases"] == 1000
        assert alternate["route"] == "single-box"
        assert direct["heights"] == alternate["heights"]
        assert direct["heights"]["endpoint_counts"] == [first - 1, last]
        checked = []
        for replay in (direct, alternate):
            score = replay["classifications"]
            checked.append(certified_block(first, last, score["actual"], score["bitmaps"],
                                           replay["matter"], "n"))
        assert checked[0] == checked[1]
        yield first, last, checked[0]


def switch_counts(bits):
    up = sum(left < right for left, right in pairwise(bits))
    down = sum(left > right for left, right in pairwise(bits))
    positive_runs = sum(label for label, _ in groupby(bits))
    assert (up, down) == (positive_runs - bits[0], positive_runs - bits[-1])
    return {"hits": sum(bits), "01": up, "10": down, "flips": up + down}


def counts(first, last, block):
    return {"indices": [first, last], "pairs": last - first,
            **{event: switch_counts(block[event]) for event in EVENTS}}


def finite_census(files):
    blocks = list(published_blocks(files))
    seams = []
    for (_, end, left), (start, _, right) in pairwise(blocks):
        assert start == end + 1
        seams.append({"indices": [end, start],
                      **{e: [int(left[e][-1]), int(right[e][0])] for e in EVENTS}})
    full = {e: sum((block[e] for _, _, block in blocks), ()) for e in EVENTS}
    reports = [counts(first, last, block) for first, last, block in blocks]
    merged = counts(1, blocks[-1][1], full)
    for e in EVENTS:
        assert merged[e]["flips"] == sum(row[e]["flips"] for row in reports) + sum(
            row[e][0] != row[e][1] for row in seams)
    raw = files[HEIGHTS]
    codes = [int.from_bytes(raw[i:i + 12], "big") for i in range(0, len(raw), 12)]
    assert len(raw) == 12 * 72152 and all(b - a > 1 for a, b in pairwise(codes))
    # Compare both endpoints of the certified bins exactly against the dyadic window.
    lo, hi = 28000 << 81, 56000 << 81
    assert all(abs(2 * code - end) > 1 for code in codes for end in (lo, hi))
    selected = [i for i, code in enumerate(codes, 1) if lo < 2 * code < hi]
    first, last = selected[0], selected[-1]
    assert selected == list(range(first, last + 1))
    dyad = {e: full[e][first - 1:last] for e in EVENTS}
    tail = {e: full[e][72152:] for e in EVENTS}
    return {"blocks": reports, "within_block_pairs": sum(r["pairs"] for r in reports),
            "seams": seams, "merged": merged, "tail": counts(72153, 77152, tail),
            "dyadic_window": {"height": [28000, 56000], **counts(first, last, dyad)}}


def clock_certificate(raw):
    from flint import acb, arb, ctx

    ctx.prec = 192
    chords = (244, 724, 804)
    square_factors = (4, 28, 12)
    prime_factors = ((2, 13, 31, 61), (2, 7, 181), (2, 3, 37, 67))
    for chord, square, factors in zip(chords, square_factors, prime_factors):
        assert chord * (3468 - chord) == square**2 * prod(factors)
        assert all(all(p % d for d in range(2, isqrt(p) + 1)) for p in factors)
    assert all(set(factors).difference(*[g for g in prime_factors if g != factors])
               for factors in prime_factors)
    assert all(chord % 867 for chord in chords)
    theta = [(1 - arb(chord) / 1734).acos() for chord in chords]
    rates = tuple(angle - theta[0] for angle in theta[1:])
    speed = max(abs(v).upper() for v in rates)
    assert speed < arb("0.47")

    def height(index):
        code = int.from_bytes(raw[12 * (index - 1):12 * index], "big")
        return arb(code) / 2**80 + arb(0, arb(1) / 2**81)

    first, last = [height(i) for i in (48067, 48068)]
    delta = last - first
    assert arb("0.32611") < delta < arb("0.32612")
    origin_gap = abs(acb(0, rates[0] * (first + last)).exp().arg())
    assert origin_gap > arb("0.016")
    r, rho, h, step = arb(29) / 5000, arb(3) / 500, arb(1) / 4000, arb(163) / 500
    margin = rho - r - speed * (abs(delta - step) + h)
    assert margin > arb("0.00002")
    assert 2*h < step/2 and max(step, delta) + 2*h < arb(1)/3
    fixed_bound = 12 * (r / arb.pi())**2
    limiting_bound = 4 * (rho / arb.pi())**2 / delta
    assert fixed_bound > arb("0.0000409")
    assert limiting_bound > arb("0.0000447")
    return {"speed_upper": speed.str(14), "delta": delta.str(17),
            "start_first_coordinate_distance": origin_gap.str(14),
            "margin": margin.str(14), "fixed_lower_constant": fixed_bound.str(14),
            "liminf_lower_constant": limiting_bound.str(14)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", action="store_true", help="also certify clock margins with Arb")
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertion checks must be enabled")
    # Exhaustively cross-check both formulas on small sequences, including isolated 1s.
    for length in range(1, 9):
        for bits in product((False, True), repeat=length):
            switch_counts(bits)
    files = read_inputs()
    result = finite_census(files)
    if args.geometry:
        result["geometry"] = clock_certificate(files[HEIGHTS])
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
