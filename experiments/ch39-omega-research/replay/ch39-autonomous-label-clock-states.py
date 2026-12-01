"""Rebuild the published ch39 truth labels and certify exact autonomous state counts."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import pairwise, product
from json import dumps, loads
from pathlib import Path
from re import DOTALL, MULTILINE, findall

ROOT = Path(__file__).resolve().parent
CATALOG = 72152
CUT = 491960000000000
SOURCE_SHA256 = {
    "decoded-catalog-gauge-first-hit-counts.md": "183e0911610e3cdc79895a6e9cfc7733c28d6e79af59b15e6e13f337ff0faf5f",
    "prime-two-zero-heights.u96be": "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "full-catalog-gauge-yukawa-results.json": "1a8ae1ae6f820789bd73a23a3373c5f9b240f6e90a83bff7420cfd62d93d5e8c",
    "next-thousand-secant-verification.md": "f6df16837107c6ff618c759ca184322a1cdd819e2e62691a284f8ffda17c79e0",
    "next-thousand-gauge-yukawa.md": "0a2fdc8200309c046cdb9de292aeaa9961aaaf3b9d72472e9b4f87f804116d8e",
    "prospective-joint-second-thousand-verification.md": "c604b036bb31e1bd6a076644502cc5b70afd1cf84e5a45dfc6480eb8c525fcc8",
    "prime-sum-third-thousand-verification.md": "9b5180348794d285ad4f4c5f4de4d678a42e6bcfa082e9847120028b468031fe",
    "rational-grid-fourth-thousand-verification.md": "578fd7113cc69cf1861b1d3a382a0733998dd8f87752d6a72d774fd0ad86aa03",
    "prime-square-fifth-thousand-verification.md": "62170098bcbd536744c1543ddaf8d8dbd115af6448fa52d0eee07d1b153d54de",
}


def digest(data):
    return sha256(data).hexdigest()


def source(name):
    data = (ROOT / ("ch39-" + name)).read_bytes()
    assert digest(data) == SOURCE_SHA256[name], name
    return data


def fenced_json(name):
    (payload,) = findall(rb"```json\n(.+?)\n```", source(name), flags=DOTALL)
    return payload, loads(payload)


def bits_from_hits(hits, first, last):
    assert sorted(set(hits)) == hits
    assert all(first <= n <= last for n in hits)
    labels = bytearray(last - first + 1)
    for n in hits:
        labels[n - first] = 1
    return bytes(labels)


def pack(labels):
    assert len(labels) % 8 == 0
    return bytes(
        sum(labels[start + offset] << (7 - offset) for offset in range(8))
        for start in range(0, len(labels), 8)
    )


def truth_from_intervals(rows, gauge, index_key):
    assert [row[index_key] for row in rows] == gauge
    result = []
    for row in rows:
        lower, upper = row["J"]
        assert lower <= upper and (lower > CUT or upper < CUT)
        if lower > CUT:
            result.append(row[index_key])
    return result


def catalog_block():
    gauge_file = "decoded-catalog-gauge-first-hit-counts.md"
    payload, gauge = fenced_json(gauge_file)
    height_bytes = source("prime-two-zero-heights.u96be")
    assert len(height_bytes) == 12 * CATALOG
    codes = [
        int.from_bytes(height_bytes[i:i + 12], "big")
        for i in range(0, len(height_bytes), 12)
    ]
    assert all(a < b for a, b in pairwise(codes))
    joint = loads(source("full-catalog-gauge-yukawa-results.json"))
    inputs = joint["input_sha256"]
    assert inputs["ch39-" + gauge_file] == SOURCE_SHA256[gauge_file]
    assert inputs["gauge_manifest_json_bytes"] == digest(payload)
    assert inputs["ch39-prime-two-zero-heights.u96be"] == digest(height_bytes)
    assert gauge["files_sha256"]["ch39-prime-two-zero-heights.u96be"] == digest(height_bytes)
    assert inputs["gauge_membership_bitmap"] == gauge["bitmap_sha256"]
    assert gauge["total"] == joint["height_catalog_size"] == CATALOG
    assert gauge["unresolved"] == joint["summary"]["counts"]["unresolved"] == 0
    assert joint["complete_subset"] and joint["interval_denominator"] == 10**15
    assert (joint["reference_index"], joint["target_tower_copies"], joint["J_threshold"]) == (35, 12, ".49196")
    hits = gauge["hit_indices"]
    assert len(hits) == gauge["has_root"] == joint["gauge_hit_count"]
    assert len(hits) + gauge["no_root"] == CATALOG
    passed = truth_from_intervals(joint["rows"], hits, "index")
    assert all(row["gauge_roots"] == 1 and int(row["height_code"]) == codes[row["index"] - 1] for row in joint["rows"])
    assert passed == joint["summary"]["indices"]["pass"]
    assert len(passed) == joint["summary"]["counts"]["pass"]
    passed_set = set(passed)
    assert [n for n in hits if n not in passed_set] == joint["summary"]["indices"]["fail"]
    bitmaps = {
        "gauge": {"sha256": gauge["bitmap_sha256"]},
        "joint": {"sha256": joint["summary"]["pass_bitmap_sha256"]},
    }
    return {"gauge": hits, "joint": passed}, bitmaps, codes


def first_batch():
    gauge_file = "next-thousand-secant-verification.md"
    _, gauge = fenced_json(gauge_file)
    _, joint = fenced_json("next-thousand-gauge-yukawa.md")
    assert joint["files_sha256"]["ch39-" + gauge_file] == SOURCE_SHA256[gauge_file]
    assert not gauge["unresolved"] and gauge["direct_full_window_cases"] == 1000
    assert gauge["inclusive_indices"] == joint["inclusive_indices"] == [72153, 73152]
    assert joint["threshold"] == "0.49196" and joint["interval_denominator"] == 10**15
    hits = gauge["score"]["actual_hits"]
    rows = [row for row in joint["result"]["rows"] if row["model"] == "actual"]
    assert all(row["gauge_root"] and row["arb_check"] for row in rows)
    passed = truth_from_intervals(rows, hits, "index")
    assert passed == joint["result"]["summary"]["joint_hits"]["actual"]
    assert passed == [row["index"] for row in rows if row["joint"]]
    bitmaps = {"gauge": {"sha256": gauge["score"]["actual_bitmap_sha256"]}, "joint": {}}
    return {"gauge": hits, "joint": passed}, bitmaps, gauge["actual_heights"], rows, "index"


def later_batches():
    _, second = fenced_json("prospective-joint-second-thousand-verification.md")
    assert second["indices"] == [73153, 74152] and not second["unresolved"]
    result = second["result"]
    yield result["score"]["hits"], result["score"]["bitmaps"], result["heights"], result["matter"], "n"
    for name in ("prime-sum-third", "rational-grid-fourth", "prime-square-fifth"):
        (primary, cross) = map(
            loads, findall(rb"^RESULT (.+)$", source(name + "-thousand-verification.md"), flags=MULTILINE)
        )
        assert primary["route"] == "batch-full" and cross["route"] == "single-box"
        assert primary["direct_gauge_cases"] == 1000
        assert primary["heights"] == cross["heights"]
        for key in ("actual", "bitmaps"):
            assert primary["classifications"][key] == cross["classifications"][key]
        hits = primary["classifications"]["actual"]
        for route in (primary, cross):
            assert truth_from_intervals(route["matter"], hits["gauge"], "n") == hits["joint"]
        yield hits, primary["classifications"]["bitmaps"], primary["heights"], primary["matter"], "n"


def audit_batch_heights(first, last, heights, rows, index_key):
    from flint import acb, arb

    scale = 2**80
    zeros = acb.zeta_zeros(first, last - first + 1)
    assert len(zeros) == last - first + 1
    assert all(z.real == arb(1) / 2 for z in zeros)
    values = [z.imag for z in zeros]
    assert all(a < b for a, b in pairwise(values))
    lower = values[0].lower() - arb(1) / 1024
    upper = values[-1].upper() + arb(1) / 1024
    count = [int(t.zeta_nzeros().unique_fmpz()) for t in (lower, upper)]
    assert count == heights["endpoint_counts"]
    codes = [int((h * scale + arb(1) / 2).floor().unique_fmpz()) for h in values]
    assert all((arb(2 * code, 1) / (2 * scale)).contains(h) for code, h in zip(codes, values, strict=True))
    packed = b"".join(code.to_bytes(16, "big", signed=True) for code in codes)
    key = next(key for key in ("height_i128be_sha256", "heights_i128be_sha256") if key in heights)
    assert digest(packed) == heights[key]
    if "endpoint_codes" in heights:
        assert list(map(int, heights["endpoint_codes"])) == [codes[0], codes[-1]]
    field = "height_code" if index_key == "index" else "code"
    assert all(int(row[field]) == codes[row[index_key] - first] for row in rows)
    return codes[0], codes[-1]


def read_words(recompute_heights):
    hits, bitmaps, codes = catalog_block()
    blocks = [(1, CATALOG, hits, bitmaps)]
    previous_code = codes[-1]
    height_joins = []
    if recompute_heights:
        from flint import acb, arb, ctx

        ctx.prec = 256
        scale = 2**80
        assert arb(56000).zeta_nzeros().unique_fmpz() == CATALOG
        for n in (1, CATALOG):
            z = acb.zeta_zero(n)
            assert z.real == arb(1) / 2
            assert (arb(2 * codes[n - 1], 1) / (2 * scale)).contains(z.imag)
    for hits, bitmaps, heights, rows, key in (first_batch(), *later_batches()):
        prior, last = heights["endpoint_counts"]
        assert prior == blocks[-1][1] and last - prior == 1000
        first = prior + 1
        assert truth_from_intervals(rows, hits["gauge"], key) == hits["joint"]
        blocks.append((first, last, hits, bitmaps))
        if recompute_heights:
            first_code, last_code = audit_batch_heights(first, last, heights, rows, key)
            assert first_code - previous_code > 1
            height_joins.append([prior, first, str(previous_code), str(first_code)])
            previous_code = last_code
    assert blocks[-1][1] == 77152
    report = []
    words = {"gauge": bytearray(), "joint": bytearray()}
    chunks = {"gauge": [], "joint": []}
    for first, last, hits, bitmaps in blocks:
        assert set(hits["joint"]) <= set(hits["gauge"])
        rows = {}
        for label, indices in hits.items():
            assert len(words[label]) == first - 1
            bits = bits_from_hits(indices, first, last)
            bitmap = pack(bits)
            claim = bitmaps[label]
            if "hex" in claim:
                assert bitmap == bytes.fromhex(claim["hex"])
            if "sha256" in claim:
                assert digest(bitmap) == claim["sha256"]
            words[label].extend(bits)
            chunks[label].append(bitmap)
            rows[label] = {"ones": len(indices), "bitmap_sha256": digest(bitmap)}
        report.append({"first": first, "last": last, **rows})
    for label, word in words.items():
        assert pack(word) == b"".join(chunks[label])
        assert pack(word[:CATALOG]) == chunks[label][0]
    words["pair"] = bytes(2 * g + j for g, j in zip(words["gauge"], words["joint"], strict=True))
    return words, report, height_joins


def z_matches(reversed_word):
    """Compute the prefix match length at each shifted start by using a Z window."""
    n = len(reversed_word)
    lengths = [0] * n
    left = right = 0
    for start in range(1, n):
        length = min(right - start, lengths[start - left]) if start < right else 0
        while start + length < n and reversed_word[length] == reversed_word[start + length]:
            length += 1
        lengths[start] = length
        if start + length > right:
            left, right = start, start + length
    best = max(lengths, default=0)
    return best, [n - shift - best + 1 for shift in range(n - 1, 0, -1) if best and lengths[shift] == best]


def prefix_matches(reversed_word):
    """Compute all longest matches as proper borders via the KMP prefix function."""
    n = len(reversed_word)
    borders = [0] * n
    length = 0
    for end in range(1, n):
        while length and reversed_word[end] != reversed_word[length]:
            length = borders[length - 1]
        if reversed_word[end] == reversed_word[length]:
            length += 1
        borders[end] = length
    best = max(borders, default=0)
    return best, [n - end for end in range(n - 1, 0, -1) if best and borders[end] == best]


def lasso_report(word):
    n = len(word)
    length, witnesses = z_matches(word[::-1])
    assert (length, witnesses) == prefix_matches(word[::-1])
    states = n - length
    entry = witnesses[0] - 1 if witnesses else states - 1
    if witnesses:
        assert all(word[start - 1:start - 1 + length] == word[states:] for start in witnesses)
    successor = [*range(1, states), entry]
    state = 0
    seen = set()
    for tick, symbol in enumerate(word):
        if tick < states:
            assert state == tick and state not in seen
            seen.add(state)
        elif tick == states:
            assert state == entry
        assert word[state] == symbol
        state = successor[state]
    assert len(seen) == states
    return {
        "states": states,
        "stop_states": n,
        "suffix_length": length,
        "suffix_start_1": states + 1 if length else None,
        "witnesses_1": witnesses,
        "suffix_nonzero_1": [[i + 1, word[i]] for i in range(states, n) if word[i]],
        "entry_tick_0": entry,
        "period": states - entry,
        "word_sha256": digest(word),
    }


def self_test():
    horizon = 8
    minima = {}
    for size in range(1, 5):
        for successor in product(range(size), repeat=size):
            path = [0]
            for _ in range(horizon - 1):
                path.append(successor[path[-1]])
            for labels in product(range(2), repeat=size):
                trace = bytes(labels[state] for state in path)
                for n in range(1, horizon + 1):
                    minima.setdefault(trace[:n], size)
    count = 0
    for n in range(1, horizon + 1):
        for labels in product(range(2), repeat=n):
            word = bytes(labels)
            # Directly compare every shifted prefix of the reversed word.
            reverse = word[::-1]
            direct = []
            for shift in range(1, n):
                length = 0
                while shift + length < n and reverse[length] == reverse[shift + length]:
                    length += 1
                direct.append(length)
            best = max(direct, default=0)
            starts = sorted(n - shift - best + 1 for shift, length in enumerate(direct, 1) if best and length == best)
            assert z_matches(reverse) == prefix_matches(reverse) == (best, starts)
            minimum = lasso_report(word)["states"]
            assert minima.get(word) == (minimum if minimum <= 4 else None)
            count += 1
    for size in range(1, 5):
        halt_times = set()
        for successor in product(range(-1, size), repeat=size):
            state = 0
            for tick in range(1, horizon + 1):
                state = successor[state]
                if state == -1:
                    halt_times.add(tick)
                    break
        assert halt_times == set(range(1, size + 1))
        path = [*range(1, size), -1]
        for labels in product(range(2), repeat=size):
            state = 0
            for symbol in labels:
                assert labels[state] == symbol
                state = path[state]
            assert state == -1
    return count


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--heights", action="store_true", help="recompute the five height blocks with python-flint")
    parser.add_argument("--self-test", action="store_true", help="also exhaust small binary words and transition tables")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run Python with assertions enabled")
    words, blocks, joins = read_words(args.heights)
    result = {"blocks": blocks, "height_joins": joins, "prefixes": {}}
    for n in (CATALOG, len(words["gauge"])):
        traces = {label: lasso_report(word[:n]) for label, word in words.items()}
        for label in ("gauge", "joint"):
            traces[label]["bitmap_sha256"] = digest(pack(words[label][:n]))
        result["prefixes"][n] = traces
    if args.self_test:
        result["binary_words_exhausted"] = self_test()
    print(dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
