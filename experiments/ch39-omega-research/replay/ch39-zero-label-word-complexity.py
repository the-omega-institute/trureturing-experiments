"""Count exact consecutive words in the published Chapter 39 real-zero bitmaps."""

from collections import Counter
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
GAUGE = "ch39-decoded-catalog-gauge-first-hit-counts.md"
JOINT = "ch39-full-catalog-gauge-yukawa-results.json"
SOURCE_SHA256 = {
    GAUGE: "183e0911610e3cdc79895a6e9cfc7733c28d6e79af59b15e6e13f337ff0faf5f",
    JOINT: "1a8ae1ae6f820789bd73a23a3373c5f9b240f6e90a83bff7420cfd62d93d5e8c",
}
GAUGE_BITMAP = "922b4b7a8d5609fca0ca6b47e501f5e5cf36d4e235554f1933c29c3271dae7d4"
JOINT_BITMAP = "a90dd192cdf7c47769d3c8a6f59539192150ebbf0aa0f527c00d999ed38f0166"
LENGTHS = (1, 2, 3, 4, 8, 16, 32, 64, 128, 256, 512)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_source(filename):
    raw = (ROOT / filename).read_bytes()
    require(sha256(raw).hexdigest() == SOURCE_SHA256[filename], f"{filename}: SHA-256 mismatch")
    return raw


def pack_bitmap(labels):
    packed = bytearray((len(labels) + 7) // 8)
    for index, label in enumerate(labels):
        if label:
            packed[index // 8] |= 1 << (7 - index % 8)
    return packed


def catalog():
    manifest_bytes, = re.findall(rb"^```json\n(.*?)\n```$", read_source(GAUGE), re.M | re.S)
    gauge = loads(manifest_bytes)
    joint = loads(read_source(JOINT))
    total = gauge["total"]
    gauge_indices = gauge["hit_indices"]
    require(
        total == joint["height_catalog_size"] == 72152
        and gauge["unresolved"] == 0
        and joint["complete_subset"] is True
        and gauge_indices == sorted(set(gauge_indices))
        and all(1 <= index <= total for index in gauge_indices)
        and len(gauge_indices) == gauge["has_root"] == joint["gauge_hit_count"] == 562
        and gauge["no_root"] + len(gauge_indices) == total,
        "incomplete or inconsistent gauge catalog",
    )
    input_digests = joint["input_sha256"]
    require(
        input_digests[GAUGE] == SOURCE_SHA256[GAUGE]
        and input_digests["gauge_manifest_json_bytes"] == sha256(manifest_bytes).hexdigest(),
        "joint report uses a different gauge manifest",
    )

    rows = joint["rows"]
    require([row["index"] for row in rows] == gauge_indices, "joint rows differ from gauge hit list")
    denominator = joint["interval_denominator"]
    require(
        joint["J_threshold"] == ".49196" and denominator == 10**15,
        "unexpected Yukawa threshold or interval scale",
    )
    threshold = 49196 * (denominator // 100000)
    certified = {"pass": [], "fail": [], "unresolved": []}
    for row in rows:
        lower, upper = row["J"]
        require(row["gauge_roots"] == 1 and lower <= upper, f"bad row {row['index']}")
        if lower > threshold:
            label = "pass"
        elif upper < threshold:
            label = "fail"
        else:
            label = "unresolved"
        require(label == row["classification"], f"Yukawa classification mismatch at {row['index']}")
        certified[label].append(row["index"])

    summary = joint["summary"]
    require(
        certified == summary["indices"]
        and {label: len(indices) for label, indices in certified.items()} == summary["counts"]
        == {"pass": 515, "fail": 47, "unresolved": 0},
        "row-wise Yukawa certificates differ from the summary",
    )
    gauge_hits = set(gauge_indices)
    joint_hits = set(certified["pass"])
    gauge_word = bytes(index in gauge_hits for index in range(1, total + 1))
    joint_word = bytes(index in joint_hits for index in range(1, total + 1))
    gauge_digest = sha256(pack_bitmap(gauge_word)).hexdigest()
    joint_digest = sha256(pack_bitmap(joint_word)).hexdigest()
    require(
        gauge_digest == gauge["bitmap_sha256"] == input_digests["gauge_membership_bitmap"] == GAUGE_BITMAP
        and joint_digest == summary["pass_bitmap_sha256"] == JOINT_BITMAP,
        "reconstructed bitmap digest mismatch",
    )
    combined_word = bytes(g + j for g, j in zip(gauge_word, joint_word))
    return {"gauge": gauge_word, "joint": joint_word, "gauge_and_joint": combined_word}


def slice_counts(word, lengths):
    return {
        length: len({word[start:start + length] for start in range(len(word) - length + 1)})
        for length in lengths
    }


def suffix_order(word):
    size = len(word)
    order = list(range(size))
    ranks = list(word)
    width = 1
    while width < size:
        next_ranks = [0] * size

        def key(start):
            following = start + width
            return ranks[start], ranks[following] if following < size else -1

        order.sort(key=key)
        for before, after in zip(order, order[1:]):
            next_ranks[after] = next_ranks[before] + (key(before) != key(after))
        if next_ranks[order[-1]] == size - 1:
            break
        ranks = next_ranks
        width *= 2
    return order


def suffix_counts(word, lengths):
    size = len(word)
    order = suffix_order(word)
    inverse = [0] * size
    for rank, start in enumerate(order):
        inverse[start] = rank

    # Kasai's scan, with the lexicographic predecessor as the adjacent suffix.
    histogram = Counter()
    shared = 0
    for start, rank in enumerate(inverse):
        if rank == 0:
            shared = 0
            continue
        previous = order[rank - 1]
        while start + shared < size and previous + shared < size:
            if word[start + shared] != word[previous + shared]:
                break
            shared += 1
        histogram[shared] += 1
        shared = max(0, shared - 1)

    return {
        length: size - length + 1 - sum(count for shared, count in histogram.items() if shared >= length)
        for length in lengths
    }


def main():
    words = catalog()
    counts = {}
    for name, word in words.items():
        measured = slice_counts(word, LENGTHS)
        require(measured == suffix_counts(word, LENGTHS), f"word counters disagree on {name}")
        counts[name] = {str(length): count for length, count in measured.items()}
    result = {
        "catalog_size": len(words["gauge"]),
        "source_sha256": SOURCE_SHA256,
        "bitmap_sha256": {"gauge": GAUGE_BITMAP, "joint": JOINT_BITMAP},
        "label_counts": {name: dict(sorted(Counter(word).items())) for name, word in words.items()},
        "symbol_changes": {
            name: sum(a != b for a, b in zip(word, word[1:])) for name, word in words.items()
        },
        "word_counts": counts,
    }
    canonical = dumps(result, sort_keys=True, separators=(",", ":")).encode()
    print(dumps({"result": result, "canonical_result_sha256": sha256(canonical).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
