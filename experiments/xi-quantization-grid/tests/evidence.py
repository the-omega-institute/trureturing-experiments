"""Compare the complete scientific product and partial interval products with the author."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import subprocess
import sys

source, paper, binary = (Path(arg).resolve() for arg in sys.argv[1:])
sys.path.insert(0, str(source))
import xi_quantization as author

assert sha256(paper.read_bytes()).hexdigest() == "cf8220d31dd7f878e0381b50527198868669ad9e485bdead5618597662817806"
published = json.loads(paper.read_text().split("```json\n")[1].split("\n```")[0])
intervals = published["rational_intervals_a_b_d"]
coarse = published["input_certification"]["coarse_intervals"]


def execute(data, first, last):
    return subprocess.run(
        [binary, "--first", str(first), "--last", str(last), "--evidence"],
        input=json.dumps(data).encode(), capture_output=True
    )


def snapshot(bounds, first, last):
    result = execute({"intervals": bounds, "coarse": coarse}, first, last)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


def partial(bounds, first, last):
    coverage = author.Coverage(first, last)
    digest = sha256()
    counts = {name: Counter(dict.fromkeys(author.CLASSES, 0)) for name in ("entrywise", "schur")}
    witnesses = {name: {} for name in counts}
    for m in range(first, last + 1):
        bins = [author.certified_bin(bounds[name], m) for name in author.COORDINATES]
        coverage.record(m, None not in bins)
        if None in bins:
            continue
        kx, ky, kb = bins
        direct, schur = author.entrywise_class(m, kx, ky), author.schur_class(m, kx, kb)
        digest.update(author.stream_row(m, kx, ky, kb, direct, schur))
        for method, outcome, witness in (("entrywise", direct, author.entrywise_witness(m,kx,ky)),
                                         ("schur", schur, author.schur_witness(m,kx,kb))):
            counts[method][outcome] += 1
            extremes = witnesses[method].setdefault(outcome, {"first": witness})
            extremes["last"] = witness
    actual = snapshot(bounds, first, last)
    assert actual["coverage"] == coverage.summary()
    assert actual["exact_counts"] == counts and actual["witnesses"] == witnesses
    assert actual["classification_sha256"] == digest.hexdigest()
    assert actual["tail"] == author.tail_certificate(bounds, coarse)
    assert actual["digest_complete_for_requested_interval"] == (coverage.summary()["unresolved_count"] == 0)
    assert actual["all_positive_integer_resolutions_classified"] is False
    assert actual["schur_reconstruction_identity_checked_count"] == coverage.classified
    return actual


product = snapshot(intervals, 1, 1_399_999)
controls = {m: {k: v for k, v in entry.items() if k != "mps"}
            for m, entry in published["controls"].items()}
assert len(product) == 9
for name, value in product.items():
    assert value == (controls if name == "controls" else published[name]), name

for first, last in ((1, 1), (191, 221), (1_399_995, 1_400_000)):
    partial(intervals, first, last)
# x crosses a rounding boundary at m=1. Both control bins still resolve.
mixed = intervals | {"x": [49999999,50000000,100000000]}
assert partial(mixed, 1, 4)["coverage"]["unresolved_ranges"] == [[1,1],[3,3]]

for fields, message in (
        ({"intervals": intervals, "coarse": coarse | {"gap": [0,0,1]}}, "tail bounds failed"),
        ({"intervals": intervals | {"beta": [1,1,1]}, "coarse": coarse}, "Schur tail strictness failed"),
        ({"intervals": intervals | {"x": [1,0,2]}, "coarse": coarse}, "invalid normalized interval")):
    failed = execute(fields, 1, 3)
    assert failed.returncode == 2 and not failed.stdout and message.encode() in failed.stderr
print(json.dumps({"rows": product["coverage"]["classified_count"], "sha256": product["classification_sha256"],
                  "fields": sorted(product), "partial_intervals": 4, "rejections": 3}))
