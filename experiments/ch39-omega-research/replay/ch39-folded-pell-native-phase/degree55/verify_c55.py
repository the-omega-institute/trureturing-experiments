"""Extend the pinned portable degree-54 verification by one coefficient."""

import argparse
from contextlib import chdir
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys


DEPTH = 54
DEGREE = DEPTH + 1
PINNED_REVISION = "33b070763fe518b562f133e8d4abe9b2ea54f734"
PINNED_SOURCE = "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
ARITHMETIC = "f71cc4390ff41a4a134056593d3301229ed4ad56398a2f2f77c489dcbadb3104"
C54_MANIFEST = "5b94bebb5b904e137e868957cb03c225cbccdad904f0832a4aa7163f71c04e24"
P55_DIGEST = "9a081a0e3e3c852946660ded7c7b07a033a2e5afc7ce2075b87adf33d7bf6d20"
PACKETS = (
    ("c55-proof-recovery", "independent-replay", "independent-repeat.stdout",
     "efd863a4f98da6f81e08301cc24585f832465affc6d725607a322c47f432af51",
     "85afb41aeb9aed0bfc906a249c2e9f8ae7d9570e707569e76247308cefb0bfe3"),
    ("c55-collision-structure", "replay/verified", "replay/repeat/stdout",
     "326fa0b6ea89aedcea500f5cf5c2b6f965c1a5d34c39a85ccdb267d5328b2fa0",
     "41af8ed53d59128386b09591ee8b98a2ab916f3ef168d050735a2b7867fe5ec3"),
)


def check_manifest(root, name, expected):
    manifest = (root / name).read_bytes()
    assert sha256(manifest).hexdigest() == expected, root / name
    lines = manifest.decode().splitlines()
    for line in lines:
        checksum, relative = line.split("  ", 1)
        assert sha256((root / relative).read_bytes()).hexdigest() == checksum, relative
    return len(lines)


def replay_c54(root):
    count = check_manifest(root, "SHA256SUMS", C54_MANIFEST)
    env = dict(os.environ, LC_ALL="C", PYTHONHASHSEED="0", TZ="UTC")
    results = []
    for script, expected in (("verify_c54.py", "expected-positive.json"),
                             ("check_c54.py", "expected-uniform.json")):
        run = subprocess.run([sys.executable, "-B", script], cwd=root, env=env,
                             stdin=subprocess.DEVNULL, capture_output=True, check=True)
        assert not run.stderr and run.stdout == (root / expected).read_bytes(), script
        results.append(json.loads(run.stdout))
    positive, uniform = results
    return positive, uniform, count


def extend(unit, c54_positive, c54_uniform):
    p54 = tuple(map(Q, c54_uniform["P54_low_to_high"]))
    assert p54 == tuple(map(Q, c54_positive["exact"]["P54_low_to_high"]))
    assert len(p54) == DEGREE
    old_rank = c54_uniform["exact_rank"]
    parent = unit.strict_at(DEPTH - 1)
    winner = unit.strict_at(DEPTH)
    witness = c54_positive["native"]["attachment_rows"][-DEPTH:]
    assert parent == "0" + "10" * 25 + "21"
    assert witness == "0" + parent and winner == "1" + parent
    alternate = "1" + parent[1:]
    parents = {rows: tuple(map(Q, old_rank["ending1_jets_degree55"][rows]))
               for rows in (parent, alternate)}
    assert all(loss[:-1] == p54 for loss in parents.values())
    parent_gap = parents[alternate][-1] - parents[parent][-1]
    assert parent_gap == unit.alternate_gap(50) == Q(83886077, 2**106)

    children = {}
    for rows in parents:
        for label in "012":
            suffix = label + rows
            inlet, _ = unit.arithmetic["stationary"](suffix, 29)
            loss = unit.arithmetic["propagate"](suffix, inlet.resize(57))[1].values()
            children[suffix] = loss
            assert loss[:DEGREE] == p54
            assert loss[DEGREE] - parents[rows][-1] == Q(4 if label == "2" else 1, 2**110)
    assert min(children, key=children.get) == winner
    p55 = children[winner][:DEGREE + 1]
    y27 = tuple(map(Q, c54_positive["exact"]["Y27_low_to_high"]))
    assert len(y27) == 28 and y27 == tuple(map(Q, old_rank["critical_Y27_low_to_high"]))
    assert y27[-1] == Q(9883341900212854715607706715, 3 * 2**75)
    assert unit.critical(witness, DEGREE) == unit.critical(winner, DEGREE) == (p55, y27)
    assert unit.critical(winner.translate(unit.REFLECT), DEGREE) == (p55, y27)
    assert children[witness][:DEGREE + 1] == p55
    gap56 = children[witness][-1] - children[winner][-1]
    assert gap56 == unit.alternate_gap(51) == Q(134217725, 2**108)
    vector_bytes = json.dumps(list(map(str, p55)), separators=(",", ":")).encode()
    assert len(p55) == 56 and sha256(vector_bytes).hexdigest() == P55_DIGEST
    return p55, y27, winner, witness, children, parent_gap, gap56


def bounds_for_c55(unit, bounds, old, p55, winner, children):
    eta = bounds.cutoff(DEPTH - 1)
    assert eta < Q(old["domain"]["eta_max"]) == bounds.cutoff(DEPTH - 2)
    # The prior last depth now needs the restore term for one more prepend.
    gaps = {str(item["length"]): {"positive_gaps": [item["gap"]]}
            for item in old["rank_margins"]}
    assert set(gaps) == set(map(str, range(2, DEPTH)))
    gaps[str(DEPTH)] = {"positive_gaps": [jet[DEGREE] - p55[-1] for jet in children.values()
                                         if jet[DEGREE] > p55[-1]]}
    margins = bounds.ranking(DEPTH, gaps)
    # The inherited helper uses cutoff(DEPTH); its error bounds are linear in eta.
    scale = eta / bounds.cutoff(DEPTH)
    for margin in margins:
        margin["error"] *= scale
        margin["ratio"] *= scale
    worst = max(margins, key=lambda item: item["ratio"])
    assert (worst["length"], worst["degree"], worst["ratio"]) == (DEPTH, DEGREE, Q(8192, 261237))
    assert worst["ratio"] * Q(old["domain"]["eta_max"]) / eta == Q(63488, 15717)
    # Check the degree-56 split of the other parent as well.
    alternate = "1" + winner[2:]
    other_gap = children["1" + alternate][-1] - children["0" + alternate][-1]
    assert other_gap == Q(469762033, 2**108)
    assert 64 * 31**(DEPTH - 1) * eta / (unit.RADIUS**2 * other_gap) < Q(1, 2)
    bounds.analytic_box(DEPTH)
    caps, _ = bounds.physical_box(DEPTH, p55)
    assert caps == old["rounded_physical_derivative_enclosures"]
    with chdir(unit.BASE):
        native = runpy.run_path("bounds.py")["native"]([winner, winner.translate(unit.REFLECT)])
    for key in ("states", "addressed_transitions", "signed_incompatible_checks"):
        assert native[key] == old["native_graph"][key]
    return {"eta_max": eta, "eta_max_formula": "1/(2^30*53^2*124^53)",
            "K55": 9 * 3**DEPTH + 6 * unit.RADIUS**-56, "K55_formula": "9*3^54+6*2^896",
            "remainder_exponent": 56, "worst_pruning_error_over_gap": worst,
            "native": {key: native[key] for key in ("states", "addressed_transitions",
                                                    "signed_incompatible_checks")}}


def audit_packets(root, p55, y27, witness, winner, children, positive54, uniform55):
    packets, receipts = [], {}
    for name, capture, repeat, manifest_sha, certificate_sha in PACKETS:
        directory = root / name
        count = check_manifest(directory, "evidence.sha256", manifest_sha)
        capture = directory / capture
        data = (capture / "stdout").read_bytes()
        assert sha256(data).hexdigest() == certificate_sha
        assert data == (directory / repeat).read_bytes()
        assert (capture / "exit").read_bytes() == b"0\n"
        packets.append(json.loads(data))
        receipts[name] = {"manifest_entries": count, "certificate_sha256": certificate_sha,
                          "saved_repeat_byte_identical": True}
    positive, uniform = packets
    positive_inputs = json.loads((root / PACKETS[0][0] / PACKETS[0][1] /
                                  "invocation.json").read_bytes())["inputs_sha256"]
    for inputs, arithmetic in ((positive_inputs, "u1_chart.py"),
                               (uniform["input_sha256"], "exact_c46.py")):
        hashes = {Path(path).name: digest for path, digest in inputs.items()}
        assert hashes[arithmetic] == ARITHMETIC and hashes["pinned.lean"] == PINNED_SOURCE
    assert tuple(map(Q, positive["exact"]["P55_low_to_high"])) == p55
    assert tuple(map(Q, uniform["all_word"]["P55_low_to_high"])) == p55
    assert tuple(map(Q, positive["exact"]["Y27_low_to_high"])) == y27
    assert positive["native"]["matched_suffix"] == witness
    assert positive["native"]["pinned_sha256"] == PINNED_SOURCE
    assert positive["native"]["pullback"] == "+B"
    assert positive["native"]["chronology"] == positive54["native"]["attachment_chronology"]
    for fresh, archived in zip(positive54["native"]["count_probes"],
                               positive["native"]["count_probes"], strict=True):
        assert fresh == {key: archived[key] for key in fresh}
    assert uniform["frontiers"]["54"]["strict"] == winner
    assert {rows: tuple(map(Q, jet)) for rows, jet in
            uniform["frontiers"]["54"]["child_jets"].items()} == children
    for key in ("eta_max", "K55"):
        assert Q(uniform["all_word"][key]) == uniform55[key]
    return receipts


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable the certificate assertions.")
    sys.dont_write_bytecode = True
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("degree54", nargs="?", type=Path,
                        default=Path(__file__).resolve().parents[1] / "degree54")
    parser.add_argument("--packets", type=Path, help="directory containing both original C55 packets")
    args = parser.parse_args()
    root = args.degree54.resolve()
    positive, uniform, manifest_count = replay_c54(root)
    engines = runpy.run_path(str(root / "check_c54.py"))
    unit, bounds = engines["unit"], engines["bounds"]
    model = uniform["uniform_bound"]
    assert model["pinned_commit"] == PINNED_REVISION
    assert model["pinned_source_sha256"] == positive["native"]["pinned_source_sha256"] == PINNED_SOURCE
    assert sha256(unit.ARITHMETIC.read_bytes()).hexdigest() == ARITHMETIC
    p55, y27, winner, witness, children, parent_gap, gap56 = extend(unit, positive, uniform)
    uniform55 = bounds_for_c55(unit, bounds, model, p55, winner, children)

    # One term in the atanh series and its geometric tail bound log(4/3).
    t = Q(1, 7)
    h_upper = 2 * t + 2 * t**3 / (3 * (1 - t*t))
    assert h_upper < Q(3, 10) and Q(153, 5) < Q(92, 3)
    assert Q(15, 2) * Q(1, 15) == Q(1, 2)  # eta/(1-eta) <= 1/15 on (0,1/16]
    probes = positive["native"]["count_probes"]
    assert all(probe["n"] * Q(probe["eta"]) <= 30 + 4*t - Q(probe["eta"])/2 for probe in probes)
    result = {
        "pinned_revision": PINNED_REVISION, "pinned_source_sha256": PINNED_SOURCE,
        "shared_exact_arithmetic_sha256": ARITHMETIC,
        "C54_replay": {"manifest_entries": manifest_count, "both_outputs_byte_identical": True},
        "P55_low_to_high": p55, "P55_sha256": P55_DIGEST, "C55": p55[-1],
        "Y27_low_to_high": y27, "witness_suffix": witness, "strict_suffix": winner,
        "depth53_parent_gap_degree55": parent_gap, "witness_gap_degree56": gap56,
        "duration_bound": "n*eta <= 30+2*log(4/3)-eta/2 < 153/5 < 92/3",
        "count_probes": [{"eta": probe["eta"], "n": probe["n"]} for probe in probes],
        "uniform_bound": uniform55,
    }
    if args.packets:
        result["packet_audit"] = audit_packets(args.packets, p55, y27, witness, winner, children,
                                               positive, uniform55)
    print(json.dumps(result, default=str, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
