"""Replay the closed class (5,1) cover and its rooted period-26 witnesses."""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
from tempfile import TemporaryDirectory

from audit import HERE, MIRROR, Q, RETENTION, make_box, read_witnesses, verify
from edited_lower import verify as verify_edited_lower
from native_witness import address_alignment, exact_tag, physical_trace
from phase_accounting import verify as verify_census

INPUTS = HERE / "inputs"
PERIOD = 26
UPPER_STRENGTH = F(467799, 2500000)
REFINED_CUTOFF = 8128989082000000
STRONGEST_CUTOFF = 8128989082149496
REFINEMENT_HASHES = {
    REFINED_CUTOFF: "938658e2b610df3e3351d5ed5929d659198af4a812a2be16f57a6aa96facce2a",
    STRONGEST_CUTOFF: "d3480d371aa7efe6878b0a57ccdc222096109074bed4857ae5b3ae81e20ad0fb",
}


def digest(path):
    with path.open("rb") as stream:
        return sha256(stream.read()).hexdigest()


def check_hashes(manifest, directory):
    for line in manifest.read_text().splitlines():
        expected, filename = line.split(maxsplit=1)
        assert digest(directory / filename) == expected, filename


def model(name):
    return run_path(str(HERE.parent / f"ch39-folded-pell-{name}.py"))


def compile_program(work, name, flags):
    binary = work / name
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3",
                    "-Wall", "-Wextra", "-Werror", *flags, str(HERE / f"{name}.cpp"),
                    "-o", binary], check=True, env={**os.environ, "TMPDIR": str(work)})
    return binary


def run(binary, args, input_path, output_path):
    with input_path.open("rb") as source, output_path.open("wb") as destination:
        subprocess.run([binary, *args], stdin=source, stdout=destination, check=True)


def gzip_canonical(path):
    with path.with_suffix(".tsv.gz").open("wb") as stream:
        subprocess.run(["gzip", "-n", "-c", path], stdout=stream, check=True)


def replay_cover(work, input_path, flags):
    search = compile_program(work, "search", flags)
    run(search, [work], input_path, work / "summary.json")
    phase_words = {}
    with input_path.open() as stream:
        for line in stream:
            ordinal, _, word, *_ = line.split()
            phase_words[ordinal] = word
    witness_input = work / "witness-input.tsv"
    with (work / "boxes.tsv").open() as source, witness_input.open("w") as target:
        for line in source:
            ordinal, root, node, bounds = line.rstrip("\n").split("\t", 3)
            print(ordinal, root, node, phase_words[ordinal], bounds, sep="\t", file=target)
    run(search, ["--witness"], witness_input, work / "witnesses.tsv")
    audit = verify(work)
    (work / "audit.json").write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")
    for name in ("boxes", "tree"):
        gzip_canonical(work / f"{name}.tsv")
    check_hashes(HERE / "OUTPUTS.sha256", work)


def rows(path):
    with path.open() as source:
        yield from (list(map(int, line.split())) for line in source)


def follow_addresses(protocol, frame, word, addresses):
    for row, pair in zip(word, addresses, strict=True):
        frame, = (target for target, label in protocol["edges"][frame][row].items()
                  if label == tuple(pair))
    return frame


def certify_native(work, flags, witnesses, phases):
    root_input = work / "root-input.tsv"
    with root_input.open("w") as stream:
        for ordinal, (_, _, _, _, box) in witnesses.items():
            print(ordinal, phases[ordinal][0], *(x for axis in box for x in axis),
                  sep="\t", file=stream)
    root_output = work / "root-bounds.tsv"
    run(compile_program(work, "certify-roots", flags), [], root_input, root_output)
    norms = {}
    for ordinal, inward, norm in rows(root_output):
        assert ordinal not in norms and 0 <= norm < Q and inward == witnesses[ordinal][2]
        norms[ordinal] = norm
    assert norms.keys() == witnesses.keys()

    crossings = model("unbounded-crossings")
    language, period = model("native-language"), model("period26")
    protocol = period["native_protocol"]()
    assert len(protocol["gate_by_label"]) == 64
    identity = protocol["ident"]
    steering = {}
    for word in ("31", "3231", "21"):
        assert language["follow"](word, 0) == 0
        addresses = period["lift"](word, identity, protocol["edges"])[identity]
        assert follow_addresses(protocol, identity, word, addresses) == identity
        steering[word] = addresses

    found, rotations = [], set()
    for ordinal, (root, node, inward, score, box) in witnesses.items():
        c, ratio, w, t, h = box
        assert ratio[0] == ratio[1]
        canonical, mirror, _, _, _ = phases[ordinal]
        assert mirror == canonical.translate(MIRROR)
        for word, tag, sign in ((canonical, 10, -1), (mirror, 4, 1)):
            assert len(word) == PERIOD and word.count("3") == 9
            cyclic = list(zip(word, word[1:] + word[0]))
            assert sum(a != "3" and b == "3" for a, b in cyclic) == 5
            assert sum({a, b} == {"1", "2"} for a, b in cyclic) == 1
            orbit = {word[i:] + word[:i] for i in range(PERIOD)}
            rotation = min(orbit)
            assert len(orbit) == PERIOD and rotation not in rotations
            rotations.add(rotation)

            physical = physical_trace(crossings, word, [x for axis in box for x in axis])
            assert F(physical["squared_score_excess_lower_bound"]) > F(3, 10**13)
            path = exact_tag(language, word, tag)
            assert all(path["block_map_on_tags_0_through_15"][i] == i for i in path["stable_image"])
            path.update(address_alignment(period, protocol, path))
            frame = path["aligned_positive_bell_frame_twice_actual_matrix"]
            assert follow_addresses(protocol, identity, path["example_entry_rows"],
                                    path["example_entry_native_addresses"]) == frame
            assert follow_addresses(protocol, frame, word, path["return_native_addresses"]) == frame
            found.append({
                "ordinal": ordinal, "tag": tag, "word": word, "rotation_representative": rotation,
                "cover_leaf": [root, node],
                "root": {
                    "c_numerators": c, "eta_numerators": [Q - c[1], Q - c[0]],
                    "R_numerator": ratio[0], "W_numerators": w, "t_numerators": t,
                    "signed_h_numerators": h if sign == 1 else [-h[1], -h[0]],
                    "self_map_margin_numerator": inward, "score_margin_numerator": score,
                    "weighted_derivative_norm_upper_numerator": norms[ordinal],
                },
                "physical_trace": physical, "rooted_route": path,
                "primitive_chronology_period": PERIOD, "least_payload_return_period": PERIOD,
                "least_payload_and_tag_return_period": PERIOD,
            })
    assert len(found) == len(rotations) == 56
    assert Counter(w["tag"] for w in found) == {10: 28, 4: 28}
    return steering, found


def refine(work, flags, clipped):
    binary = compile_program(work, "refine", flags)
    out = {}
    for cutoff, roots in clipped.items():
        input_path, output_path = (work / f"refine-{cutoff}.{suffix}" for suffix in ("in", "tsv"))
        with input_path.open("w") as stream:
            for row in roots:
                print(*row, sep="\t", file=stream)
        run(binary, [], input_path, output_path)
        assert digest(output_path) == REFINEMENT_HASHES[cutoff]
        nodes = Counter()
        unresolved = Counter()
        score_margins = []
        with output_path.open() as stream:
            for line in stream:
                ordinal, _, _, _, kind, *proof = line.split()
                nodes[kind] += 1
                if kind == "open":
                    unresolved[int(ordinal)] += 1
                if kind == "score":
                    score_margins.append(int(proof[0]))
        assert len(roots) + 2 * nodes["split"] == nodes.total()
        out[cutoff] = {
            "input_roots": len(roots),
            "input_roots_by_phase": dict(Counter(row[0] for row in roots)),
            "nodes_by_kind": dict(nodes), "minimum_score_margin_numerator": min(score_margins),
            "open_by_phase": dict(unresolved),
        }
    closed = out[REFINED_CUTOFF]
    assert closed == {
        "input_roots": 140, "input_roots_by_phase": {5545221: 73, 6070213: 48, 6086778: 19},
        "nodes_by_kind": {"split": 413, "score": 553},
        "minimum_score_margin_numerator": 2811, "open_by_phase": {},
    }
    assert out[STRONGEST_CUTOFF]["open_by_phase"] == {6070213: 9337}
    return out


def exclusion(work, phases, witnesses, found, flags):
    lower = verify_edited_lower(json.loads((INPUTS / "edited-lower.json").read_text()),
                                model("native-language"))
    critical = (1 - UPPER_STRENGTH, 1 - lower)
    assert critical[0] == F(RETENTION[0], Q)
    assert critical[1] == F("0.8128989033378364638557660645006")
    earlier_c = 1 - F("0.1871010966621")
    counts, keys = Counter(), set()
    minima = {}
    clipped = {cutoff: [] for cutoff in REFINEMENT_HASHES}
    for ordinal, root, node, *bounds in rows(work / "boxes.tsv"):
        key = ordinal, root, node
        assert key not in keys
        keys.add(key)
        make_box(bounds)
        counts[ordinal] += 1
        c_lo, c_hi = bounds[:2]
        assert c_lo * earlier_c.denominator > earlier_c.numerator * Q
        if ordinal not in minima or c_lo < minima[ordinal]["bounds"][0]:
            minima[ordinal] = {"identity": key, "bounds": bounds}
        for cutoff, roots in clipped.items():
            if c_lo <= cutoff:
                roots.append([*key, phases[ordinal][0], c_lo, min(cutoff, c_hi), *bounds[2:]])
    assert counts.keys() == witnesses.keys() and counts.total() == 138_014
    minimum = min(minima.values(), key=lambda entry: entry["bounds"][0])
    assert minimum["identity"] == (5545221, 73, 24)
    floor = F(minimum["bounds"][0], Q)
    gap = floor - critical[1]
    assert gap == F("0.0000000028512349361442339354994")
    assert floor - earlier_c == F(14255857, 5000000000000000)
    assert critical[1] < floor < F(REFINED_CUTOFF, Q)
    refinements = refine(work, flags, clipped)

    witness_band = [entry["root"]["c_numerators"] for entry in found]
    hull = [min(c[0] for c in witness_band), max(c[1] for c in witness_band)]
    assert hull == [8128989082148880, 8128990979977876]
    best = [entry for entry in found if entry["root"]["c_numerators"][1] == hull[0] + 616]
    assert {entry["tag"] for entry in best} == {4, 10} and len(best) == 2
    assert all(entry["ordinal"] == 6070213 and tuple(entry["root"]["c_numerators"]) ==
               (hull[0], STRONGEST_CUTOFF) for entry in best)
    assert REFINED_CUTOFF < hull[0]
    overlaps = [[i, j] for i, j in combinations(witnesses, 2)
                if all(a <= d and c <= b for (a, b), (c, d) in
                       zip(witnesses[i][-1], witnesses[j][-1], strict=True))]
    assert overlaps == [[5961366, 5965734]]
    assert witnesses[5322344][-1][1][0] == 10012910034663437
    return {
        "closed_critical_retention": list(map(str, critical)),
        "finite_strict_excess_supremum_open_bracket": list(map(str, (lower, UPPER_STRENGTH))),
        "exclusion_per_orientation": 28, "survivors_per_orientation": 0,
        "exclusion_both_orientations": 56, "survivors_both_orientations": 0,
        "minimum_cover_leaf": minimum, "strict_retention_gap": str(gap),
        "strict_gap_at_earlier_finite_lower": str(floor - earlier_c),
        "canonical_open_leaves_by_phase": dict(counts),
        "minimum_cover_leaf_by_phase": minima,
        "closed_refinements": refinements,
        "witness_retention_hull_numerators": hull,
        "strongest_witness_ordinal": 6070213,
        "class_strength_supremum_lower_inclusive": str(F(Q - STRONGEST_CUTOFF, Q)),
        "class_strength_supremum_strict_upper": str(1 - F(REFINED_CUTOFF, Q)),
        "overlapping_canonical_witness_boxes": overlaps,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the certificate with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true", help="use independent directed rounding")
    args = parser.parse_args()
    check_hashes(HERE / "INPUTS.sha256", HERE)
    flags = ["-DREFERENCE_INTERVALS"] if args.reference else [
        "-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with TemporaryDirectory(prefix="pell-class-5-1-") as directory:
        work = Path(directory)
        input_path = work / "input.tsv"
        with input_path.open("wb") as target:
            subprocess.run(["python3", "-IB", HERE / "audit.py"], stdout=target, check=True)
        replay_cover(work, input_path, flags)
        witnesses = read_witnesses(work)
        accounting, phases = verify_census(INPUTS, witnesses)
        steering, found = certify_native(work, flags, witnesses, phases)
        critical = exclusion(work, phases, witnesses, found, flags)
        print(json.dumps({
            "class": [5, 1], "period": PERIOD, "grid_denominator": Q,
            "closed_inherited_retention_numerators": RETENTION,
            "closed_inherited_strength_numerators": [Q - RETENTION[1], Q - RETENTION[0]],
            "score_threshold": "14/5", "stage_accounting": accounting,
            "r518_excluded_ordinals": sorted(phases.keys() - witnesses.keys()),
            "critical_exclusion": critical, "steering_loops_at_identity_and_tag_0": steering,
            "native_witnesses": found,
        }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
