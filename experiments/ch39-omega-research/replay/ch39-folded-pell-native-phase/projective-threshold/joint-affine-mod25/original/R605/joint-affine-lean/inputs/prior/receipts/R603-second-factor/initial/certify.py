"""Replay the rooted raw quotient certificate for X^2+4X+2."""
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
from struct import pack

ROOT = Path(__file__).resolve().parent
SUFFIX = ROOT / "inputs/suffix"
AUDIT = ROOT / "inputs/audit"
BRIDGE = ROOT / "inputs/bridge"
ZERO = (0, 0)
ROWS = "123"
SIDES = "12"
OLD = ("31231", "32132")
LIFTS = tuple(product(range(5), repeat=2))
EXPECTED = {
    "1": {(0, 4), (1, 1), (2, 3), (3, 0), (4, 2)},
    "2": {(0, 0), (0, 3), (2, 0), (2, 1), (3, 2), (3, 3)},
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def checked_inputs():
    manifest = json.loads((ROOT / "inputs/manifest.json").read_bytes())
    for relative, entry in manifest.items():
        path = ROOT / relative
        assert path.stat().st_size == entry["bytes"]
        assert digest(path) == entry["sha256"], relative
    suffix_manifest = json.loads((SUFFIX / "inputs/manifest.json").read_bytes())
    for name in ("dyadic.py", "native.py", "r597-primitive.md"):
        relative = f"r599/{name}"
        assert digest(SUFFIX / "inputs" / relative) == suffix_manifest[relative]["sha256"]
    assert digest(SUFFIX / "runs/final/stdout") == "f806a91647a096e212fa94003c0e8a64fe66f792694ed989140cc1cdcd40bece"
    audit_manifest = json.loads((AUDIT / "evidence.json").read_bytes())["files"]
    model = "inputs/r599/frame-model.json"
    assert digest(AUDIT / model) == audit_manifest[model]["sha256"]
    bridge_manifest = json.loads((BRIDGE / "inputs.json").read_bytes())
    bridge = "inputs/r601/Mod25Bridge.lean"
    assert digest(BRIDGE / bridge) == bridge_manifest[bridge]["sha256"]
    for base, run in ((SUFFIX, "final"), (AUDIT, "native"), (BRIDGE, "mod25-consumer")):
        separator = "." if base == BRIDGE else "/"
        path = base / "runs"
        assert (path / (run + separator + "exit")).read_text().strip() == "0"
        assert not (path / (run + separator + "stderr")).read_bytes()
    return json.loads((AUDIT / model).read_bytes())


def load_original():
    cwd = Path.cwd()
    try:
        os.chdir(SUFFIX)
        return run_path(str(SUFFIX / "verify.py"))
    finally:
        os.chdir(cwd)


def native_frames(model, core):
    recurrence = core["RECURRENCE"]
    assert model["pinned_native_gate_commit"] == recurrence["NATIVE_COMMIT"]
    frame_audit = recurrence["verify_frames"](model)
    multiply, scale, transpose = (recurrence[k] for k in ("product", "scale", "transpose"))
    h, bell = recurrence["H"], recurrence["BELL"]
    units = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
    signatures = {
        tuple(scale(recurrence["expand"](recurrence["pinch"](unit, row, Fraction(1, 2))), 64)
              for unit in units): str(row)
        for row in range(1, 4)
    }
    gates = tuple(tuple(map(tuple, gate)) for gate in model["gates_twice"])
    frames = [scale(tuple(tuple(int(i == j) for j in range(4)) for i in range(4)), 2)]
    indices = {frames[0]: 0}
    edges = []
    labels = []
    signs = {}
    matching_reader = scale(multiply(multiply(transpose(h), bell), h), 4)
    for index, frame in enumerate(frames):
        basis = multiply(frame, h)
        labels.append(signatures[recurrence["projections_for"](basis, units)])
        reader = multiply(multiply(transpose(basis), bell), basis)
        for sign in (1, -1):
            if reader == scale(matching_reader, sign):
                signs[index] = sign
        targets = []
        for gate in gates:
            nxt = tuple(tuple(entry // 2 for entry in row) for row in multiply(gate, frame))
            if nxt not in indices:
                indices[nxt] = len(frames)
                frames.append(nxt)
            targets.append(indices[nxt])
        edges.append(tuple(targets))

    subsets = {frozenset({0}): 0}
    pending = deque(subsets)
    while pending:
        subset = pending.popleft()
        tag = subsets[subset]
        assert bool(subset.intersection(signs)) == (tag in core["ACCEPTING"])
        for row in ROWS:
            target = frozenset(dst for src in subset for dst in edges[src] if labels[dst] == row)
            expected = core["tag_after"](row, tag)
            if target not in subsets:
                subsets[target] = expected
                pending.append(target)
            assert subsets[target] == expected
    assert len(frames) == 576 and len(subsets) == 24 and len(signs) == 16
    assert set(subsets.values()) == set(range(16))

    def address(word):
        paths = {0: ()}
        for row in word:
            following = {}
            for src, addresses in paths.items():
                for index, dst in enumerate(edges[src]):
                    if labels[dst] == row:
                        following.setdefault(dst, addresses + (index,))
            paths = following
        addresses, sign = min((path, signs[dst]) for dst, path in paths.items() if dst in signs)
        frame = 0
        for row, index in zip(word, addresses, strict=True):
            frame = edges[frame][index]
            assert labels[frame] == row
        assert signs[frame] == sign
        return {"addresses_zero_based": addresses, "bell_sign": sign}

    return {**frame_audit, "reachable_subsets": len(subsets),
            "subset_edges": 3 * len(subsets), "tags": len(set(subsets.values()))}, address


def prime_certificate(archive, core):
    ring = core["Ring"](5, 4, 2)
    assert all((x*x+4*x+2) % 5 for x in range(5))
    tagged, archived_read = archive["reachable"](2)
    assert len(tagged) == 315
    base = (core["SEED"], 0, 0, "")
    reached = {base: ""}
    queue = deque([base])
    zeros = []
    while queue:
        payload, tag, centers, tail = key = queue.popleft()
        word = reached[key]
        if tag in core["ACCEPTING"] and ring.readout(payload) == ZERO:
            assert not word or (centers == 1 and tail in ("31", "32"))
            zeros.append({"word": word, "tag": tag, "centers_capped_at_two": centers,
                          "tail": tail, "payload": tuple(map(ring.pair, payload))})
        for row in ROWS:
            nxt = (ring.step(payload, int(row)), core["tag_after"](row, tag),
                   min(2, centers + (row == "3")), (tail + row)[-2:])
            if nxt not in reached:
                reached[nxt] = word + row
                queue.append(nxt)
    plain = {(tuple(map(ring.pair, payload)), tag) for payload, tag, _, _ in reached}
    assert plain == tagged.keys()

    inherited = json.loads((SUFFIX / "runs/final/stdout").read_bytes())
    old_rows = next(row for row in inherited["results"] if row["quadratic_modulo_5"] == [2, 4, 1])
    for suffix, expected in old_rows["nonvanishing_suffixes_modulo_5"].items():
        eligible, readouts, collisions = archive["suffix_table"](tagged, archived_read, suffix)
        assert not collisions
        assert expected == {"eligible_tagged_inlets": len(eligible),
                            "readouts": [[*pair, count] for pair, count in sorted(readouts.items())]}

    suffixes = {}
    for length in range(1, 6):
        for chars in product(ROWS, repeat=length):
            suffix = "".join(chars)
            eligible = 0
            collisions = 0
            for (payload, tag), _ in tagged.items():
                if core["tag_after"](suffix, tag) in core["ACCEPTING"]:
                    eligible += 1
                    collisions += archived_read(payload, suffix) == ZERO
            suffixes[suffix] = {"eligible": eligible, "zeros": collisions}
    assert [s for s in SIDES if suffixes[s]["zeros"]] == list(SIDES)
    assert [s for s in ("11", "12", "21", "22") if suffixes[s]["zeros"]] == []
    assert {s for s, entry in suffixes.items()
            if len(s) == 4 and s[-3:] in ("231", "132") and entry["zeros"] == 0} == {"3231", "3132"}
    return {"tagged_raw_states": len(tagged), "augmented_states": len(reached),
            "augmented_edges": 3*len(reached), "zero_classes": zeros, "suffixes": suffixes,
            "r602_five_row_remainders": old_rows["nonvanishing_suffixes_modulo_5"]}


def ring_operations(archive, core, linear, constant, independent):
    packed = core["Ring"](25, linear, constant)
    if independent:
        pair_step, pair_read = archive["archived_ring"](25, linear, constant)

        def advance(payload, row):
            return archive["representation"](packed, pair_step(tuple(map(packed.pair, payload)), row))

        def read(payload):
            return pair_read(tuple(map(packed.pair, payload)), "")

        return packed, advance, read, pair_step.cache_clear
    return packed, packed.step, packed.readout, packed.step.cache_clear


def lift_certificate(archive, core, u, v, independent, address):
    linear, constant = 4+5*u, 2+5*v
    ring, advance, read, clear = ring_operations(archive, core, linear, constant, independent)
    start = (core["SEED"], 0, "")
    words = {start: ""}
    pending = deque([start])
    graph_hash = sha256()
    eligible = Counter()
    half = defaultdict(set)
    collisions = defaultdict(list)
    while pending:
        payload, tag, tail = state = pending.popleft()
        word = words[state]
        center = advance(payload, 3)
        outcomes = []
        for row in SIDES:
            terminal = core["tag_after"]("3" + row, tag)
            output = 255, 255
            if terminal in core["ACCEPTING"]:
                suffix = (tail + "3" + row)[-4:]
                output = read(advance(center, int(row)))
                group = (suffix, terminal)
                eligible[group] += 1
                if output == ZERO:
                    collisions[group].append(state)
                    half[row].add(group)
            outcomes.append(output)
        targets = []
        for row in SIDES:
            target = (advance(payload, int(row)), core["tag_after"](row, tag), (tail + row)[-2:])
            targets.append(target)
            if target not in words:
                words[target] = word + row
                pending.append(target)
        graph_hash.update(pack("<5HB2s", *payload, tag, tail.encode()))
        for target_payload, target_tag, target_tail in targets:
            graph_hash.update(pack("<5HB2s", *target_payload, target_tag, target_tail.encode()))
        graph_hash.update(bytes((*outcomes[0], *outcomes[1])))

    groups = {}
    for (suffix, tag), count in sorted(eligible.items()):
        classes = collisions[suffix, tag]
        record = {"suffix": suffix, "tag": tag, "eligible_prefix_classes": count,
                  "zero_prefix_classes": len(classes)}
        assert not classes or not any(suffix.endswith(old) for old in OLD)
        if classes:
            key = classes[0]
            word = words[key] + suffix[-2:]
            _, pair_read = archive["archived_ring"](25, linear, constant)
            assert pair_read(tuple((value, 0) for value in core["SEED"]), word) == ZERO
            assert core["tag_after"](word) == tag and word.count("3") == 1
            record["shortest_witness"] = {"word": word, **address(word)}
            record["zero_classes_packed"] = [(*payload, inlet, tail) for payload, inlet, tail in classes]
        groups[f"{suffix}/{tag}"] = record
    assert set(half) == {side for side in SIDES if (u, v) in EXPECTED[side]}
    clear()
    return {"digits": (u, v), "polynomial_ascending": (constant, linear, 1),
            "raw_side_prefix_states": len(words), "side_edges": 2*len(words),
            "graph_sha256": graph_hash.hexdigest(), "zero_sides": sorted(half), "groups": groups}


def summarize(lifts, core, address):
    suffixes = ("1", "2", "31", "32", "131", "132", "231", "232",
                "1231", "2132", "3132", "3231", *OLD)
    rows = {suffix: [] for suffix in suffixes}
    roots = []
    for item in lifts:
        for suffix, outcomes in rows.items():
            hits = [row for row in item["groups"].values()
                    if row["suffix"].endswith(suffix) and row["zero_prefix_classes"]]
            if hits:
                shortest = min((row["shortest_witness"]["word"] for row in hits),
                               key=lambda word: (len(word), word))
                outcomes.append({"digits": item["digits"], "polynomial_ascending": item["polynomial_ascending"],
                                 "shortest_word": shortest, "tag": core["tag_after"](shortest),
                                 "zero_prefix_classes": sum(row["zero_prefix_classes"] for row in hits),
                                 **address(shortest)})
        if item["zero_sides"]:
            roots.append({"digits": item["digits"], "polynomial_ascending": item["polynomial_ascending"],
                          "terminal_rows": item["zero_sides"]})
    assert len(roots) == 11
    assert {suffix: len(rows[suffix]) for suffix in suffixes} == {
        "1": 5, "2": 6, "31": 5, "32": 6, "131": 5, "132": 6, "231": 5, "232": 6,
        "1231": 5, "2132": 6, "3132": 0, "3231": 0, "31231": 0, "32132": 0,
    }
    return {"root_lifts": roots, "excluded_lifts": [item["digits"] for item in lifts if not item["zero_sides"]],
            "roots_by_suffix": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--independent", action="store_true",
                        help="Use the archived pair arithmetic for each mod-25 graph edge")
    args = parser.parse_args()
    model = checked_inputs()
    archive = load_original()
    core = archive["core"]
    frames, address = native_frames(model, core)
    prime = prime_certificate(archive, core)
    lifts = [lift_certificate(archive, core, u, v, args.independent, address) for u, v in LIFTS]
    print(json.dumps({"factor": [2, 4, 1], "prime": prime, "native": frames, "lifts": lifts,
                      "summary": summarize(lifts, core, address)}, sort_keys=True))


if __name__ == "__main__":
    main()
