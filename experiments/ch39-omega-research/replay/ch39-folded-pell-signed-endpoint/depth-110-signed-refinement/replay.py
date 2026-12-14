#!/usr/bin/env python3
"""Replay the conditional depth-110 parent screen from landed #3808."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile


REPLAY_ROOT = Path(__file__).resolve().parents[2]
SIGNED = "ch39-folded-pell-signed-endpoint"
CAPACITY = f"{SIGNED}/depth-110-capacity"
INPUTS = f"{CAPACITY}/input"
PINS = {
    f"{CAPACITY}/replay.py": "c81f6bfa55908c376e3aadb24b4b66f4035d20664dc8ae58cbcdd83d77062471",
    f"{INPUTS}/screen-input.json": "6c467b1419473df16b5f6f5277474110d7136d83984c4b9504380783b87a520b",
    f"{INPUTS}/previous/report.json": "3c9454e23d3726c6478f3d8587437b55f682df725026ba244863bfddbd5a0a65",
    f"{INPUTS}/inputs/tight-gap-3794.json": "839827be782fb9acca00b8fcda316b52470c9fee778b5cf10eccbbb721eba23c",
    f"{INPUTS}/inputs/finite-100-3795.json": "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09",
    f"{SIGNED}/native_census.py": "c420204800002d9f220ce73ee2891b7df5acb06a77a7d0908694266bb7d65680",
    f"{SIGNED}/signed_budget.py": "1d95208e0cdf1b2bc7c0696d2f7b6f4a114b0604b554953e64adf18ca6104521",
    f"{SIGNED}/three_pair_gap.py": "526a53614cb07c65ad4a1743f91259339498ed3099754228db70c9c5e8cc2715",
    "ch39-folded-pell-global-tail/interval_guide.py": "1540bf02e492ff2891c5358b995bc21b76b5722bb746de943263193a74cb7c5d",
    "ch39-folded-pell-native-language.py": "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08",
}
LEDGER_SHA256 = "2af8feeee5eb8bc1645b714272bdc81d07e2a78658f0a8453fa1f0c1cd22ac14"
OUTPUT_SHA256 = "bb2abcb46b62c8deb565d9bacf9295962fa9ba2684da8aa025935365ee1f1016"
CONTROL = "111123132231132231132231132231131322311322311322311322311322312312312132132"
CONTROL_CHARGE = 27_016_470_642_994


def check_digest(data, digest, label):
    actual = sha256(data).hexdigest()
    if actual != digest:
        raise ValueError(f"SHA-256 mismatch for {label}: expected {digest}, got {actual}")
    return data


def verify_sources(root):
    for name, digest in PINS.items():
        check_digest((root / name).read_bytes(), digest, name)


def load_ledger(path, root):
    try:
        raw = path.read_bytes()
    except FileNotFoundError:
        raw = subprocess.check_output([
            sys.executable, "-IBS", str(root / CAPACITY / "replay.py"), str(root / INPUTS),
        ])
        check_digest(raw, LEDGER_SHA256, "regenerated #3808 ledger")
        with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as temp:
            staged = Path(temp.name)
            try:
                temp.write(raw)
                temp.close()
                staged.replace(path)
            finally:
                staged.unlink(missing_ok=True)
    return json.loads(check_digest(raw, LEDGER_SHA256, path))


def screen(root, ledger):
    sys.path.insert(0, str(root / SIGNED))
    import native_census as native
    import signed_budget as budget
    from three_pair_gap import compare

    science = json.loads((root / INPUTS / "screen-input.json").read_bytes())
    scope, model = science["scope"], science["model"]
    assert ledger["scope"] == scope
    assert ledger["inherited_conditions"] == science["inherited_conditions"]
    assert (scope["depth"], scope["physical_root"], scope["refinement_max_suffix_length"]) == (110, 0, 76)
    assert scope["strict_excess_threshold"] == "196/25"
    assert model["signed_grid_denominator"] == 10**105
    budget.configure_grid(model["signed_grid_denominator"])
    eta_lo, eta_hi = map(Fraction, scope["closed_eta_bracket"])
    c = budget.I.make(1 - eta_hi, 1 - eta_lo)
    e = (1 - c) / (1 + c)
    terminal = budget.I(*scope["terminal_ratio_e105"])

    # Compare in canonical orientation. Check both admitted orientations of E.
    canonical_tail, physical_tail = model["admitted_tails"]["E"]
    for tail in (canonical_tail, physical_tail):
        loop = tail["loop_tag"]
        assert native.tagged(tail["root_entry"]) == loop
        assert native.tagged(tail["period"], loop) == loop
        assert native.tagged(tail["ending"], loop) == tail["terminal_tag"]
    assert (canonical_tail["terminal_tag"], physical_tail["terminal_tag"]) == (10, 4)
    for field in ("period", "ending"):
        assert canonical_tail[field].translate(native.SWAP) == physical_tail[field]
    reference = canonical_tail["period"] * model["reference_repeats"]["E"] + canonical_tail["ending"]
    _, reference_states, _ = budget.matched_path(reference, terminal, budget.BROAD, c, e, passes=10)

    charges = Counter()
    for row in ledger["strata"]:
        child, charge = row["canonical_suffix"], row["combined_ceiling"]
        assert len(child) == 76 and row["tag"] in (4, 10) and charge >= 0
        if row["tag"] == 4:
            charges[child[1:]] += charge
        else:
            assert charge == 0
    original = ledger["counts_by_physical_tag"]["4"]["combined_ceiling"]
    assert original == sum(charges.values()) == 20_480_887_556_244_938
    assert charges[CONTROL] == CONTROL_CHARGE
    parents = [CONTROL] + [word for word, charge in charges.most_common() if word != CONTROL and charge]
    assert len(parents) == 87

    records = []
    for word in parents:
        assert len(word) == 75
        native.check_mirror(word)
        _, states, _ = budget.matched_path(word, terminal, budget.BROAD, c, e, passes=7)
        shared, gain = compare(reference, reference_states, word, states, terminal, c, e, 4)
        row = {"canonical_suffix": word, "charge": charges[word], "shared_suffix": shared,
               "four_e105": budget.pair(gain)}
        if gain.hi >= 0:
            _, gain = compare(reference, reference_states, word, states, terminal, c, e, 12)
            row["twelve_e105"] = budget.pair(gain)
        row["excluded"] = gain.hi < 0
        records.append(row)

    assert records[0]["four_e105"][1] < 0
    excluded = sum(row["charge"] for row in records if row["excluded"])
    residual = sum(row["charge"] for row in records if not row["excluded"])
    assert sum(row["excluded"] for row in records) == 81
    assert original - excluded == residual == 563_892_168_120_106
    records.append({"excluded_charge": excluded, "original_ceiling": original,
                    "result_ceiling": residual, "screened_parents": len(parents)})
    return "".join(json.dumps(row, sort_keys=True, allow_nan=False) + "\n" for row in records).encode("ascii")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    sys.dont_write_bytecode = True
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, default=Path("depth-110.json"),
                        help="ledger cache to verify or generate")
    args = parser.parse_args()
    verify_sources(REPLAY_ROOT)
    data = screen(REPLAY_ROOT, load_ledger(args.ledger, REPLAY_ROOT))
    check_digest(data, OUTPUT_SHA256, "generated JSONL")
    sys.stdout.buffer.write(data)


if __name__ == "__main__":
    main()
