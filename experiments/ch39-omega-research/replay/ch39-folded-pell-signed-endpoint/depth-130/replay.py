"""Replay the approved strict depth-130 endpoint certificate."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
APPROVED = HERE / "approved"
ARCHIVE = APPROVED / "r557"
R556 = ARCHIVE / "inputs/r556-depth129"
PINNED = (
    R556 / "inputs/original-endpoint/archive"
    / "sshx-r546-physical-closure-and-sharper-bound.yxuCor1a"
    / "strict-119-port-audit/relocated case/pinned"
)
LOCALIZATION = (
    R556 / "inputs/r555-depth128/inputs/trial-archive"
    / "sshx-r548-after-restart.6YwqxkxV/depth120-123-equality/audit_endpoint.py"
)
NATIVE = "ch39-folded-pell-native-language.py"


def pinned(path, digest):
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == digest, path
    return payload


def manifest(path, digest):
    for line in pinned(path, digest).decode().splitlines():
        checksum, name = line.split("  ", 1)
        pinned(path.parent / name, checksum)


def execute(script, *args):
    return subprocess.run(
        [sys.executable, "-IBS", str(script), *args],
        cwd=script.parent,
        env={"LC_ALL": "C"},
        capture_output=True,
        check=False,
    )


def replay(script, receipt, *args, relocate_paths=False):
    run = execute(script, *args)
    assert run.returncode == 0, (script, run.stderr.decode(errors="replace"))
    assert Path(f"{receipt}.exit").read_bytes() == b"0\n", receipt
    assert run.stderr == Path(f"{receipt}.stderr").read_bytes(), receipt
    original = Path(f"{receipt}.stdout").read_bytes()
    if not relocate_paths:
        assert run.stdout == original, receipt
        return json.loads(original)

    fresh, archived = json.loads(run.stdout), json.loads(original)
    for name, artifact in fresh["captures"].items():
        for stream, path in artifact["paths"].items():
            previous = Path(archived["captures"][name]["paths"][stream])
            assert previous.is_absolute() and previous.parts[-2:] == ("captures", f"{name}.{stream}")
            assert Path(path) == ARCHIVE / "captures" / previous.name
            artifact["paths"][stream] = str(previous)
    assert fresh == archived, receipt
    return archived


def physical_overlap(solver, native, budget, frontier, ratio):
    """Classify the physical orientation using the landed prefix solver."""
    budget.configure_grid(solver["GRID"])
    assert budget.GRID == ratio["ratio_denominator"]
    lower, upper = ratio["closed_window_numerators"]
    a, b = map(Fraction, ratio["strength_bracket"])
    box = budget.I
    c = box.make(1 - b, 1 - a)
    e = box.make(a / (2 - a), b / (2 - b))
    gains = solver["context_gains"](native, budget, c, e)
    layer = solver["prefix_classes"](native.ROWS, gains, box, 56)
    contexts = sorted({context for _, context in layer})
    expected = {
        (item["physical_suffix"], item["prefix_centers"], item["prefix_context"]): item
        for item in ratio["overlap_classes"]
    }
    assert len(expected) == len(ratio["overlap_classes"])
    overlaps = Counter()
    for canonical in frontier:
        word = canonical.translate(native.SWAP)
        assert word.endswith("231")
        factors = {}
        for context in contexts:
            current, value = context, budget.ONE
            for row in word:
                value *= gains[current][row]
                current = (current + row)[-solver["MEMORY"]:]
            factors[context] = value

        classes, joins = Counter(), Counter()
        for (centers, context), (inlet, count) in layer.items():
            image = inlet * factors[context]
            if image.hi < lower:
                side = "below"
            elif image.lo > upper:
                side = "above"
            else:
                side = "overlap"
                item = expected.pop((word, centers, context))
                assert centers + word.count("3") == 44 and item["joins"] == count
                inlet_lo, inlet_hi = item["prefix_ratio_numerators"]
                terminal_lo, terminal_hi = item["terminal_ratio_numerators"]
                assert inlet.lo <= inlet_lo <= inlet_hi <= inlet.hi
                assert image.lo <= terminal_lo <= terminal_hi <= image.hi
                overlaps[word] += count
            classes[side] += 1
            joins[side] += count
        archived = ratio["grouped"]["per_suffix"][canonical]
        assert classes == archived["classes"] and joins == archived["joins"]
    assert not expected
    assert sum(overlaps.values()) == ratio["grouped"]["joins_by_position"]["overlap"]
    return overlaps


def main(source):
    sys.dont_write_bytecode = True
    manifest(ARCHIVE / "SHA256SUMS", "69f844c1380c1eff55e76cc6d8b40880a052a359bc1af63244aa85614d472e9c")
    manifest(R556 / "SHA256SUMS", "3568a5dcecdb63057e601479d31670e4d7c6af4591dd4eb84a44293d6392ed2e")
    pinned(APPROVED / "r557-envelope.json", "ca27b370f5000ef976bf8bda24347804a852825f71fce7030ab4732db7791447")
    review = json.loads(pinned(
        APPROVED / "r558-review.json", "8acbae6c4a7b2acf5bf7c3fabf4598d94405a512a1cedd467cf4c9946c8919c3"
    ))["conclusion"]
    assert review["verdict"] == "approve"
    language = source.parent / NATIVE
    pinned(language, "f74f6971d261039df55f2c9f084964942fa3ee4aa513306ef15f9c60631d3f08")
    physical = execute(language)
    assert physical.returncode == 0 and physical.stderr == b"", physical.stderr
    assert b"64 native generators, 576 frames and 36,864 generator transitions verified." in physical.stdout

    sys.path.insert(0, str(source))
    import native_census as native
    import signed_budget as budget
    import three_pair_gap as signed

    solver = run_path(str(source / "depth-119/replay.py"))
    equality = run_path(str(source / "depth-101/check_equality.py"))
    pins = json.loads((source / "depth-119/inputs.json").read_bytes())
    three = equality["pinned"](PINNED / "three-pair.json", pins["three_pair_sha256"])
    gap = equality["pinned"](PINNED / "tight-gap.json", pins["tight_gap_sha256"])
    adaptive = equality["pinned"](PINNED / "adaptive.json", pins["adaptive_sha256"])
    finite = equality["pinned"](
        PINNED / "finite.json", "c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09"
    )
    frontier, _, _ = solver["check_frontier"](three, gap, equality, signed, native)
    counts = solver["check_language"](frontier, three, gap, native, budget, signed, 56)
    assert sum(counts.values()) * len(frontier) == 58 * 3**56

    captures = ARCHIVE / "captures"
    ratio = replay(ARCHIVE / "verify_ratio130.py", captures / "ratio130")
    assert ratio["depth"] == 130 and ratio["threshold"] == "196/25"
    assert ratio["root"] == 0 and ratio["physical_terminal_tag"] == 4
    assert ratio["prefix_tag_counts"] == {str(tag): count for tag, count in counts.items()}
    assert set(frontier) == set(ratio["grouped"]["per_suffix"])
    overlaps = physical_overlap(solver, native, budget, frontier, ratio)

    localization = run_path(str(LOCALIZATION))
    bracket, e_window, roots, removed, ledger = localization["signed_cover"](three, gap, finite, adaptive)
    assert bracket == tuple(map(Fraction, ratio["strength_bracket"])) == signed.BRACKET
    assert roots == set(frontier)
    lo, hi = (Fraction(n, solver["GRID"]) for n in ratio["closed_window_numerators"])
    assert lo < e_window[0] < e_window[1] < hi
    # signed_cover reconstructs the exact weak-hit interval and checks its outward
    # rounding onto the E window. The tree below uses the full dyadic window.
    e_numerators = tuple(map(int, review["archived_E_cut"]["closed_window_numerators"]))
    assert ledger["closed_ratio_window_e105"] == e_numerators
    profile = gap["admitted_tails"]["E"][1]
    assert profile == finite["signed"]["E"][1]
    loop = profile["loop_tag"]
    assert native.tagged(profile["root_entry"]) == native.tagged(profile["period"], loop) == loop
    assert native.tagged(profile["ending"], loop) == profile["terminal_tag"] == 4

    replay(R556 / "verify_depth129.py", R556 / "captures/depth129")
    tree = replay(ARCHIVE / "verify_signed130_fast.py", captures / "signed130", "130")
    physical_removed = {word.translate(native.SWAP) for word in removed}
    assert tree["archived_signed_removed_joins"] == {word: overlaps[word] for word in physical_removed}
    partition = replay(ARCHIVE / "verify_partition.py", captures / "verification", relocate_paths=True)
    assert partition["remaining_joins_upper"] == tree["residual_joins_upper"] == 0
    assert partition["archive_signed_largest_negative_upper_e105"] == ledger["R529_max_negative_e105"]
    del partition["captures"]
    return {
        "depth": 130,
        "closed_strength_bracket": ratio["strength_bracket"],
        "squared_threshold": ratio["threshold"],
        "physical_root": 0,
        "terminal_tag": 4,
        "terminal_ending": "231",
        "terminal_actions": ratio["tag_actions_checked"],
        "prefix_rows": ratio["prefix_rows"],
        "prefix_tag_counts": counts,
        "overlap_total_centers": 44,
        "ratio_denominator": ratio["ratio_denominator"],
        "closed_window_numerators": ratio["closed_window_numerators"],
        "archived_E_window_numerators_e105": ledger["closed_ratio_window_e105"],
        "remaining_roots_after_E": len(overlaps) - len(removed),
        **partition,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run the replay with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parent,
                        help="existing experiments ch39-folded-pell-signed-endpoint directory")
    arguments = parser.parse_args()
    print(json.dumps(main(arguments.source.resolve()), indent=2, sort_keys=True, allow_nan=False))
