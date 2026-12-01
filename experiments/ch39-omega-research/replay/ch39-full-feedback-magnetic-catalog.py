"""Intersect a full-strength feedback target cover with certified actual-zero Wilson indices."""

import argparse
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 512
COUNT = 77152
SOURCES = {
    "ch39-light-yukawa-global-cover.py": "8606b26d3bc5465336ea984d8e4f79fcdafee8a5bc1a1ba74284809f365adb0c",
    "ch39-free-reference-real-zero-candidates.py": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    "ch39-integer-only-joint-box-clock.py": "042d619bc24cc07727756518cf29100a706548261320c33f3bdaf49f6e0fc42e",
    "ch39-free-torus-magnetic-cover.py": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-free-reference-candidate-magnetic-index.py": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
}
INPUTS = {
    "feedback_cover": "da7fae095b0bda2201857d27ba074edabdf1e8569f2ffe07358aa34818156929",
    "frozen_heights": "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef",
    "extension_heights": "845ab8056696d8f11d5fdd8d7128e34f872135925b8698263e564eb612ccf15b",
    "candidate_manifest": "bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa",
    "magnetic_audit": "cab0d01011dd64ed986675f4b88b5497ac33432462014058f3c03e2769e4ccfd",
}


def pinned(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"{path}: SHA-256 mismatch")
    return raw


def digest(values):
    return sha256(json.dumps(values, sort_keys=True, separators=(",", ":")).encode("ascii")).hexdigest()


def feedback_tiles(path):
    raw = pinned(path, INPUTS["feedback_cover"])
    data = json.loads(raw.splitlines()[-1])
    assert data["grid"] == 1024 and data["target_area_upper"] == "213/4096"
    rows = data["target_partition"]["remaining"]
    assert len(rows) == 426 and {tuple(r) for r in rows} == {
        tuple(row["target"]) for row in data["pair_partition"]["remaining"]}
    targets = set()
    for i, j, width in rows:
        assert width == 8 and i % 8 == j % 8 == 0
        assert 0 <= i < 512 and 0 <= j < 1024
        targets.add((i//8, j//8))
        targets.add((127-i//8, 127-j//8))
    assert len(targets) == 852
    return targets


def read_heights(zeros, extension):
    first = zeros.frozen_codes()  # Verifies the digest, endpoints and zero count.
    if extension is None:
        extra, endpoints = zeros.extension_codes()
        assert endpoints == [72152, COUNT]
        raw = b"".join(code.to_bytes(12, "big") for code in extra)
        assert sha256(raw).hexdigest() == INPUTS["extension_heights"]
    else:
        raw = pinned(extension, INPUTS["extension_heights"])
        extra = [int.from_bytes(raw[i:i+12], "big") for i in range(0, len(raw), 12)]
    codes = first + extra
    assert len(first) == 72152 and len(codes) == COUNT
    assert all(a < b for a, b in zip(codes, codes[1:]))
    return codes


def select(codes, floors, targets, old):
    # A 512-cell lies in one feedback tile (128 per turn) and is one old magnetic cell.
    denominator = 2**177
    shortest = (denominator, 0, 0)
    inside, outside_old = [], []
    for number, code in enumerate(codes, 1):
        coords = []
        for chord, floor in zip((724, 804), floors, strict=True):
            low = GRID*(2*code-1)*floor
            high = GRID*(2*code+1)*(floor+1)
            lift, offset = divmod(low, denominator)
            margin = min(offset, (lift+1)*denominator-high)
            if margin <= 0:
                raise ArithmeticError(f"index {number}, chord {chord}: closed grid boundary")
            shortest = min(shortest, (margin, number, chord))
            coords.append(lift % GRID)
        i, j = coords
        if (i//4, j//4) in targets:
            inside.append(number)
            if (i, j) not in old:
                outside_old.append(number)
    margin, number, chord = shortest
    return inside, outside_old, {"lower_e12_cell": margin*10**12//denominator,
                                 "number": number, "chord": chord}


def magnetic_lists(manifest, audit):
    source = json.loads(pinned(manifest, INPUTS["candidate_manifest"]))
    table = json.loads(pinned(audit, INPUTS["magnetic_audit"]))
    original = source["frozen"]["candidate_indices"] + source["extension"]["candidate_indices"]
    three = table["index_three_numbers"]
    assert table["tested"] == len(set(original)) == 3625
    assert table["statuses"] == {"invertible": 3625} and not table["uncertified_numbers"]
    assert table["rows_sha256"] == "29820957f532164268054879f7362576e961c6b32ec641006aa935b1205d82b5"
    assert len(three) == 903 and set(three) <= set(original)
    assert digest(three) == "23ed460ab336c0dad82984e724f8c2ed6c1943f50859bcc7f173fd3eaa0d38d7"
    return set(original), set(three)


def additional_indices(numbers, codes, zeros):
    from flint import arb, ctx
    scanner = import_module("ch39-free-reference-candidate-magnetic-index")
    base, a, b = [(1-arb(k)/1734).acos() for k in zeros.CHORDS]
    frequencies = (a-base, b-base)
    ctx.prec = 128
    matrix_data = scanner.prepare()
    rows = []
    for number in numbers:
        height = zeros.height_ball(codes[number-1])
        row = scanner.certify(matrix_data, tuple(f*height for f in frequencies))
        assert row["status"] == "invertible"
        rows.append({"zero": number, **row})
    return rows


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("feedback_cover", type=Path)
    parser.add_argument("candidate_manifest", type=Path)
    parser.add_argument("magnetic_audit", type=Path)
    parser.add_argument("--extension", type=Path, help="certified 5000-height u96be file")
    args = parser.parse_args()

    for filename, checksum in SOURCES.items():
        pinned(ROOT/filename, checksum)
    zeros = import_module("ch39-free-reference-real-zero-candidates")
    boxes = import_module("ch39-free-torus-magnetic-cover")
    for filename, checksum in boxes.SOURCES.items():
        pinned(ROOT/filename, checksum)
    old = boxes.old_zero_cover()
    assert len(old) == 14400
    assert digest(sorted(old)) == "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    targets = feedback_tiles(args.feedback_cover)
    zeros.ctx.prec = 160
    zeros.ctx.threads = 1
    codes = read_heights(zeros, args.extension)
    floors = zeros.integer_slope_floors()
    inside, remaining, margin = select(codes, floors, targets, old)
    measured, three = magnetic_lists(args.candidate_manifest, args.magnetic_audit)
    missing = sorted(set(remaining)-measured)
    assert missing == [15367, 59480]
    extra = additional_indices(missing, codes, zeros)
    joint = sorted(set(remaining) & (three | {r["zero"] for r in extra if r["I"] == 3}))
    assert (len(inside), len(remaining), len(joint)) == (4062, 764, 287)
    print(json.dumps({
        "total": COUNT, "target_area_upper": "213/4096", "inside_feedback_cover": len(inside),
        "after_old_zero_cells": len(remaining), "measured_in_old_table": len(remaining)-len(missing),
        "old_zero_cells": len(old), "turn_slopes_floor_2p96": floors,
        "boundary_margin_512": margin, "additional_magnetic_rows": extra,
        "excluded_by_feedback_cover": COUNT-len(inside),
        "excluded_by_old_zero_cells_inside_cover": len(inside)-len(remaining),
        "excluded_by_point_indices_after_old_zero": len(remaining)-len(joint),
        "inside_feedback_sha256": digest(inside), "after_old_zero_sha256": digest(remaining),
        "excluded_total": COUNT-len(joint), "candidate_count": len(joint),
        "candidate_numbers_sha256": digest(joint), "candidate_numbers": joint,
        "input_sha256": INPUTS, "source_sha256": {**SOURCES, **boxes.SOURCES},
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
