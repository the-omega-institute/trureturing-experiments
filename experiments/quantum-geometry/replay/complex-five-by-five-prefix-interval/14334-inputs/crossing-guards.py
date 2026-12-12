"""Exact local certificate at 7167/500, using the retained first-minor denominator."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

EVIDENCE = Path(__file__).resolve().parents[3]
R254 = (
    EVIDENCE / "sshx-r254-delivery-verification.tzrzd3wa"
    / "raw14334-first-honest-bound/scratch/verify.py"
)
R254_HASH = "49588f5f43f835bb8d787d2957246dd8d0c58cd745ef8e2a3e07321f2b52ea51"
R254_FIXTURE_HASH = "52905f23a60754350d3ef7c428958f9ea65f79da603a8549f5f1035381bfa1b7"
ACCEPTED = EVIDENCE / "raw-143357-global-root.0hrRkBXG/landed-replay.IaLkas5a"
ACCEPTED_SOURCE_HASH = "860a4c7516a387429f5a7825f75383f9e2a862779477af5bbe8524adbe0004ab"
ACCEPTED_FIXTURE_HASH = "d045f627ae53dd6b2e91770178b0c507703eb2a58fcd0384e2031ed89eb98da9"
BOXES = (
    (F(333, 1000), F(353, 1000), F(0), F(1, 2500), F(23, 50), F(53, 100)),
    (F(333, 1000), F(7, 20), F(0), F(1, 1000), F(12, 25), F(51, 100)),
)
COMPARISON_POINT = (F(341, 1000), F(17, 20000), F(1, 2))
DEPTH_LIMIT = 16
GRID = 10**12

REPLACEMENTS = (
    (
        "    surplus = Nplus / t - 1",
        """    # The inherited inequality with t+d proves the actual surplus is positive.
    # Retain the dependence on r3 = h-y-f+z+delta in the other bound.
    t = F(1, 8) + s + h - yl + F(5, 4) * fu
    surplus = Nplus / t - 1
    assert surplus > 0
    z_surplus_cost = m * Nplus / t**2 * qu / 2""",
    ),
    (
        "m * Nplus / t**2) * qu / 2",
        "m * Nplus / t**2 * F(15, 16)) * qu / 2",
    ),
    (
        "    z_credit = 2 * (s + fl)",
        """    e4_z_gain = rho_lo * (s + (1 + (2 - d) * s) * fl) / 5
    z_credit = 2 * (s + fl) + e4_z_gain - rho_hi * z_surplus_cost""",
    ),
    (
        "    large_spread = scalar + cert.spread_credit * SPREAD_CUT",
        """    spread_credit = F(5, 6) - rho_hi * s / (5 * yl)
    assert spread_credit >= cert.spread_credit
    large_spread = scalar + spread_credit * SPREAD_CUT""",
    ),
)


def load():
    assert sha256(R254.read_bytes()).hexdigest() == R254_HASH
    r254_fixture = R254.with_name("exact.json")
    assert sha256(r254_fixture.read_bytes()).hexdigest() == R254_FIXTURE_HASH
    accepted_source = ACCEPTED / "verify_residual_gram_crossing.py"
    accepted_fixture = ACCEPTED / "residual-gram-crossing.replay.json"
    assert sha256(accepted_source.read_bytes()).hexdigest() == ACCEPTED_SOURCE_HASH
    assert sha256(accepted_fixture.read_bytes()).hexdigest() == ACCEPTED_FIXTURE_HASH
    accepted_result = json.loads(accepted_fixture.read_text())
    assert accepted_result["trial"] == "143357/10000"
    fresh = runpy.run_path(str(R254))
    certificate = fresh["load_certificate"]()
    assert certificate["PREDECESSOR_SHA256"] == ACCEPTED_SOURCE_HASH
    r253_path = fresh["R253"]
    r253_source = r253_path.read_text()
    assert sha256(r253_source.encode()).hexdigest() == fresh["R253_SHA256"]
    start = r253_source.index("def coupled_floors(cell):")
    stop = r253_source.index("\n\ndef residual():", start)
    code = r253_source[start:stop]
    for old, new in REPLACEMENTS:
        assert code.count(old) == 1
        code = code.replace(old, new)
    improved = dict(certificate)
    exec(compile(code, str(r253_path) + " (four local replacements)", "exec"), improved)
    return fresh, certificate, improved


def certify_box(ref, improved, box):
    assert box[3] + box[5] < 1
    margin = improved["MARGIN"]
    counts = Counter()
    cells = 0

    def floor_at(cell):
        nonlocal cells
        cells += 1
        floor, slices = improved["coupled_floors"](cell)
        if floor > margin:
            assert len(slices) == improved["PARTS"]
            counts.update(slices)
        return floor

    methods = (("coupled with retained r3", floor_at),)
    cover = ref["cover"](box, (0, 1, 2), methods, DEPTH_LIMIT)
    assert sum(counts.values()) == improved["PARTS"] * cover["closed_leaves"]
    assert cells == 2 * cover["closed_leaves"] - 1
    assert cover["minimum_floor_down_1e12"] > margin
    return {**cover, "cells_evaluated": cells, "small_spread_slice_counts": dict(counts)}


def main():
    fresh, original, improved = load()
    ref = original["ref"]
    preliminary = ref["check_preliminary"]()
    base_box = fresh["LOCAL_BOX"]
    assert BOXES[0][2] == base_box[2] == 0
    for axis in range(3):
        index = 2 * axis
        assert BOXES[0][index] <= base_box[index] < base_box[index + 1] < BOXES[0][index + 1]
    assert 0 < improved["SPREAD_CUT"] < ref["SPREAD"]

    point = tuple(x for value in COMPARISON_POINT for x in (value, value))
    assert base_box[3] < point[2] <= BOXES[1][3]
    assert all(BOXES[1][i] <= point[i] <= BOXES[1][i + 1] for i in (0, 2, 4))
    original_point, original_slices = original["coupled_floors"](point)
    improved_point, improved_slices = improved["coupled_floors"](point)
    assert original_point < 0 and not original_slices
    assert improved_point > improved["MARGIN"] and len(improved_slices) == improved["PARTS"]
    comparisons = {
        "point_y_f_q": COMPARISON_POINT,
        "original_floor_rounded_up": -F((-original_point * GRID) // 1, GRID),
        "new_floor_rounded_down": F((improved_point * GRID) // 1, GRID),
    }

    covers = [certify_box(ref, improved, box) for box in BOXES]
    minimum = min(cover["minimum_floor_down_1e12"] for cover in covers)
    print(json.dumps({
        "trial": ref["TRIAL"],
        "crossing": ref["s"],
        "r254_box": base_box,
        "r254_verifier_sha256": R254_HASH,
        "r254_fixture_sha256": R254_FIXTURE_HASH,
        "r253_verifier_sha256": fresh["R253_SHA256"],
        "accepted_143357_head": original["PREDECESSOR_HEAD"],
        "accepted_143357_verifier_sha256": ACCEPTED_SOURCE_HASH,
        "accepted_143357_fixture_sha256": ACCEPTED_FIXTURE_HASH,
        "preliminary": preliminary,
        "spread_cut": improved["SPREAD_CUT"],
        "spread_upper": ref["SPREAD"],
        "working_margin": improved["MARGIN"],
        "comparison": comparisons,
        "minimum_floor_down_1e12": minimum,
        "total_closed_leaves": sum(cover["closed_leaves"] for cover in covers),
        "closed_boxes": covers,
    }, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
