"""Replay the same-pencil whole-spread exclusion at trial 14329/1000."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

ROOT = Path(__file__).resolve().parent
LOW = ROOT / "verify_full_spread.py"
HIGH = ROOT / "verify_reference_secant.py"
PINS = {
    LOW: "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967",
    HIGH: "dc1e121c94e8c83d7f6c002c2f6e91874725f9ae4c622da652a2c50474bddb19",
}
A = Q(671, 5000)
TRIAL = Q(14329, 1000)
MARGIN = Q(1, 10000)
BARE_END, BRIDGE_START, SEAM, TAIL_START = map(Q, (".110", ".302", ".350", ".460"))


def load(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == PINS[path], path
    namespace = {"__name__": "reference_donor", "__file__": str(path)}
    exec(compile(data, str(path), "exec"), namespace)
    assert namespace["A"] == Q(67, 500)
    namespace.update(A=A, TRIAL=TRIAL, MARGIN=MARGIN)
    assert namespace["budget"](Q(0)) == Q(50, 3)*A*A
    return namespace


def bridge_bands():
    # Each crossing decreases by 1/1000 on successive closed 2/1000 bands.
    for i in range(24):
        lo = BRIDGE_START + Q(i, 500)
        hi = lo + Q(1, 500)
        u = Q(294-i, 1000)
        slope = Q(101, 200) if hi <= Q(".322") else Q(51, 100)
        if hi <= Q(".330"):
            coarse, early_gain, fine = Q(".16"), Q(1), Q(".095")
        elif hi <= Q(".342"):
            coarse, early_gain, fine = Q(".15"), Q("1.1"), Q(".090")
        else:
            coarse, early_gain, fine = Q(".13"), Q("1.2"), Q(".090")
        yield lo, hi, u, fine, slope, coarse, early_gain


def replay():
    assert A == 3-TRIAL/5 and 4*A == Q(671, 1250)
    assert TRIAL == Q(1433, 100)-Q(1, 1000)
    low, high = load(LOW), load(HIGH)
    partition = low["closed_partition"]

    u = Q(2, 5)
    low["crossing"](u)
    low["reciprocal"](low["OLD_V"], low["budget"](Q(0)))
    bare_excess = low["minimum"](
        lambda y: (2+low["OLD_K"])*u*(1-A-u-y)-low["budget"](y),
        Q(0), BARE_END,
    )
    assert bare_excess > MARGIN
    bare = dict(closed_y=["0", str(BARE_END)], reference_mark=str(u),
                exact_excess=str(bare_excess), method="constant marked cost")
    low_rows = [low["cover"](*band) for band in low["BANDS"] if band[1] <= BRIDGE_START]
    low_witnesses = [row for row in low_rows if row["branch"] == "signed witnesses"]
    assert low_witnesses and max(row["phase_ceiling_e12"] for row in low_witnesses) < 0

    bridge, upper, points = [], [], set()
    default_coarse, default_gain = high["COARSE"], high["EARLY_GAIN"]
    for lo, hi, u, fine, slope, coarse, early_gain in bridge_bands():
        assert 0 < early_gain <= high["GAIN"]
        high.update(COARSE=coarse, EARLY_GAIN=early_gain)
        row, used = high["cover"](lo, hi, u, fine, slope)
        bridge.append(dict(row, coarse_f_cap=str(coarse), coarse_gram_gain=str(early_gain)))
        points.update(used)
    high.update(COARSE=default_coarse, EARLY_GAIN=default_gain)
    for band in high["BANDS"]:
        row, used = high["cover"](*band)
        upper.append(dict(row, coarse_f_cap=str(default_coarse), coarse_gram_gain=str(default_gain)))
        points.update(used)
    tail = high["tail"](TAIL_START, 4*A, Q(43, 200))
    assert Q(tail["exact_excess"]) == Q(23, 10000)

    phases = high["phase_certificate"](points)
    assert phases["ceiling_e12"] < 0
    assert phases["distinct_floors"] == len(points)
    low_faces, bridge_faces, upper_faces = (
        [tuple(map(Q, row["closed_y"])) for row in rows]
        for rows in ([bare]+low_rows, bridge, upper+[tail])
    )
    partition(low_faces, Q(0), BRIDGE_START)
    partition(bridge_faces, BRIDGE_START, SEAM)
    partition(upper_faces, SEAM, 4*A)
    partition(low_faces+bridge_faces+upper_faces, Q(0), 4*A)

    high_witnesses = [row for row in bridge+upper if "squared_gap_e12" in row]
    total = dict(
        low_bands=1+len(low_rows), bridge_bands=len(bridge), upper_bands=len(upper)+1,
        low_witness_y_tiles=sum(row["y_tiles"] for row in low_witnesses),
        low_witness_z_strips=sum(row["z_strips"] for row in low_witnesses),
        low_cells=sum(row["cells"] for row in low_witnesses),
        low_phase_tiles=sum(row["phase_tiles"] for row in low_witnesses),
        low_phase_floors_counted_per_band=sum(row["phase_floors"] for row in low_witnesses),
        high_witness_y_panels=sum(row["y_panels"] for row in high_witnesses),
        high_signed_quadratic_checks=sum(row["quadratic_checks"] for row in high_witnesses),
        high_min_squared_gap_floor_e12=min(row["squared_gap_e12"] for row in high_witnesses),
        high_min_affine_sign_floor_e12=min(row["affine_sign_e12"] for row in high_witnesses),
        global_phase_ceiling_upper_e12=max(phases["ceiling_e12"],
                                           *(row["phase_ceiling_e12"] for row in low_witnesses)),
    )
    assert total["high_min_squared_gap_floor_e12"] > 0
    assert total["high_min_affine_sign_floor_e12"] > 0
    assert total["global_phase_ceiling_upper_e12"] < 0
    return {
        "trial": str(TRIAL), "A": str(A), "a_scope": ["0", str(A)],
        "strict_global_upper_bound": str(TRIAL), "closed_y": ["0", str(4*A)],
        "interior_seams": [str(BRIDGE_START), str(SEAM), str(TAIL_START)],
        "original_mark": str(Q(5427, 20000)),
        "signed_comparison_target_margin": str(MARGIN),
        "low": [bare]+low_rows, "bridge": bridge, "upper": upper+[tail],
        "coverage_counts": total, "bridge_and_upper_phase": phases,
        "donors": {path.name: digest for path, digest in PINS.items()},
        "phase_donor_sha256": high["SOURCE_SHA"],
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True))
