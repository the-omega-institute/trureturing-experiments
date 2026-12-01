"""Replay inverse fine-structure spreads on six magnetic boxes and two zeta zeros."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import runpy
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
MAGNETIC_REPLAY = "ch39-magnetic-box-free-gauge.py"
HIGH_ZERO_REPLAY = "ch39-four-high-magnetic-targets.py"
SOURCES = {
    MAGNETIC_REPLAY: "6a8c25ad6a790e933c1a079779393ceeeb7ba50261534cc98bfd5681211dc1ec",
    HIGH_ZERO_REPLAY: "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
}
TICKS = 10**12
INVERSE_ALPHA_CAP = 46


def ticks(ball):
    scaled = ball*TICKS
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def diameter(values):
    maximum = max(v.lower() for v in values).union(max(v.upper() for v in values))
    minimum = min(v.lower() for v in values).union(min(v.upper() for v in values))
    return maximum-minimum


def relaxed_exclusion(flow, gauge, target, reference, support, lower):
    """Exclude spread <= tolerance, beginning at the full original window."""
    tolerance = arb(lower)
    box = flow.window
    steps = []
    dot = gauge["dot"]
    columns = tuple(zip(*flow.rows, strict=True))
    for _ in range(4):
        point = tuple(v.mid() for v in box)
        jac = flow.enclosure(target, reference, *box, 64)
        inverse = gauge["preconditioner"](jac)
        assert inverse is not None
        values = flow.reference_taylor(target, reference, *point, support)
        root_image, _ = gauge["newton"](box, point, values, jac, inverse)
        # The exact row r of C U sums to zero. Its action on A is
        # bounded by half its 1-norm times the physical spread.
        radii = tuple(tolerance*sum(abs(dot(row, column)) for column in columns)/2
                      for row in inverse)
        image = tuple(v+arb(0, r.upper()) for v, r in zip(root_image, radii, strict=True))
        step = {"input": [ticks(v) for v in box],
                "image": [ticks(v) for v in image],
                "slack": [ticks(v)[1] for v in radii]}
        steps.append(step)
        for axis, (domain, mapped) in enumerate(zip(box, image, strict=True)):
            separation = max((domain.lower()-mapped.upper()).lower(),
                             (mapped.lower()-domain.upper()).lower())
            if separation > 0:
                step.update(axis=axis, separating_gap=ticks(separation)[0])
                return {"strict_spread_lower": lower, "steps": steps}
        box = tuple(v.intersection(m) for v, m in zip(box, image, strict=True))
    raise AssertionError(f"Unresolved residual sublevel at tolerance {lower}, box {box}")


def spectrum_at_turns(model, flow, i, j, denominator):
    with ctx.workprec(384):
        phases = {d: acb(0, 2*arb.pi()*k/denominator).exp()
                  for d, k in zip((724, 804), (i, j), strict=True)}
    return spectrum(model, flow, phases)


def spectrum(model, flow, phases):
    levels = flow.charged["phase_spectra"](model, phases, radius_text="1e-12")
    assert len(levels) == 5 and all(len(row) == 9 for row in levels)
    assert all(level.rad() < arb("1e-10") for row in levels for level in row)
    return levels


def witness(flow, target, reference, length_text, limit_text):
    w, length = -arb(2)/5, arb(length_text)
    assert 12*flow.log10 < length < 13*flow.log10
    endpoint = flow.taylor(target, reference, w, length)
    spread = diameter(endpoint)
    assert all(a > 3 and a < INVERSE_ALPHA_CAP for a in endpoint)
    assert 0 < spread < arb(limit_text)
    return {"w": "-2/5", "L": length_text, "reference_turns": ["1/2", "0"],
            "A": [ticks(a) for a in endpoint], "spread": ticks(spread),
            "strict_spread_upper": limit_text}


def check_component_cap(flow):
    # The pure SM slopes have signs (-,+,+) whenever all A_i > 3.
    # Every heavy contribution decreases each component of the vector field.
    # The cooperative comparison therefore caps A by the pure SM trajectory.
    bounds = []
    for exponent in (12, 13):
        length = exponent*flow.log10
        endpoint = flow.advance(flow.prefix(length), arb(8),
                                flow.negative_b0, flow.negative_m0, 16)
        bounds.append(endpoint)
    caps = [bounds[0][0], *bounds[1][1:]]
    assert all(value < INVERSE_ALPHA_CAP for value in caps)
    return [ticks(v) for v in caps]


def replay(magnetic_path):
    for name, digest in SOURCES.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    ctx.prec, ctx.threads = 160, 1
    magnetic = runpy.run_path(str(ROOT/MAGNETIC_REPLAY))
    high = runpy.run_path(str(ROOT/HIGH_ZERO_REPLAY))
    tiles, magnetic_gaps = magnetic["read_magnetic"](magnetic_path)
    for name, digest in magnetic["SOURCES"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    local = runpy.run_path(str(ROOT/"ch39-continuous-target-gauge-refinement.py"))
    loaded = {}
    with local["fixed_sources"](loaded):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        gauge = runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
        zero34 = runpy.run_path(str(ROOT/"ch39-real34-free-reference-gauge.py"))
        height34, word = zero34["indexed_height"]()
        model, tower = free["same"]["load_model"](), free["tower"]
        flow = gauge["GaugeFlow"](free)
        assert all(v >= 0 for row in flow.b for v in row)
        assert all(v >= 0 for matrix in flow.m for row in matrix for v in row)
        assert all(flow.m0[i][j] >= 0 for i, j in product(range(3), repeat=2) if i != j)
        caps = check_component_cap(flow)
        bands = tower["rank_bounds"](model)
        assert tuple(bands) == tuple(free["CHARGES"])
        reference = [[lo.union(hi).log()/2-arb(32).log() for lo, hi in row]
                     for row in bands.values()]
        support = flow.reference_support(model, bands)
        witness_reference = spectrum_at_turns(model, flow, 1, 0, 2)
        with ctx.workprec(384):
            phases34 = model["phases"](height34)
        target34 = spectrum(model, flow, phases34)
        height89706, zero_record = high["certify_height"](89706, model["theta"])
        cell = tuple(zero_record["fine_cell"])
        assert cell == (23713, 7903)
        reflected = tuple(magnetic["DENOMINATOR"]-1-k for k in cell)
        assert reflected in magnetic["square_cells"](tiles[2])
        with ctx.workprec(384):
            phases89706 = model["phases"](height89706)
        target89706 = spectrum(model, flow, phases89706)
        print(json.dumps({"component_caps": caps, "rank_bands": len(reference)}), flush=True)

        rectangles = []
        with patch.dict(local["tile_tables"].__globals__, {"SIZE": magnetic["DENOMINATOR"]}):
            for tile, lower in zip(tiles, ("0.045", "0.14", "0.12"), strict=True):
                target = [row[:9] for row in local["tile_tables"](
                    tower, model, bands, [[] for _ in bands], *tile)]
                record = {"target": magnetic["rectangle"](tile),
                          "reflected_target": magnetic["reflect_rectangle"](tile),
                          "wilson_gap_lower": magnetic_gaps[tile],
                          **relaxed_exclusion(flow, gauge, target, reference, support, lower)}
                rectangles.append(record)
                print(json.dumps(record, sort_keys=True), flush=True)

        actual_zeros = []
        for target, record, lower, length, upper in (
                (target34, {"index": 34, "height_word": word}, "0.075", "28.16432", "0.360"),
                (target89706, zero_record, "0.15", "28.13809", "0.248")):
            record.update(relaxed_exclusion(flow, gauge, target, reference, support, lower))
            record["witness"] = witness(flow, target, witness_reference, length, upper)
            actual_zeros.append(record)
            print(json.dumps(record, sort_keys=True), flush=True)

    assert len(loaded) == 38 and magnetic["digest"](sorted(loaded.items())) == (
        "c8f9a73aba44e8618f1b28afeaf837718525a963642fc72c75bf6a3ad3be221f")
    return {"ticks_per_unit": TICKS, "rectangle_turn_denominator": magnetic["DENOMINATOR"],
            "uniform_inverse_alpha_cap": INVERSE_ALPHA_CAP, "sm_component_caps": caps,
            "magnetic_stdout_sha256": magnetic["MAGNETIC_SHA"],
            "rectangle_pairs": rectangles, "actual_zeros": actual_zeros,
            "global_infimum_upper_witness_zero": 89706}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_stdout", type=Path, help="stdout from the 549d9b14 replay")
    args = parser.parse_args()
    print(json.dumps(replay(args.magnetic_stdout), separators=(",", ":"), sort_keys=True),
          flush=True)


if __name__ == "__main__":
    main()
