"""Replay the eight +3 targets against the full free-reference torus."""

from argparse import ArgumentParser
from hashlib import sha256
from importlib import import_module
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

for variable in (
    "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

BASELINE = "01e1ccff6bb123a34067a87dbe833f62285148b9"
HEIGHT_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
TARGETS = (995, 1042, 1094, 1141, 1189, 1236, 1242, 1491)
TICKS = 10**9


def emit(result):
    print(json.dumps(result, ensure_ascii=True, sort_keys=True, separators=(",", ":")), flush=True)


def outer_ticks(value):
    scaled = TICKS*value
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def indexed_inputs(root, model, hardy):
    raw = (root / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert len(raw) == 12*72152 and sha256(raw).hexdigest() == HEIGHT_SHA256
    inputs = {}
    with ctx.workprec(384):
        base, alpha, beta = [(1-arb(d)/1734).acos() for d in (244, 724, 804)]
        for index in TARGETS:
            code = int.from_bytes(raw[12*(index-1):12*index], "big")
            lo, hi = [(arb(2*code+sign)/2**81) for sign in (-1, 1)]
            counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi)]
            signs = [int(hardy["sign"](t)) for t in (lo, hi)]
            assert counts == [index-1, index] and signs[0]*signs[1] == -1
            height = lo.union(hi)
            phases = model["phases"](height)
            angles = [(alpha-base)*height, (beta-base)*height]
            assert all((phases[d]-acb(0, angle).exp()).contains(0)
                       for d, angle in zip((724, 804), angles, strict=True))
            inputs[index] = (phases, angles)
            emit({"kind":"height", "n":index, "code":code, "counts":counts,
                  "hardy_signs":signs, "principal_angles_ticks":[
                      outer_ticks(phases[d].arg()) for d in (724, 804)]})
    return inputs


def newton_image(equal, high, tables, box):
    w, length = box
    wm, lm = w.mid(), length.mid()
    masses = (tables[0], high)
    values = equal["taylor"]["end"](masses, wm, lm, species_light=tables, split_down=True)
    f, g = values[0]-values[1], values[2]-values[1]
    (a, c), (b, d) = equal["transverse"]["sensitivity"](
        masses, w, length, 1024, species_light=tables, split_down=True,
    )
    det = a.mid()*d.mid()-b.mid()*c.mid()
    assert not det.contains(0)
    rows = tuple(tuple((v/det).mid() for v in row) for row in ((d.mid(), -b.mid()), (-c.mid(), a.mid())))
    assert not (rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]).contains(0)
    return tuple(
        (wm, lm)[i]-u*f-v*g
        + (int(i == 0)-u*a-v*c)*(w-wm)
        + (int(i == 1)-u*b-v*d)*(length-lm)
        for i, (u, v) in enumerate(rows)
    )


def exclude_closed_window(charged, tables):
    equal, flow, high = charged["equal"], charged["flow"], charged["high"]
    ln10 = arb(10).log()
    box = ((-arb(9)/20).union(-arb(2)/5), (12*ln10).union(13*ln10))
    for row, shift in zip(tables, flow["mass_shifts"](box[0]), strict=True):
        assert len(row) == 117 and high+shift > 0
        assert all(-6 < v+shift < 0 for v in row)
    trace = []
    for _ in range(8):
        image = newton_image(equal, high, tables, box)
        trace.append({"input_ticks":list(map(outer_ticks, box)),
                      "image_ticks":list(map(outer_ticks, image))})
        for coordinate, current, mapped in zip(("w","L"), box, image, strict=True):
            gap = max(current.lower()-mapped.upper(), mapped.lower()-current.upper())
            if gap > 0:
                return {"status":"excluded", "coordinate":coordinate,
                        "gap_ticks":outer_ticks(gap)[0], "trace":trace}
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
    return {"status":"undecided", "trace":trace}



def exclude_by_projection(cover, model, bands, target, tables):
    """Use one joint spectral projection on all reference and parameter cells."""
    row = (115, -333, 218)
    gauge, flow = cover["gauge"], cover["flow"]
    spec = gauge["projection"](row)
    weights = spec[2]
    size, parts, steps = 32, 4, 256
    surface = cover["SpectralProjection"](model, bands, size, (weights,))
    cells = [surface.cell(i, j, 1)[0] for i, j in product(range(size), repeat=2)]
    reference = min(v.lower() for v in cells).union(max(v.upper() for v in cells))
    target_term = 12 * flow["dot"](weights, [sum(t)+9*arb(32).log() for t in target])
    offsets = cover["parameter_offsets"]
    with patch.dict(offsets.__globals__, {"ROWS": (row,)}):
        constants = offsets(tables, [spec], parts, steps)
    values = [constant + target_term + reference for (constant,) in constants]
    assert len(values) == parts**2
    return {
        "status": "excluded" if all(v > 0 for v in values) else "undecided",
        "method": "joint_reference_projection",
        "row": row,
        "reference_cells": len(cells),
        "parameter_parts_per_axis": parts,
        "flow_steps": steps,
        "reference_ticks": outer_ticks(reference),
        "target_term_ticks": outer_ticks(target_term),
        "projected_residual_ticks": list(map(outer_ticks, values)),
        "minimum_lower_ticks": min(outer_ticks(v)[0] for v in values),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, required=True,
                        help="Replay directory extracted with git archive at 01e1ccff")
    args = parser.parse_args()
    root = args.source_root.resolve()
    sys.path.insert(0, str(root))
    ctx.threads = 1
    with ctx.workprec(384):
        cover = run_path(str(root / "ch39-free-reference-chiral-gauge.py"))
        tower = cover["tower"]
        hardy = run_path(str(root / "ch39-prime-hardy-gram-gauge.py"))
        charged = tower["source"]["charged"]
        native = charged["equal"]["native"]
        native["refresh_geometry"]()
        model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    emit({"kind":"inputs", "baseline":BASELINE, "height_sha256":HEIGHT_SHA256,
          "targets":TARGETS, "ticks_per_unit":TICKS})
    inputs = indexed_inputs(root, model, hardy)
    counts = {"excluded":0,"undecided":0,"intersection":0}
    with ctx.workprec(160):
        bands = tower["rank_bounds"](model)
        ref = [[lo.union(hi).log()/2-arb(32).log() for lo, hi in bands[q]]
               for q in charged["charges"]]
        for n, (phases, _) in inputs.items():
            target = charged["phase_spectra"](model, phases, radius_text="1e-12")
            assert all(len(row) == 9 and all(v.rad() < arb("1e-10") for v in row)
                       for row in target)
            assert all(x.contains(y) for r,t in zip(ref,target,strict=True)
                       for x,y in zip(r,t,strict=True))
            tables = [r+12*t for r,t in zip(ref,target,strict=True)]
            result = exclude_closed_window(charged, tables)
            emit({"kind":"newton", "n":n, **result})
            if result["status"] == "undecided":
                result = exclude_by_projection(cover, model, bands, target, tables)
                emit({"kind":"projection", "n":n, **result})
            counts[result["status"]] += 1
            emit({"kind":"gauge", "n":n, "status":result["status"]})
    with ctx.workprec(128):
        magnetic = import_module("ch39-free-reference-candidate-magnetic-index")
        data = magnetic.prepare()
        for n, (_, angles) in inputs.items():
            result = magnetic.certify(data, angles)
            assert result["status"] == "invertible" and result["I"] == 3
            emit({"kind":"magnetic", "n":n, **result})
    emit({"kind":"summary", **counts})


if __name__ == "__main__":
    main()
