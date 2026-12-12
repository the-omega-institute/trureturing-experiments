#!/usr/bin/env python3
"""Portable exact replay for the Chapter 39 trial 7167/500."""
from fractions import Fraction as F
from hashlib import sha1, sha256
from itertools import pairwise, product
from pathlib import Path
import json
import runpy
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parent
MANIFEST = SOURCE / "14334-inputs" / "manifest.json"
CORRECTION_SCRIPT = "verify_residual_gram_crossing_14335.py"
SCALE = 10**12


def stage_inputs(directory):
    """Check pinned source bytes and materialize their existing relative import paths."""
    manifest_bytes = MANIFEST.read_bytes()
    manifest = json.loads(manifest_bytes)
    sources = {}
    for name, expected in manifest["sha256"].items():
        content = (SOURCE / name).read_bytes()
        assert sha256(content).hexdigest() == expected, name
        sources[name] = content
    for alias, source in manifest["replay_paths"].items():
        target = directory / alias
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(sources[source])
    return sha256(manifest_bytes).hexdigest()


def as_json(value):
    return json.loads(json.dumps(value, default=str, allow_nan=False))


def corrected_quadratic(code):
    token = "r + 1 - ql"
    assert code.count(token) == 3
    return code.replace(token, "r + 1")


def bind(source, namespace, code):
    exec(compile(code, str(source), "exec"), namespace)
    return namespace


def correction_witness():
    """Check the cited diagonal example using the third Haar trace expansion."""
    y, q, a = F(17, 50), F(1, 2), F(2, 5)
    deficits = (a, *(F(1073, 3000),)*3)
    assert 0 <= deficits[0] <= 1-q and all(0 <= v <= 1 for v in deficits[1:])
    r = sum(deficits)
    assert r == 4 - (3 - F(133, 1000) - y)
    deficit_sum = 2*a
    overlap = sum(v*v for v in deficits)
    moment = r*r + overlap + 2*a*r + 2*a*a
    old_ceiling = r*r + overlap + (r+1-q)*deficit_sum - q*deficit_sum**2/(2*(1-q))
    new_ceiling = old_ceiling + q*deficit_sum
    assert moment-old_ceiling == F(6, 25) and new_ceiling-moment == F(4, 25)
    return {"old_underestimate_in_120Z_over_q": F(6, 25),
            "corrected_headroom_in_120Z_over_q": F(4, 25)}


def read_correction(correction):
    pin = json.loads((correction / "pin.json").read_text())
    for name, blob in pin["blob_ids"].items():
        content = (correction / name).read_bytes()
        assert sha1(f"blob {len(content)}\0".encode() + content).hexdigest() == blob
    return pin


def corrected_inputs(exterior, guards_path, correction):
    source = exterior / "verify.py"
    ext = runpy.run_path(str(source))
    # Load the exact corrected evaluator from the landed experiment.
    loader = ext["load"].__globals__
    loader["PR"] = correction / CORRECTION_SCRIPT
    loader["PR_HASH"] = sha256(loader["PR"].read_bytes()).hexdigest()
    pr, r255 = ext["load"]()

    # R253 provides the other copy of the low-deficit branch.
    r253_source = ext["R253"].read_text()
    begin = r253_source.index("def coupled_floors(cell):")
    end = r253_source.index("\n\ndef residual():", begin)
    snippet = corrected_quadratic(r253_source[begin:end])
    guards = runpy.run_path(str(guards_path / "verify.py"))
    for old, new in guards["REPLACEMENTS"]:
        assert snippet.count(old) == 1
        snippet = snippet.replace(old, new)
    bind(ext["R253"], r255, snippet)

    # The R256 refinement performs its own first-minor replacements.
    ext_code = source.read_text()
    hook = "    code = source[begin:end]"
    assert ext_code.count(hook) == 1
    ext_code = ext_code.replace(hook, "    code = corrected_quadratic(source[begin:end])")
    refiner = bind(source, {"__file__": str(source), "__name__": "refiner",
                            "corrected_quadratic": corrected_quadratic}, ext_code)
    refined = refiner["refine"](pr, r255)
    return pr, guards, r255, ext, refined


def contains(cell, point):
    return all(left <= value <= right for left, right, value
               in zip(cell[::2], cell[1::2], point))


def check_seams(pr, outer, central, residual):
    """Use one exact probe for each open or singleton Cartesian stratum."""
    wings = [row["root_y_f_q"] for row in outer["outer_low_f"]]
    scalar = [row["root_y_f_q"] for row in outer["scalar_faces"]]
    assert len(scalar) == 2
    yl, yu, fl, _, ql, qu = scalar[0]
    assert scalar[1] == (yl, yu, pr["F_CAP"], pr["F_CAP"], ql, qu)
    assert (yl, yu, fl, ql, qu) == (pr["Y_LO"], pr["Y_HI"], pr["F_JOIN"], 0, 1)
    band = (yl, yu, fl, pr["F_CAP"], ql, qu)
    roots = [*wings, band, outer["high_f"]["root_y_f_q"],
             *(row["root_y_f_q"] for row in central), residual]
    ambient = (yl, yu, F(0), F(1), F(0), F(1))
    for cell in roots:
        assert contains(ambient, cell[::2]) and contains(ambient, cell[1::2])
    cuts = [sorted({value for cell in roots for value in cell[i:i+2]})
            for i in (0, 2, 4)]
    axes = [[*axis, *((a+b)/2 for a,b in pairwise(axis))] for axis in cuts]
    for point in product(*axes):
        assert any(contains(cell, point) for cell in roots), point
    return len(axes[0])*len(axes[1])*len(axes[2])


def summarize(rows):
    return {
        "closed_checks": sum(row["closed_leaves"] for row in rows),
        "minimum_floor_down_1e12": min(row["minimum_floor_down_1e12"] for row in rows)*SCALE,
        "leaf_sha256_by_root": [row["exact_leaf_sha256"] for row in rows],
    }


def corrected_replay(inputs):
    # These names are needed by the pinned phase verifiers and exist only in scratch.
    guards_path = inputs / "sshx-r255-stronger-certificates.6bSEFjq2/raw14334-coupled-frontier/scratch"
    evidence_r256 = inputs / "sshx-r256-sharp-model-checks.hp2FlOxq"
    exterior = evidence_r256 / "raw14334-extend-crossover-certificate/scratch"
    point_audit = evidence_r256 / "raw14334-rigor-independent/scratch"
    bottom = inputs / "sshx-r257-publication-and-frontier.rVaW6eGk/raw14334-residual-higher-moment/scratch"
    correction = inputs / "correction"
    pr, guards, r255, ext, refined = corrected_inputs(exterior, guards_path, correction)
    preliminary = pr["check_preliminary"]()
    expected_guards = json.loads((guards_path / "exact.json").read_bytes())
    assert as_json(preliminary) == expected_guards["preliminary"]
    independent = runpy.run_path(str(point_audit / "verify.py"))
    independent["preliminary"](expected_guards)
    assert (pr["TRIAL"], pr["s"]) == (F(7167, 500), F(5427, 20000))
    r255_rows = [guards["certify_box"](r255["ref"], r255, box) for box in guards["BOXES"]]
    # Re-evaluate the independent point bounds with the corrected coefficient.
    audit_source = point_audit / "verify.py"
    audit_code = audit_source.read_text()
    assert audit_code.count("full_r + 1 - q") == 2
    audit = bind(audit_source, {"__file__": str(audit_source), "__name__": "point_audit"},
                 audit_code.replace("full_r + 1 - q", "full_r + 1"))
    params = audit["preliminary"](expected_guards)
    points = [audit["point_cap"](point, params, r255["coupled_floors"]) for point in audit["POINTS"]]
    assert all(row["exact_slack_cap_floor_down_1e12"] > 0 for row in points)
    zero_f = audit["zero_f_all_slacks"](audit["POINTS"][0])

    outer = ext["outer_cover"](pr)
    central, residual = ext["central_cover"](pr, refined)
    slack = ext["high_slack"](pr, residual)
    assert (slack["necessary_strict_upper"], tuple(slack["coefficients"])) == (
        F(19, 2000), (1, F(1, 2), F(4, 5))
    )
    strata = check_seams(pr, outer, central, residual)
    rows = [*outer["outer_low_f"], *outer["scalar_faces"], outer["high_f"], *central]
    assert summarize(rows)["minimum_floor_down_1e12"] > 0

    cofactor = runpy.run_path(str(bottom / "verify.py"))
    assert residual == cofactor["RESIDUAL"]
    assert cofactor["TRIAL"] == pr["TRIAL"] and cofactor["S"] == pr["s"]
    assert slack["necessary_strict_upper"]/slack["coefficients"][2] == cofactor["SPREAD_MAX"]
    leaves = cofactor["closed_cover"]()
    table = [[*map(str, cell), cofactor["lower_integer"](bound), depth]
             for cell, bound, depth in leaves]
    digest = sha256(json.dumps(table, separators=(",", ":")).encode()).hexdigest()
    archived = json.loads((bottom / "exact.json").read_bytes())["new_cover"]
    floor = min(row[-2] for row in table)
    assert (len(leaves), floor, digest) == (archived["closed_leaves"],
                                          archived["minimum_floor_down_1e12"],
                                          archived["leaf_table_sha256"])
    assert floor > 0
    witness = cofactor["singleton"](cofactor["R256_POINT"])
    point_floor = cofactor["lower_integer"](cofactor["norm_floor"](witness))
    assert point_floor > 0
    return {
        "trial": pr["TRIAL"], "final_crossing": pr["s"],
        "correction": read_correction(correction), "coefficient_check": correction_witness(),
        "R255_preliminary": preliminary,
        "R255_boxes": [summarize([row]) for row in r255_rows],
        "R256_independent_point_audit": {"points": points, "zero_f_all_slacks": zero_f},
        "R256_outer": summarize(rows[:5]),
        "R256_central": summarize(central),
        "R256_cover": {**summarize(rows), "seam_strata": strata},
        "R256_slack": slack,
        "R257_cofactor": {**archived, "recomputed_witness_floor_down_1e12": point_floor},
        "scope": "Complete exact arithmetic cover under the stated analytic reductions",
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with TemporaryDirectory(prefix="complex-product-14334-") as scratch:
        work = Path(scratch)
        input_digest = stage_inputs(work)
        checks = corrected_replay(work / "inputs")
    print(json.dumps({"inputs_sha256_manifest": input_digest, **checks},
                     default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
