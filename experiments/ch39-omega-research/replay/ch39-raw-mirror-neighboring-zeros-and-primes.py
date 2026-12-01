"""Certify the fixed raw-mirror comparison at zero numbers 99580 through 99612."""

from collections import Counter
from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx, fmpz


ROOT = Path(__file__).resolve().parent
FIRST, CENTER, LAST = 99580, 99596, 99612
REFERENCE = 35
MODES = ("actual", "smooth", "prime")
SOURCES = {
    "raw-mirror-amplitude-gauge-meetings": "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4",
    "catalog-prime-secant-gauge-count": "fed792f756f01a85b9cc3815aa91a20fc61f2eacd7f5e6f4f3e90780f4684da3",
    "prime-sum-third-thousand-forecast": "4d1ed1a673b2a94919c1aec3cf2c9539c26ed9ab07c20be309dbe3e287b9a746",
}


def checked_path(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return path


def estimates():
    # Evaluate the published formula directly on the certified midpoint balls.
    secant = run_path(str(checked_path("catalog-prime-secant-gauge-count")))
    with ctx.workprec(256):
        secant["init_heights"]()
        dyadic = 65536
        log_t = arb(dyadic).log()
        cutoff = (log_t / log_t.log()**2).exp()
        last_integer = int(cutoff.floor().unique_fmpz())
        primes = [p for p in range(2, last_integer+1) if fmpz(p).is_prime()]
        assert primes == [2, 3, 5]
        weights = [secant["weight"](p) for p in primes]
        result = {}
        for n in range(FIRST, LAST+1):
            smooth = secant["midpoint"](n)
            assert dyadic < smooth < 2*dyadic
            derivative = (acb(arb(1)/4, smooth/2).digamma().real - arb.pi().log())/2
            assert derivative > 0
            prime = smooth + sum((smooth*log_p).sin()*weight for log_p, weight in weights)/derivative
            assert all(h.rad() < arb(2)**-160 for h in (smooth, prime))
            result[n] = {"smooth": smooth, "prime": prime}
    return result, cutoff, primes


def spectrum(arcs, charges, height):
    levels = []
    for charge in charges:
        links = arcs.links(height, charge, raw=True)
        levels.append(arcs.certify_levels(links, arcs.float_levels(links)))
    return levels


def log_levels(levels):
    return [[energy.log()/2-arb(32).log() for energy in row] for row in levels]


def gauge_proof(raw, gauge, refined, feedback, continuation, point, table):
    strength = arb(1)

    def image_for(box, t):
        return feedback["parameter_image"](gauge, refined, point, table, None, None, box, t)

    outer, coverage = raw["constrain_roots"](gauge.window, image_for, strength, rounds=5)
    proof = {"closed_window": coverage}
    if outer is None:
        return {"count": 0, **proof}
    try:
        if not raw["inside_local"](outer):
            outer, proof["localization"] = raw["localize"](outer, image_for, strength)
        proof["local_certificate"] = raw["local_certificate"](
            gauge, refined, point, continuation, table, image_for)
    except AssertionError as error:
        return {"count": None, "reason": "local certificate failed",
                "detail": str(error), **proof}
    endpoint, proof["root_refinement"] = raw["constrain_roots"](
        outer, image_for, strength, rounds=4)
    assert endpoint is not None
    return {"count": 1,
            "root": raw["coupling"](gauge, feedback, point, table, endpoint, strength), **proof}


def pair_counts(rows, field):
    result = {}
    for left, right in (("actual", "smooth"), ("actual", "prime"), ("smooth", "prime")):
        pairs = Counter((row[left][field], row[right][field]) for row in rows)
        comparison = {str(a)+str(b): pairs[a, b] for a in (0, 1) for b in (0, 1)}
        certified = sum(comparison.values())
        comparison.update(certified=certified, unresolved=len(rows)-certified,
                          disagreements=comparison["01"]+comparison["10"])
        result[f"{left}/{right}"] = comparison
    return result


def summarize(rows):
    return {field: {
        "hits": {mode: [n for n, row in rows.items() if row[mode][field] == 1] for mode in MODES},
        "unresolved": {mode: [n for n, row in rows.items() if row[mode][field] is None] for mode in MODES},
        "pair_counts": pair_counts(rows.values(), field),
    } for field in ("count", "joint")}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    ctx.prec, ctx.threads = 160, 1
    raw = run_path(str(checked_path("raw-mirror-amplitude-gauge-meetings")))
    checked_path("prime-sum-third-thousand-forecast")
    controls, cutoff, primes = estimates()
    reps = raw["load"]("squared-tower-five-representations")
    continuation = raw["load"]("all-strength-gauge-root-continuation")
    checked = raw["load"]("uniform-square-three-meeting-energies")["checked"]
    refined = checked("refined-340-gauge")
    feedback = checked("light-yukawa-full-magnetic-rectangles")
    point = checked("light-yukawa-magnetic-targets")
    free = checked("free-reference-chiral-gauge")
    gauge = checked("one-doubled-replica-full-feedback")["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, checked("flavour-symmetry-gap")["ckm"])
    hardy_z = checked("four-high-magnetic-targets")["hardy_z"]
    assert gauge.charged["charges"] == raw["CHARGES"]
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
    model = free["same"]["load_model"]()
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model, inertia)
    slopes = tuple(model["theta"](d)-model["theta"](244) for d in (724, 804))
    emit, bounds = raw["emit"], raw["bounds"]
    actual, zero = reps["height_certificate"](REFERENCE, hardy_z)
    ref = spectrum(arcs, raw["CHARGES"], actual)
    reference_logs = log_levels(ref)
    emit({"stage": "inputs", "fixed_block": [FIRST, LAST], "discovery_center": CENTER,
          "reference": REFERENCE, "reference_zero_certificate": zero, "source_sha256": SOURCES,
          "reference_squared_levels_e12": [bounds(row) for row in ref], "target_copies": 12,
          "t": 1, "winding": 1, "wilson_mass": "139/40", "inertia_at_0_and_20000": [0, 9],
          "charge_order": raw["CHARGES"], "dyadic_T": 65536, "cutoff_e12": bounds([cutoff])[0],
          "primes": primes, "window_e12": bounds(gauge.window),
          "mirror_coefficients_e12": {d: bounds(c.values()) for d, c in arcs.coefficients.items()}})

    results = {}
    candidates = {}
    for n in range(FIRST, LAST+1):
        actual, zero = reps["height_certificate"](n, hardy_z)
        heights = {"actual": actual, **controls[n]}
        emit({"stage": "heights", "n": n, "zero": zero,
              "height_e12": {mode: bounds([height])[0] for mode, height in heights.items()},
              "height_error_e12": {mode: bounds([heights[mode]-actual])[0]
                                   for mode in ("smooth", "prime")}})
        row = {}
        for mode in MODES:
            height = heights[mode]
            levels = spectrum(arcs, raw["CHARGES"], height)
            table, thresholds = raw["threshold_table"](gauge, reference_logs, log_levels(levels))
            proof = gauge_proof(raw, gauge, refined, feedback, continuation, point, table)
            emit({"stage": "gauge", "n": n, "mode": mode, "thresholds": thresholds,
                  "target_squared_levels_e12": [bounds(row) for row in levels], **proof})
            count = proof["count"]
            row[mode] = {"count": count, "joint": 0 if count == 0 else None}
            if count == 1:
                candidates[n, mode] = height
        results[n] = row

    if candidates:
        scanner = reps["load"]("free-reference-candidate-magnetic-index")
        with ctx.workprec(128):
            magnetic = scanner["prepare"]()
            for (n, mode), height in candidates.items():
                proof = scanner["certify"](magnetic, tuple(s*height for s in slopes))
                if proof["status"] == "invertible":
                    index = proof["I"]
                    half = reps["HALF_DIMENSION"]
                    assert proof["negative"]-518 == index == 518-proof["positive"]
                    proof["wilson_inertia_zero_negative_positive"] = [0, half+index, half-index]
                    results[n][mode]["joint"] = int(index == 3)
                emit({"stage": "magnetic", "n": n, "mode": mode, "line_power": 1, **proof})

    center = results.pop(CENTER)
    assert len(results) == 32 and all(set(row) == set(MODES) for row in results.values())
    emit({"stage": "summary", "center": center, "neighbors": summarize(results)})


if __name__ == "__main__":
    main()
