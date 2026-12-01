"""Replay the frozen finite-integer secant in the original raw-mirror model."""

from contextlib import ExitStack
from hashlib import sha256
from math import prod
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx, fmpz


ROOT = Path(__file__).resolve().parent
REFERENCE = 35
INDICES = (78596, 91038, 99596)
CHORDS = (724, 804)
ENERGY_STEPS = 16384
BASELINE = "b50192c213f2c32407f346ef058373eb3522fc81"
SOURCES = {
    "first-prime-height-correction": "80e92d440494fdaf1377f569d57f1977bea40d16054310b8d26746c42cf00719",
    "smooth-count-gauge-control": "e53ccabf58bc339bce544cdce878c4e31757e6f1793950d8fb121b79dc2ba9b0",
    "raw-mirror-amplitude-gauge-meetings": "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4",
    "raw-mirror-neighboring-zeros-and-primes": "4dbecc124ea4d3a7ca9f0abe692356d118728a3252d90d942cf28f209b23149d",
}


def checked_path(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return path


def load(name):
    return run_path(str(checked_path(name)))


def integer_cutoff(height):
    return int((height/(2*arb.pi())).sqrt().floor().unique_fmpz())


def prime_log_table(last):
    prime_logs = {}
    integer_logs = [arb(0)]
    for k in range(1, last+1):
        factors = fmpz(k).factor()
        assert prod(int(p)**e for p, e in factors) == k
        log_k = arb(0)
        for p, e in factors:
            p = int(p)
            if p not in prime_logs:
                prime_logs[p] = arb(p).log()
            log_k += e*prime_logs[p]
        assert log_k.overlaps(arb(k).log())
        integer_logs.append(log_k)
    return prime_logs, integer_logs


def estimate_heights(bounds):
    zero = acb.zeta_zero
    reference_reads = 0

    def forbidden(*args, **kwargs):
        raise AssertionError("zeta/zero evaluation during height estimation")

    def reference_only(n):
        nonlocal reference_reads
        assert n == REFERENCE, n
        reference_reads += 1
        return zero(n)

    with ctx.workprec(256), ExitStack() as guard:
        guard.enter_context(patch.object(acb, "zeta_zero", staticmethod(reference_only)))
        for cls, names in ((acb, ("zeta", "zeta_zeros")),
                           (arb, ("zeta", "zeta_nzeros"))):
            for name in names:
                guard.enter_context(patch.object(cls, name, forbidden))
        checked_path("smooth-count-gauge-control")
        original = load("first-prime-height-correction")
        smooth = original["control"]["smooth"]
        corrected = original["corrected"]
        guard.enter_context(patch.dict(corrected.__globals__, hardy=forbidden))
        reference_import_reads = reference_reads
        ctx.prec = 256

        working = {}
        for n in INDICES:
            g = smooth(n)
            step = (arb.gram_point(n-1)-arb.gram_point(n-2))/16
            assert step > 0
            points = (g-step, g, g+step)
            cutoffs = [integer_cutoff(t) for t in points]
            assert cutoffs == [cutoffs[1]]*3
            working[n] = g, step, points, cutoffs[1]

        prime_logs, integer_logs = prime_log_table(max(row[3] for row in working.values()))
        weights = [arb(0)] + [1/arb(k).sqrt() for k in range(1, len(integer_logs))]

        def leading_from_factors(t):
            theta = acb(arb(1)/4, t/2).lgamma().imag-t*arb.pi().log()/2
            return 2*sum((theta-t*integer_logs[k]).cos()*weights[k]
                         for k in range(1, integer_cutoff(t)+1))

        results, records = {}, {}
        for n, (g, step, points, last) in working.items():
            dyadic = 32768 if g < 65536 else 65536
            assert dyadic < g < 2*dyadic
            log_t = arb(dyadic).log()
            cutoff = (log_t/log_t.log()**2).exp()
            assert 6 < cutoff < 7
            primes = sorted(p for p in prime_logs if p < 7)
            assert primes == [2, 3, 5]
            derivative = (acb(arb(1)/4, g/2).digamma().real-arb.pi().log())/2
            assert derivative > 0
            h = g+sum((g*prime_logs[p]).sin()*weights[p] for p in primes)/derivative
            samples = [original["leading"](t) for t in points]
            assert all(s.overlaps(leading_from_factors(t)) for s, t in zip(samples, points, strict=True))
            slope = (samples[2]-samples[0])/(2*step)
            assert not slope.contains(0)
            r = corrected(n, original["leading"])
            r_factored = corrected(n, leading_from_factors)
            assert r.overlaps(r_factored) and r.overlaps(g-samples[1]/slope)
            assert all(height.rad() < arb("1e-23") for height in (g, h, r, r_factored))
            results[n] = {"smooth": g, "prime": h, "secant": r}
            records[n] = {
                "dyadic_T": dyadic, "short_prime_cutoff_e12": bounds([cutoff])[0],
                "short_primes": primes, "step_e12": bounds([step])[0],
                "integers_per_sample": [last]*3,
                "prime_logs_per_stencil": sum(p <= last for p in prime_logs),
                "leading_samples_e12": bounds(samples), "secant_slope_e12": bounds([slope])[0],
                "height_e12": {mode: bounds([v])[0] for mode, v in results[n].items()},
                "height_minus_smooth_e12": {mode: bounds([v-g])[0] for mode, v in results[n].items()},
            }
        assert reference_reads == reference_import_reads
        return results, records, reference_import_reads


def magnetic_lines(reps, scanner, data, slopes, height):
    angles = tuple(s*height for s in slopes)
    lines = []
    with ctx.workprec(128):
        for k in (1, 2, 3):
            proof = scanner["certify"](data, tuple(k*a for a in angles))
            assert proof["status"] == "invertible", (k, proof)
            index = proof["I"]
            free, half = reps["FREE_SCHUR_NEGATIVE"], reps["HALF_DIMENSION"]
            assert proof["negative"]-free == index == free-proof["positive"]
            lines.append({"power": k, "index": index,
                          "wilson_inertia_zero_negative_positive": [0, half+index, half-index],
                          "schur_gap_strict_lower_e12": proof["schur_ticks"],
                          "wilson_gap_strict_lower_e12": proof["wilson_ticks"]})
    return lines


def refine_energy(raw, gauge, refined, feedback, point, table, root):
    scale = raw["SCALE"]
    box = tuple((arb(a)/scale).union(arb(b)/scale) for a, b in root["parameters_e12"])

    def image_for(box, strength):
        return feedback["parameter_image"](gauge, refined, point, table, None, None, box, strength)

    with patch.dict(feedback["normalized_feedback"].__globals__, STEPS=ENERGY_STEPS):
        box, record = raw["constrain_roots"](box, image_for, arb(1), rounds=3)
        assert box is not None
        return raw["coupling"](gauge, feedback, point, table, box, arb(1)), record


def gauge_inputs(raw):
    checked = raw["load"]("uniform-square-three-meeting-energies")["checked"]
    free = checked("free-reference-chiral-gauge")
    refined = checked("refined-340-gauge")
    point = checked("light-yukawa-magnetic-targets")
    feedback = checked("light-yukawa-full-magnetic-rectangles")
    gauge = checked("one-doubled-replica-full-feedback")["fixed_table_flow"](refined, free)
    feedback["check_inputs"](gauge, point, checked("flavour-symmetry-gap")["ckm"])
    model = free["same"]["load_model"]()
    assert gauge.charged["charges"] == raw["CHARGES"]
    assert gauge.charged["high"].overlaps(arb(raw["HEAVY_TEST"]).log()/2-arb(32).log())
    native = gauge.charged["equal"]["native"]
    inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
    arcs = raw["ArcSpectrum"](model, inertia)
    slopes = tuple(model["theta"](d)-model["theta"](244) for d in CHORDS)
    hardy_z = checked("four-high-magnetic-targets")["hardy_z"]
    return gauge, refined, feedback, point, arcs, slopes, hardy_z


def root_difference(secant, actual):
    difference = {}
    for field in ("energy_1e15_GeV_e12", "g_e12"):
        lo, hi = secant[field]
        a, b = actual[field]
        difference[field] = [lo-b, hi-a]
    difference["parameters_e12"] = [[lo-b, hi-a] for (lo, hi), (a, b) in
                                    zip(secant["parameters_e12"], actual["parameters_e12"], strict=True)]
    low, high = difference["energy_1e15_GeV_e12"]
    assert low > 0 or high < 0, difference
    return difference


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    raw = load("raw-mirror-amplitude-gauge-meetings")
    reuse = load("raw-mirror-neighboring-zeros-and-primes")
    bounds, emit = raw["bounds"], raw["emit"]
    ctx.prec, ctx.threads = 160, 1
    assert raw["INDICES"] == INDICES
    estimates, records, import_reads = estimate_heights(bounds)
    for n in INDICES:
        emit({"stage": "estimates", "index": n, **records[n]})

    reps = raw["load"]("squared-tower-five-representations")
    continuation = raw["load"]("all-strength-gauge-root-continuation")
    gauge, refined, feedback, point, arcs, slopes, hardy_z = gauge_inputs(raw)
    reference, certificate = reps["height_certificate"](REFERENCE, hardy_z)
    reference_logs = reuse["log_levels"](reuse["spectrum"](arcs, raw["CHARGES"], reference))
    emit({"stage": "inputs", "baseline": BASELINE, "source_sha256": SOURCES,
          "reference": REFERENCE, "reference_certificate": certificate,
          "estimate_import_reference_reads": import_reads,
          "target_copies": 12, "feedback": 1, "winding": 1, "wilson_mass": "139/40",
          "charge_order": raw["CHARGES"], "window_e12": bounds(gauge.window),
          "first_dirichlet_pole_e12": bounds([arcs.first_pole])[0]})
    scanner = reps["load"]("free-reference-candidate-magnetic-index")
    with ctx.workprec(128):
        data = scanner["prepare"]()

    rows = {n: {} for n in INDICES}

    def classify(n, mode, height):
        levels = reuse["spectrum"](arcs, raw["CHARGES"], height)
        table, thresholds = raw["threshold_table"](gauge, reference_logs, reuse["log_levels"](levels))
        proof = reuse["gauge_proof"](raw, gauge, refined, feedback, continuation, point, table)
        emit({"stage": "gauge", "index": n, "mode": mode, "thresholds": thresholds,
              "target_squared_levels_e12": [bounds(row) for row in levels], **proof})
        assert proof["count"] in (0, 1), (n, mode, proof)
        if proof["count"]:
            root, refinement = refine_energy(raw, gauge, refined, feedback, point, table, proof["root"])
            emit({"stage": "energy", "index": n, "mode": mode, "steps_per_segment": ENERGY_STEPS,
                  "refinement": refinement, **root})
        lines = magnetic_lines(reps, scanner, data, slopes, height)
        emit({"stage": "magnetic", "index": n, "mode": mode, "lines": lines})
        rows[n][mode] = {"count": proof["count"], "indices": [line["index"] for line in lines]}
        if proof["count"]:
            rows[n][mode]["root"] = root
        else:
            rows[n][mode]["exclusion"] = {
                field: proof["closed_window"][field]
                for field in ("separation_axis", "separation_lower_e12")}

    for n, heights in estimates.items():
        for mode, height in heights.items():
            classify(n, mode, height)

    for n in INDICES:
        actual, certificate = reps["height_certificate"](n, hardy_z)
        g = estimates[n]["smooth"]
        emit({"stage": "validation_height", "index": n, "zero_certificate": certificate,
              "actual_height_e12": bounds([actual])[0], "actual_minus_smooth_e12": bounds([actual-g])[0],
              "estimate_minus_actual_e12": {mode: bounds([v-actual])[0]
                                           for mode, v in estimates[n].items()}})
        classify(n, "actual", actual)
        assert rows[n]["actual"]["indices"] == list(reps["EXPECTED"][n][:3])

    target = rows[99596]
    secant, actual = (target[mode]["root"] for mode in ("secant", "actual"))
    emit({"stage": "summary", "rows": rows,
          "99596_secant_minus_actual": root_difference(secant, actual)})


if __name__ == "__main__":
    main()
