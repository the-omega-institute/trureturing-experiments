"""复算固定满反馈、倍号约束下的首对实际参考与三项差值。"""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


STEM = "ch39-first-dilated-full-feedback-actual-reference-pair"
PRIOR = "ch39-full-feedback-first-actual-reference-pair.py"
FULL = "ch39-unity-feedback-common-three-observables.py"
WINDING = "ch39-first-actual-references-near-gauge-triple.py"
DILATED = "ch39-dilated-versus-neighbor-three-observable-density.md"
PINS = {
    PRIOR: "10950897afef78dbdd4fa1364fb5fef1f2a31ce7f56d01ee29866395645610ef",
    FULL: "39789c62f8059629be26b4721311aeb90190018f940c78b53373f2c8a314ae81",
    FULL.replace(".py", ".md"):
        "821c9e84314e90013c2328427dd0a64e7e6194de637fe4f407e330a1e5768a70",
    WINDING: "6c324e69475cee2380e72130f31bac2b8288aac5bf3bc849df48f240ed893fe0",
    "ch39-billion-height-actual-reference-exclusion.py":
        "dec8b060229822a4251a15e88f53e3832d1a7ced7e4de80186366a119bce4ba2",
    DILATED: "a1af56ac0380e9600526c7c1f81c54d77a4950133e0de4b40c9adee936e250c0",
}
DENOMINATORS = (32, 64, 128)


def encode(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False)


def emit(record):
    print(encode(record), flush=True)


def certify_sources(sources, pins):
    for name, expected in pins.items():
        if sha256((sources/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"公版输入 SHA-256 不符：{name}")


class Sieve:
    def __init__(self, old, height_cap):
        self.old = old
        self.floor = old["floor_int"]
        self.ceil = old["ceil_int"]
        self.count = old["zero_count"]
        self.enclose = old["enclose_ticks"]
        theta = old["upstream"]["theta"]
        self.nu = [(theta(d)-theta(244))/arb.pi() for d in (724, 804)]
        assert 0 < self.nu[0] < self.nu[1]
        self.ratio = self.nu[1]/self.nu[0]
        self.scale = old["HEIGHT_SCALE"]
        self.height_cap = height_cap
        self.last = self.ceil((self.nu[0]*height_cap).upper())

    def outer_slabs(self, phase, tol):
        first, second = phase
        assert all(tol < angle < 1-tol for angle in phase)
        previous_right = 0
        width = (1+self.ratio)*tol
        for k in self.old["candidate_windings"](self.last, self.ratio, first, second, tol):
            center = self.ratio*(k+first)-second
            lo = self.ceil((center-width).lower())
            hi = self.floor((center+width).upper())
            assert hi <= lo  # At most one second winding at each declared tolerance.
            for ell in range(lo, hi+1):
                starts = [((angle+turn-tol)/nu).lower()
                          for angle, turn, nu in zip(phase, (k, ell), self.nu, strict=True)]
                ends = [((angle+turn+tol)/nu).upper()
                        for angle, turn, nu in zip(phase, (k, ell), self.nu, strict=True)]
                left, right = max(starts), min(ends)
                if left > right or left > self.height_cap:
                    continue
                left_tick = self.floor(left*self.scale)-1
                right_tick = min(self.ceil(right*self.scale)+1, self.height_cap*self.scale)
                if left_tick >= right_tick:
                    continue
                assert previous_right < left_tick
                previous_right = right_tick
                yield (k, ell), (left_tick, right_tick)

    def check_ordinal(self, n, phase, tol, known_windings=None):
        # Dyadic cuts surround the entire actual zero ball. Full-strip counts
        # verify the ordinal and simplicity independently of its localization.
        for precision in (128, 192, 256):
            with ctx.workprec(precision):
                zero = acb.zeta_zero(n)
                if zero.real != arb(1)/2 or not zero.imag.is_finite():
                    continue
                height = zero.imag
                lifted = [nu*height-angle for nu, angle in zip(self.nu, phase, strict=True)]
                windings = known_windings or tuple(self.floor(x.mid()+arb(1)/2) for x in lifted)
                errors = [x-turn for x, turn in zip(lifted, windings, strict=True)]
                assert all(abs(error) < arb(3)/4 for error in errors)
                outside = any(abs(error) >= tol for error in errors)
                inside = all(abs(error) < tol for error in errors)
                if not (outside or inside):
                    continue
                # Increasing the tick precision avoids a nearby different zero
                # at either cut without affecting the fixed phase window.
                for bits in (28, 44, 60):
                    scale = 2**bits
                    left, right = self.enclose(height, scale)
                    ticks = (left-1, right+1)
                    try:
                        counts = [self.count(arb(tick)/scale) for tick in ticks]
                    except ArithmeticError:
                        continue
                    if counts == [n-1, n]:
                        return height, {
                            "ordinal": n, "windings": windings, "membership": "out" if outside else "in",
                            "height_e12": self.enclose(height, 10**12),
                            "height_ticks_2^-100": self.enclose(height, 2**100),
                            "height_cut_ticks": ticks, "height_cut_bits": bits, "strip_counts": counts,
                            "phase_errors_e12": [self.enclose(error, 10**12) for error in errors],
                        }
        return None, {"ordinal": n, "membership": "uncertain"}

    def scan(self, phases, denominator):
        tol = arb(1)/denominator
        record = {"stage": "sieve", "denominator": denominator, "height_cap": self.height_cap,
                  "slabs": 0, "empty_slabs": 0, "a_out": 0, "b_out": 0, "b_checks": 0}
        trace = sha256()
        for windings, ticks in self.outer_slabs(phases[0], tol):
            record["slabs"] += 1
            try:
                before, after = (self.count(arb(tick)/self.scale) for tick in ticks)
            except ArithmeticError:
                # No later pair can have a certified minimum over this slab.
                record["unresolved_slab"] = {"windings": windings, "height_ticks": ticks}
                return None, record | {"status": "unresolved", "trace_sha256": trace.hexdigest()}
            trace.update((encode([windings, ticks, before, after])+"\n").encode())
            assert before <= after
            if before == after:
                record["empty_slabs"] += 1
            for n in range(before+1, after+1):
                height_a, a = self.check_ordinal(n, phases[0], tol, windings)
                if a["membership"] == "out":
                    record["a_out"] += 1
                    trace.update((encode(a)+"\n").encode())
                    continue
                record["b_checks"] += 1
                height_b, b = self.check_ordinal(2*n, phases[1], tol)
                trace.update((encode([a, b])+"\n").encode())
                if b["membership"] == "out":
                    record["b_out"] += 1
                    continue
                record.update({"slab_windings": windings, "slab_height_ticks": ticks,
                               "slab_strip_counts": [before, after], "a": a, "b": b,
                               "trace_sha256": trace.hexdigest()})
                if a["membership"] == b["membership"] == "in":
                    if height_a <= self.height_cap:
                        return (height_a, height_b), record | {"status": "minimum", "excluded_through": n-1}
                return None, record | {"status": "unresolved", "excluded_through": n-1}
        cap_count = self.count(arb(self.height_cap))
        return None, record | {"status": "prefix_excluded", "excluded_through": cap_count,
                               "trace_sha256": trace.hexdigest()}


def full_feedback(sources, prior, full, heights, hit):
    triple = run_path(str(sources/"ch39-two-target-full-gauge-triple-reference-domain.py"))
    paired = run_path(str(sources/"ch39-actual-reference-common-scale-and-threshold.py"))
    forecast, model, seed, _, integrator, hashes = triple["load_public"](sources)
    results = []
    for target, height, key in zip(prior["TARGETS"], heights, ("a", "b"), strict=True):
        target_height, target_certificate = triple["actual_zero"](seed, forecast, target)
        target_levels = paired["refined_spectra"](model, target_height, seed["spectra"])
        reference_levels = paired["refined_spectra"](model, height, seed["spectra"])
        ref_logs, target_logs = map(triple["logarithms"], (reference_levels, target_levels))
        table, thresholds = model.raw["threshold_table"](model.gauge, ref_logs, target_logs)
        values, proof = prior["certify_root"](full, triple, paired, model, integrator, table,
                                              reference_levels, target_levels)
        results.append(values)
        emit({"stage": "actual_flow", "target": target, "reference": hit[key]["ordinal"],
              "target_ordinal_certificate": target_certificate, "strength": 1,
              "thresholds": thresholds, **proof})
    differences = [a-b for a, b in zip(*results, strict=True)]
    emit({"stage": "actual_difference", "denominator": hit["denominator"],
          "targets": prior["TARGETS"], "references": [hit[key]["ordinal"] for key in ("a", "b")],
          "strengths": [1, 1], "difference_a_minus_b_w_L_c_e12": [full["bounds"](x) for x in differences[:3]],
          "difference_a_minus_b_Q_GeV": full["bounds"](differences[3], 1),
          "sources_sha256": hashes | full["SOURCES"] | PINS})


def main():
    if not __debug__:
        raise RuntimeError("请关闭 Python 优化，保留证书断言")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent,
                        help="经固定摘要认证的公版 replay 目录")
    parser.add_argument("--height-cap", type=int, default=1_000_000,
                        help="第一参考的搜索高度上界，各容差共用")
    parser.add_argument("--through", type=int, choices=DENOMINATORS, default=128,
                        help="扫描至指定容差分母")
    parser.add_argument("--sieve-only", action="store_true", help="仅复算序号证书")
    args = parser.parse_args()
    if args.height_cap < 15:
        parser.error("--height-cap must be at least 15")
    sources = args.sources.resolve()
    certify_sources(sources, PINS)
    ctx.prec, ctx.threads = 160, 1
    prior = run_path(str(sources/PRIOR))
    phases = [[2*arb(lo).union(arb(hi)) for lo, hi in phase] for phase in prior["ROOT_PHASES"]]
    sieve = Sieve(run_path(str(sources/WINDING)), args.height_cap)
    emit({"format": STEM+"/v1", "targets": prior["TARGETS"], "strengths": [1, 1],
          "a_height_tick_denominator": sieve.scale, "sources_sha256": PINS})
    finest = None
    for denominator in DENOMINATORS[:DENOMINATORS.index(args.through)+1]:
        heights, record = sieve.scan(phases, denominator)
        emit(record)
        if heights is not None:
            finest = heights, record
    if finest is not None and not args.sieve_only:
        full = run_path(str(sources/FULL))
        certify_sources(sources, full["SOURCES"])
        full_feedback(sources, prior, full, *finest)


if __name__ == "__main__":
    main()
