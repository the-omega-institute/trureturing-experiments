"""认证四枚实际第二参考在精确首根能标上的规范交汇。"""

from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, arb_mat, ctx


FULL = "ch39-two-target-full-gauge-triple-reference-domain"
DENSITY = "ch39-local-density-exact-energy-triple"
PINS = {
    "6389f53789bf6c134d7a56dc4dbccfd5ea3fc121": {
        FULL+".py": "4a7fbccb36c7f8bace54ac0e916edc65408f81eeb3a3fe51fa0921909d7fcea1",
        FULL+".md": "ce0faf0232abde0ef8ea3dde52bc39ecdaecbf0c8f86d75a5cd0d46c67938725",
    },
    "75cb57af384203e6bb8d91156af9b110bfa74736": {
        DENSITY+".md": "8c8a3c689e3385eca87e328ebba0551404fd80013e80629e864c019debb43416",
    },
}
TARGETS = (99596, 4194321)
FIRST_REFERENCE = 132
FIRST_STRENGTH = "0.77845"
COMPARISON = 181
TOLERANCES = {657482: "1e-3", 8950460: "1e-4", 191716669: "1e-5"}
FIRST_CENTER = ("-.40540081882", "28.33692493268")
FIRST_INVERSE = (("-.05822866", ".00161151"), (".25474687", "1.48364249"))
SECOND_CENTERS = {
    181: ("-.40540081752573", ".08729255922165"),
    657482: ("-.40541545639729", ".51092825091999"),
    8950460: ("-.40540234258840", ".46861011589683"),
    191716669: ("-.40540091113493", ".46261540106428"),
}
SECOND_INVERSE = (("-.044869", ".079417"), ("22.888", "133.31"))
CONTINUOUS_TURNS = ((".145000178688", ".145000188616"),
                    (".381711389738", ".381711424546"))
SCALE = 10**15
TAYLOR_ORDER = 24
SPECTRAL_CUT_WIDTH = 72


def dot(row, values):
    return sum(a*b for a, b in zip(row, values, strict=True))


def bounds(value, scale=SCALE):
    scaled = value*scale
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def point(values):
    return tuple(arb(value).mid() for value in values)


def box_at(center, radii):
    return tuple(value+arb(0, radius) for value, radius in zip(center, radii, strict=True))


def matrix(entries):
    value = [[arb(x).mid() for x in row] for row in entries]
    assert not arb_mat(value).det().contains(0)
    return value


def projected_rows(rows, inverse):
    return [[dot(coefficients, column) for column in zip(*rows, strict=True)]
            for coefficients in inverse]


def point_spectra(model, height):
    arcs = model.arcs
    spectra = []
    for charge in model.raw["CHARGES"]:
        links = arcs.links(height, charge, raw=True)
        candidates = arcs.float_levels(arcs.links(height.mid(), charge, raw=True))
        assert arcs.count(arb(0), links) == 0 and arcs.count(arb(20000), links) == 9
        row = []
        for rank, candidate in enumerate(candidates):
            center, radius = arb(candidate), arb("1e-8")
            lo, hi = (center-radius).mid(), (center+radius).mid()
            assert (arcs.count(lo, links), arcs.count(hi, links)) == (rank, rank+1)
            while hi-lo > arb(1)/2**SPECTRAL_CUT_WIDTH:
                mid = ((lo+hi)/2).mid()
                inertia = arcs.count(mid, links)
                assert inertia in (rank, rank+1)
                if inertia == rank:
                    lo = mid
                else:
                    hi = mid
            level = lo.union(hi)
            assert 0 < level < 16 and (not row or row[-1] < level)
            row.append(level)
        assert len(row) == 9
        spectra.append(row)
    return spectra


def double_turn_error(turns, reference):
    differences = []
    for turn, source in zip(turns, reference, strict=True):
        raw = 2*(turn-source)
        winding = (raw+arb(1)/2).floor().unique_fmpz()
        assert winding is not None
        differences.append(raw-winding)
    return differences


class Certificate:
    def __init__(self, sources):
        hashes = {}
        for records in PINS.values():
            for name, digest in records.items():
                assert sha256((sources/name).read_bytes()).hexdigest() == digest, name
                hashes[name] = digest
        self.full = run_path(str(sources/(FULL+".py")))
        (self.forecast, self.model, self.seed, self.continuation, self.integrator,
         dependencies) = self.full["load_public"](sources)
        self.hashes = hashes | dependencies
        self.gauge = self.model.gauge

    def endpoint(self, table, w, length, t):
        sm = self.gauge.flow["sm"]
        with patch.dict(sm, D=[[t*v for v in row] for row in sm["D"]]):
            return self.integrator.full_endpoint(table, w, length, order=TAYLOR_ORDER)

    def variation(self, row, w, profile, strength):
        # 伴随步管对单位量级的末端行设界，线性缩放后恢复原行。
        scale = max(1, int(max(abs(arb(x)).upper() for x in row).ceil().unique_fmpz()))
        tangents = self.full["variations"](
            self.gauge, [x/scale for x in row], w, profile, strength, None)
        return tuple(scale*x for x in tangents[:3])

    def profile(self, table, w, length):
        return self.full["profile_for"](self.continuation, self.model, table, (w, length))

    def solve(self, table, center, radii, inverse, *, length=None):
        # 首组未知数为 (w,L)。次组未知数为 (w,t)，L 作为区间参数。
        trial = box_at(center, radii)
        if length is None:
            w_trial, length_trial = trial
            strength_trial = arb(FIRST_STRENGTH)
            axes = (0, 1)
            length_center = None
        else:
            w_trial, length_trial, strength_trial = trial[0], length, trial[1]
            axes = (0, 2)
            length_center = length.mid()
        assert self.gauge.window[0].contains_interior(w_trial)
        assert self.gauge.window[1].contains_interior(length_trial)
        assert 0 < strength_trial < 1
        gap = self.full["event_order"](self.gauge, table, w_trial, length_trial)
        profile = self.profile(table, w_trial, length_trial)
        rows = projected_rows(self.gauge.rows, inverse)
        jacobian = [self.variation(row, w_trial, profile, strength_trial) for row in rows]
        alpha_gradient = self.variation((0, 1, 0), w_trial, profile, strength_trial)
        defect = [[int(i == j)-row[k] for j, k in enumerate(axes)]
                  for i, row in enumerate(jacobian)]
        norm = max((dot([abs(x) for x in row], radii)/radius).upper()
                   for row, radius in zip(defect, radii, strict=True))
        assert norm < 1, norm

        def anchored(base):
            if length is None:
                values = self.endpoint(table, *base, strength_trial)
                offset = arb(0)
            else:
                values = self.endpoint(table, base[0], length_center, base[1])
                offset = length_trial-length_center
            correction = [dot(row, values)+gradient[1]*offset
                          for row, gradient in zip(rows, jacobian, strict=True)]

            def image(region):
                delta = [x-c for x, c in zip(region, base, strict=True)]
                return tuple(c-r+dot(row, delta)
                             for c, r, row in zip(base, correction, defect, strict=True))

            return values, image

        values, image = anchored(center)
        mapped = image(trial)
        assert all(x.contains_interior(y) for x, y in zip(trial, mapped, strict=True)), (
            trial, mapped, norm)
        root = trial
        for _ in range(12):
            root = self.seed["intersect"](root, image(root))

        # 用已认证根包围的中心再积分，所有均值偏导仍取原试探盒。
        center = point(root)
        values, image = anchored(center)
        for _ in range(16):
            root = self.seed["intersect"](root, image(root))
        offsets = (root[0]-center[0], root[1]-center[1], arb(0)) if length is None else (
            root[0]-center[0], length_trial-length_center, root[1]-center[1])
        inverse_alpha = values[1]+dot(alpha_gradient, offsets)
        assert inverse_alpha > 0
        record = {
            "trial_e15": [bounds(x) for x in trial],
            "first_image_e15": [bounds(x) for x in mapped],
            "root_e15": [bounds(x) for x in root],
            "inverse_alpha_e15": bounds(inverse_alpha),
            "minimum_event_gap_e15": bounds(gap)[0],
            "contraction_e15": bounds(norm)[1],
        }
        return root, inverse_alpha, record

    def all_strengths(self, table, center, length):
        # 用公版允许阈值换序的均值偏导包围整条 (w,L) 根曲线。
        w, t = center
        base = (w, length.mid())
        radii = tuple(map(arb, (".0010", ".020")))
        trial = box_at(base, radii)
        assert all(axis.contains_interior(x) for axis, x in zip(self.gauge.window, trial))
        profile = self.profile(table, *trial)
        adjoint = self.continuation["adjoint_row"]
        rows = projected_rows(self.gauge.rows, matrix(FIRST_INVERSE))
        jacobian = [adjoint(self.gauge, row, trial[0], profile) for row in rows]
        defect = [[int(i == j)-entry for j, entry in enumerate(row)]
                  for i, (row, _) in enumerate(jacobian)]
        norm = max((dot([abs(x) for x in row], radii)/radius).upper()
                   for row, radius in zip(defect, radii, strict=True))
        assert norm < 1
        a = self.endpoint(table, *base, t)
        strengths = arb(0).union(1)-t
        correction = [dot(row, a)+strengths*gradient
                      for row, (_, gradient) in zip(rows, jacobian, strict=True)]
        mapped = self.seed["fixed_point_image"](base, correction, defect, trial)
        assert all(x.contains_interior(y) for x, y in zip(trial, mapped, strict=True)), (
            trial, mapped, norm)
        ((fw, fl), ft), ((gw, gl), gt) = [
            adjoint(self.gauge, row, trial[0], profile) for row in self.gauge.rows]
        gauge_det = fw*gl-fl*gw
        assert gauge_det < 0
        slope = (gw*ft-fw*gt)/gauge_det
        assert slope < 0
        return {
            "trial_w_L_e15": [bounds(x) for x in trial],
            "mapped_w_L_e15": [bounds(x) for x in mapped],
            "contraction_e15": bounds(norm)[1],
            "secant_determinant_e15": bounds(gauge_det),
            "delta_L_over_delta_t_e15": bounds(slope),
        }


def replay(sources):
    ctx.prec, ctx.threads = 160, 1
    certificate = Certificate(sources)
    model, seed, full = certificate.model, certificate.seed, certificate.full
    continuous_root = [arb(lo).union(arb(hi)) for lo, hi in CONTINUOUS_TURNS]
    continuous_trial = box_at(point(full["CENTER"][3:]), tuple(map(arb, full["RADII"][3:])))
    logs, evidence = {}, {}
    for number in (FIRST_REFERENCE, *TARGETS, COMPARISON, *TOLERANCES):
        height, ordinal = full["actual_zero"](seed, certificate.forecast, number)
        spectrum = point_spectra(model, height)
        logs[number] = full["logarithms"](spectrum)
        turns = full["to_turns"](model.arcs, height)
        record = {
            "ordinal": ordinal,
            "ordered_energies_e21": [[bounds(v, 10**21) for v in row] for row in spectrum],
            "original_turns_e15": [bounds(v) for v in turns],
            "inertia_at_0_and_20000_per_charge": [[0, 9]]*5,
        }
        if number in SECOND_CENTERS:
            differences = double_turn_error(turns, continuous_root)
            distance = max(abs(v).lower() for v in differences).union(
                max(abs(v).upper() for v in differences))
            record["signed_double_turn_error_e15"] = [bounds(v) for v in differences]
            record["double_turn_max_error_e15"] = bounds(distance)
            assert any(not v.contains(0) for v in double_turn_error(turns, continuous_trial))
            if number in TOLERANCES:
                assert distance < arb(TOLERANCES[number])
        evidence[number] = record

    table_for = model.raw["threshold_table"]
    table, thresholds = table_for(certificate.gauge, logs[FIRST_REFERENCE], logs[TARGETS[0]])
    first, alpha, record = certificate.solve(
        table, point(FIRST_CENTER), tuple(map(arb, ("5e-9", "15e-9"))), matrix(FIRST_INVERSE))
    record.update(thresholds=thresholds, Q_GeV_e2=bounds(1000*first[1].exp(), 100))

    seconds, errors = {}, {}
    for reference, guess in SECOND_CENTERS.items():
        table, thresholds = table_for(certificate.gauge, logs[reference], logs[TARGETS[1]])
        center = point(guess)
        root, second_alpha, detail = certificate.solve(
            table, center, tuple(map(arb, ("8e-8", "8e-6"))), matrix(SECOND_INVERSE),
            length=first[1])
        dw, da = root[0]-first[0], second_alpha-alpha
        assert not da.contains(0), (reference, da)
        if reference in TOLERANCES:
            assert not dw.contains(0), (reference, dw)
        errors[reference] = (dw, da)
        detail.update(delta_w_e15=bounds(dw), delta_inverse_alpha_e15=bounds(da),
                      thresholds=thresholds,
                      all_physical_strengths=certificate.all_strengths(table, center, first[1]))
        seconds[reference] = detail

    contraction = {}
    selected = tuple(TOLERANCES)
    for old, new in zip(selected, selected[1:]):
        ratios = [abs(x)/abs(y) for x, y in zip(errors[old], errors[new], strict=True)]
        assert all(v > 1 for v in ratios)
        contraction[f"{old}->{new}"] = [bounds(v) for v in ratios]
    compared_to_181 = {}
    for number in selected:
        ratios = [abs(x)/abs(y) for x, y in zip(errors[COMPARISON], errors[number], strict=True)]
        compared_to_181[number] = [[max(0, lo), hi] for lo, hi in map(bounds, ratios)]
    return {
        "format": "ch39-first-phase-hit-actual-gauge-observables/v1",
        "public_objects": PINS | full["PINS"],
        "checked_sources_sha256": certificate.hashes,
        "runtime": {"arb_precision_bits": 160, "zero_precision_bits": 192,
                    "flint_threads": 1, "taylor_order": TAYLOR_ORDER,
                    "spectrum_cut_width_power_of_two": SPECTRAL_CUT_WIDTH},
        "targets": TARGETS,
        "charges": model.raw["CHARGES"],
        "first_reference": FIRST_REFERENCE,
        "first_strength": FIRST_STRENGTH,
        "selection_tolerances_double_turns": TOLERANCES,
        "first": record,
        "zero_and_spectrum": evidence,
        "second_at_exact_first_L": seconds,
        "absolute_error_shrink_factors_e15": contraction,
        "absolute_error_of_181_over_candidate_e15": compared_to_181,
    }


def main():
    if not __debug__:
        raise SystemExit("复算需要启用断言。")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    print(json.dumps(replay(args.sources.resolve()), sort_keys=True, separators=(",", ":"),
                     allow_nan=False))


if __name__ == "__main__":
    main()
