"""Recompute the pre-reveal raw-mirror forecasts from analytic inputs."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
from struct import Struct
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx, fmpz


FORMAT = "ch39-raw-mirror-enriched-4194305"
FORMULAS = "b3c6d13e842fb31dd3eff9625f91296e41def0fc"
MODEL = "b50192c213f2c32407f346ef058373eb3522fc81"
POOL = range(2**22+1, 2**22+4097)
MODELS = ("g", "H", "R")
CHORDS = (724, 804)
HEIGHT_SCALE, TURN_SCALE = 2**40, 2**32
X = ((4243904, 4243907), (12523108, 12523111))
X_CENTER_TICKS = tuple((lo+hi)*2**7 for lo, hi in X)
POOL_ROW = Struct(">IQIIQIIQII")
WORD_ROW = Struct(">QQQ")
REFERENCE_ENDS = (1876945321, 1876945322)
HERE = Path(__file__).resolve().parent


PINNED_READOUT_SOURCES = (
    "actual-clock-square-roots",
    "affine-scale-two-loop",
    "all-phase-light-tower-floor",
    "arc-relative-determinant",
    "charged-down-branches",
    "charged-unification-decade",
    "closed-down-transverse-roots",
    "closed-down-two-loop-crossing",
    "closed-five-link-three-clock38",
    "closed-five-link-three-patches",
    "continuum-arc-two-loop",
    "continuum-charged-running",
    "equal-determinant-two-loop",
    "fifth-root-index-torus",
    "finite-phase-label-gauge",
    "flavour-symmetry-gap",
    "free-reference-candidate-magnetic-index",
    "free-reference-chiral-gauge",
    "full-index-three-local-patches",
    "gauge-density-projection-compensated",
    "global-density-gauge-exclusion-area",
    "joint-gauge-chiral-index-area",
    "light-yukawa-full-magnetic-rectangles",
    "light-yukawa-magnetic-targets",
    "local-weyl-coordination",
    "native-color-masses",
    "one-doubled-replica-full-feedback",
    "prime-hardy-gram-gauge",
    "prime-only-thousand-gauge",
    "raw-mirror-amplitude-gauge-meetings",
    "refined-340-gauge",
    "refined-first-mass",
    "refined-nine-thresholds",
    "rh-driven-local-index-certificate",
    "rh-driven-local-index-search",
    "self-reference-global-joint",
    "sharp-gauge-taylor",
    "six-moving-thresholds",
    "two-arc-dilation-cutoffs",
    "two-loop-shell-separation",
    "unit-gauge-root-index-range-zero",
    "unit-joint-residual-exclusion",
    "weyl-full-clock-endpoint",
    "weyl-two-zero-clocks",
)


def theta(height, log_pi):
    return acb(arb(1)/4, height/2).lgamma().imag-height*log_pi/2


def derivative(height, log_pi):
    return (acb(arb(1)/4, height/2).digamma().real-log_pi)/2


def midpoint(n, pi, log_pi):
    target = (arb(n)-arb(3)/2)*pi
    y = arb(n)-arb(11)/8
    height = 2*pi*y/(y/arb(1).exp()).lambertw()
    for _ in range(3):
        height = (height-(theta(height, log_pi)-target)/derivative(height, log_pi)).mid()
    radius = arb("1e-30")
    cell = height+arb(0, radius)
    assert theta(height-radius, log_pi) < target < theta(height+radius, log_pi)
    assert derivative(cell, log_pi) > 0
    return cell


def angular_slopes():
    base = (1-arb(244)/1734).acos()
    return tuple((1-arb(d)/1734).acos()-base for d in CHORDS)


def unique_floor(value):
    word = value.floor().unique_fmpz()
    if word is None:
        raise ArithmeticError(f"floor unresolved for {value}")
    return int(word)


def round_half_up(scaled):
    half = arb(1)/2
    word = unique_floor(scaled+half)
    lower, upper = word-half, word+half
    # An exact lower tie belongs to this word. Intervals crossing a tie fail.
    assert (scaled > lower or scaled == lower) and scaled < upper
    return word, min((scaled-lower).lower(), (upper-scaled).lower())


def cutoff_indices(height, log_two):
    block = 1 << unique_floor(height.log()/log_two)
    assert block < height < 2*block
    return block


def torus_distance(ticks):
    folds = [min((a-b) % TURN_SCALE, (b-a) % TURN_SCALE)
             for a, b in zip(ticks, X_CENTER_TICKS, strict=True)]
    return max(folds)


def control_key(n):
    return sha256(f"ch39-control-v1:{n}".encode("utf-8")).digest(), n


def pool_commitment(precision):
    ctx.threads = 1
    with ctx.workprec(precision):
        pi, log_pi, log_two = arb.pi(), arb.pi().log(), arb(2).log()
        turn_slopes = tuple(TURN_SCALE*s/(2*pi) for s in angular_slopes())
        terms, short_sums, truncations = [], {}, Counter()
        rounding_margins = [arb(1), arb(1)]
        slope_floor = None
        rows = {}
        pool_hash, word_hash = sha256(), sha256()

        def main_sum(height):
            count = unique_floor((height/(2*pi)).sqrt())
            truncations[count] += 1
            for k in range(len(terms)+1, count+1):
                terms.append((arb(k).log(), 1/arb(k).sqrt()))
            phase = theta(height, log_pi)
            return 2*sum((phase-height*log_k).cos()*weight for log_k, weight in terms[:count])

        previous_gram = arb.gram_point(POOL.start-2)
        for n in POOL:
            g = midpoint(n, pi, log_pi)
            block = cutoff_indices(g, log_two)
            if block not in short_sums:
                log_t = arb(block).log()
                cutoff = (log_t/log_t.log()**2).exp()
                last = unique_floor(cutoff)
                primes = [p for p in range(2, last+1) if fmpz(p).is_prime()]
                short_sums[block] = last, primes, [(arb(p).log(), 1/arb(p).sqrt()) for p in primes]
            _, _, prime_terms = short_sums[block]
            H = g+sum((g*log_p).sin()*weight for log_p, weight in prime_terms)/derivative(g, log_pi)
            gram = arb.gram_point(n-1)
            delta = (gram-previous_gram)/16
            previous_gram = gram
            assert delta > 0
            slope = (main_sum(g+delta)-main_sum(g-delta))/(2*delta)
            assert not slope.contains(0)
            floor = abs(slope).lower()
            slope_floor = floor if slope_floor is None else min(slope_floor, floor)
            R = g-main_sum(g)/slope

            row = []
            for height in (g, H, R):
                word, margin = round_half_up(height*HEIGHT_SCALE)
                rounding_margins[0] = min(rounding_margins[0], margin)
                turn_words = []
                for angular_rate in turn_slopes:
                    turn_word, margin = round_half_up(angular_rate*word/HEIGHT_SCALE)
                    rounding_margins[1] = min(rounding_margins[1], margin)
                    turn_words.append(turn_word % TURN_SCALE)
                row.append([word, *turn_words])
            pool_hash.update(POOL_ROW.pack(n, *(item for entry in row for item in entry)))
            word_hash.update(WORD_ROW.pack(*(entry[0] for entry in row)))
            rows[n] = row

        cohorts = {}
        for column, name in enumerate(MODELS):
            cohorts[name] = sorted(rows, key=lambda n: (torus_distance(rows[n][column][1:]), n))[:12]
        enriched = sorted(set().union(*cohorts.values()))
        enriched_set = set(enriched)
        controls = sorted((n for n in POOL if n not in enriched_set), key=control_key)[:12]
        selected = sorted(enriched+controls)
        result = {
            "format": FORMAT+"/forecast-v1",
            "formula_source": FORMULAS,
            "gauge_source": MODEL,
            "reference": 35,
            "reference_height_interval_numerators_over_2_pow_24": list(REFERENCE_ENDS),
            "feedback": 1,
            "height_fraction_bits": 40,
            "turn_fraction_bits": 32,
            "chords": list(CHORDS),
            "models": list(MODELS),
            "pool": [POOL.start, POOL.stop-1],
            "pool_rows_sha256": pool_hash.hexdigest(),
            "pool_height_words_sha256": word_hash.hexdigest(),
            "X_interval_numerators_over_2_pow_24": X,
            "X_center_turn_ticks": X_CENTER_TICKS,
            "short_sums": {str(block): {"cutoff_floor": last, "primes": primes}
                           for block, (last, primes, _) in short_sums.items()},
            "R_truncation_histogram": dict(truncations),
            "R_abs_slope_lower_e12": unique_floor(slope_floor*10**12),
            "height_and_turn_rounding_margin_lower_e12_ticks": [
                unique_floor(margin*10**12) for margin in rounding_margins],
            "cohorts": cohorts,
            "enriched_union": enriched,
            "controls": controls,
            "rows": [
                {"n": n, "cohorts": [mode for mode in MODELS if n in cohorts[mode]],
                 "control": n not in enriched_set,
                 "predictions": {
                     mode: {"word": word, "turn_ticks": turns, "distance_ticks": torus_distance(turns)}
                     for mode, (word, *turns) in zip(MODELS, rows[n], strict=True)}}
                for n in selected],
        }
        return result


def selected_functions(path, names, bindings):
    """Load named functions without the catalogue imports of the old scanner."""
    import ast

    tree = ast.parse(path.read_bytes(), filename=str(path))
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    assert {node.name for node in functions} == set(names)
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), bindings)
    return bindings


def ticks_bounds(values, scale=10**12):
    return [[unique_floor(v.lower()*scale), -unique_floor(-v.upper()*scale)] for v in values]


class Readouts:
    def __init__(self, sources):
        from itertools import product
        from runpy import run_path

        def load(name):
            return run_path(str(sources/f"ch39-{name}.py"))

        ctx.prec, ctx.threads = 160, 1
        self.raw = load("raw-mirror-amplitude-gauge-meetings")
        self.feedback = load("light-yukawa-full-magnetic-rectangles")
        self.point = load("light-yukawa-magnetic-targets")
        self.refined = load("refined-340-gauge")
        free = load("free-reference-chiral-gauge")
        replica = load("one-doubled-replica-full-feedback")
        self.gauge = replica["fixed_table_flow"](self.refined, free)
        self.feedback["check_inputs"](self.gauge, self.point, load("flavour-symmetry-gap")["ckm"])
        model = free["same"]["load_model"]()
        native = self.gauge.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        self.arcs = self.raw["ArcSpectrum"](model, self.inertia_with_fallback(inertia))
        self.slopes = angular_slopes()
        assert all(s.overlaps(model["theta"](d)-model["theta"](244))
                   for d, s in zip(CHORDS, self.slopes, strict=True))
        assert self.gauge.charged["charges"] == self.raw["CHARGES"]
        assert self.gauge.charged["high"].overlaps(arb(self.raw["HEAVY_TEST"]).log()/2-arb(32).log())
        self.true_faces = ((-arb(9)/20, -arb(2)/5), (12*self.gauge.log10, 13*self.gauge.log10))
        left, right = (arb(v)/2**24 for v in REFERENCE_ENDS)
        # Only the actual, previously certified reference is evaluated.
        reference = acb.zeta_zero(35)
        assert reference.real == arb(1)/2 and left < reference.imag < right
        self.reference = self.spectra(reference.imag)
        self.magnetic_module = None
        self.magnetic_data = None
        self.sources = sources
        self.load = load
        self.magnetic_bindings = {"arb": arb, "acb": acb, "SCALE": 10**12, "product": product}

    @staticmethod
    def inertia_with_fallback(ldl):
        from flint import acb_mat
        import numpy as np

        def count(matrix, mass, shift):
            try:
                return ldl(matrix, mass, shift)
            except AssertionError:
                assert shift == 0
            # Floating eigenvectors only propose sign subspaces. Strict
            # diagonal dominance of both interval compressions proves inertia.
            eigenvalues, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
            assert not np.any(eigenvalues == 0)
            for sign in (-1, 1):
                columns = vectors[:, sign*eigenvalues > 0]
                if columns.shape[1] == 0:
                    continue
                basis = acb_mat(columns.tolist())
                form = sign*(basis.conjugate().transpose()*(matrix*basis))
                assert all(form[i, i].real > sum(abs(form[i, j])
                           for j in range(form.ncols()) if j != i)
                           for i in range(form.nrows()))
            return int(np.count_nonzero(eigenvalues < 0))

        return count

    def spectra(self, cell):
        levels = []
        for charge in self.raw["CHARGES"]:
            point = self.arcs.links(cell.mid(), charge, raw=True)
            links = self.arcs.links(cell, charge, raw=True)
            assert self.arcs.count(arb(0), links) == 0
            assert self.arcs.count(arb(self.raw["HEAVY_TEST"]), links) == 9
            candidates = self.arcs.float_levels(point)
            row = []
            for rank, candidate in enumerate(candidates):
                ends = []
                for sign in (-1, 1):
                    radius = 2e-8
                    for _ in range(12):
                        energy = arb(candidate)+sign*arb(radius)
                        if 0 < energy < 16:
                            try:
                                count = self.arcs.count(energy, links)
                            except (AssertionError, ZeroDivisionError):
                                count = None
                            if count is not None and (count <= rank if sign == -1 else count > rank):
                                ends.append(energy)
                                break
                        radius *= 2
                    else:
                        raise ArithmeticError(f"rank probe unresolved for charge {charge}, rank {rank+1}")
                row.append(ends[0].union(ends[1]).log()/2-arb(32).log())
            levels.append(row)
        return levels

    def inside_window(self, box):
        return all(lo < axis < hi for (lo, hi), axis in zip(self.true_faces, box, strict=True))

    def parameter_image(self, table, box):
        image, details = self.feedback["parameter_image"](
            self.gauge, self.refined, self.point, table, None, None, box, arb(1))
        assert details["minimum_inverse_alpha_lower_e12"] > 3*10**12
        return image, details["minimum_inverse_alpha_lower_e12"]

    def gauge_label(self, table):
        box = self.gauge.window
        trace = []
        for attempt in range(12):
            image, positive_floor = self.parameter_image(table, box)
            trace.append((ticks_bounds(box), ticks_bounds(image), positive_floor))
            for k, (a, b) in enumerate(zip(box, image, strict=True)):
                if not a.overlaps(b):
                    gap = max(a.lower()-b.upper(), b.lower()-a.upper())
                    return 0, {"kind": "separated", "axis": k,
                               "gap_e12": ticks_bounds([gap])[0][0], "maps": trace}
            box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))

            # The image localizes all possible roots. Inflate it to propose a
            # box specific to these thresholds, then independently test its faces.
            trial = tuple(axis.mid()+arb(0, max(2*axis.rad(), arb(pad)))
                          for axis, pad in zip(box, (".00030", ".0048"), strict=True))
            if attempt >= 4 and not self.inside_window(trial):
                inner_window = tuple((lo+arb("1e-8")).union(hi-arb("1e-8"))
                                     for lo, hi in self.true_faces)
                trial = tuple(a.intersection(b) for a, b in zip(trial, inner_window, strict=True))
            if self.inside_window(trial):
                inward, local_floor = self.parameter_image(table, trial)
                if all(a.contains_interior(b) for a, b in zip(trial, inward, strict=True)):
                    margins = [min((b.lower()-a.lower()).lower(), (a.upper()-b.upper()).lower())
                               for a, b in zip(trial, inward, strict=True)]
                    assert all(m > 0 for m in margins)
                    return 1, {"kind": "inward", "box_e12": ticks_bounds(trial),
                               "image_e12": ticks_bounds(inward),
                               "strict_margin_lower_e12": [x[0] for x in ticks_bounds(margins)],
                               "minimum_inverse_alpha_lower_e12": local_floor}
        return None, {"kind": "image_inconclusive", "maps": trace}

    def magnetic_label(self, center, cell):
        with ctx.workprec(128):
            if self.magnetic_module is None:
                path = self.sources/"ch39-free-reference-candidate-magnetic-index.py"
                mag = self.load("fifth-root-index-torus")
                from types import SimpleNamespace
                self.magnetic_module = selected_functions(
                    path, ("prepare", "certify"),
                    {**self.magnetic_bindings, "mag": SimpleNamespace(**mag)},
                )
                self.magnetic_data = self.magnetic_module["prepare"]()
            degree = Counter()
            for i, j, _, p, q in self.magnetic_data[3]:
                degree[i] += abs(p)+abs(q)
                degree[j] += abs(p)+abs(q)
            assert max(degree.values()) == 18
            angles = tuple(slope*center for slope in self.slopes)
            certificate = self.magnetic_module["certify"](self.magnetic_data, angles)
            if certificate["status"] != "invertible":
                return None, certificate
            movement = max(degree.values())*max(abs(slope*(cell-center)).upper() for slope in self.slopes)
            gap = arb(certificate["schur_ticks"])/10**12-movement
            if not gap > 0:
                return None, {"status": "cell_gap_unresolved", **{
                    k: v for k, v in certificate.items() if k != "status"}}
            index = certificate["I"]
            assert certificate["negative"]-518 == index == 518-certificate["positive"]
            full_gap = 1/(10+100*(20+400/gap))
            return index, {**certificate, "cell_schur_motion_upper_e12": ticks_bounds([movement])[0][1],
                           "cell_schur_gap_lower_e12": ticks_bounds([gap])[0][0],
                           "cell_wilson_gap_lower_e12": ticks_bounds([full_gap])[0][0]}

    def labels(self, word):
        center = arb(word)/HEIGHT_SCALE
        cell = center+arb(0, arb(1)/(2*HEIGHT_SCALE))
        try:
            target = self.spectra(cell)
            table, _ = self.raw["threshold_table"](self.gauge, self.reference, target)
            gauge, evidence = self.gauge_label(table)
        except (ArithmeticError, AssertionError, ValueError) as error:
            return {"gauge": None, "F1": None, "joint": None,
                    "gauge_evidence": {"kind": "enclosure_unresolved", "detail": str(error)}}
        index, magnetic = None, None
        if gauge == 1:
            index, magnetic = self.magnetic_label(center, cell)
        joint = 0 if gauge == 0 else None if index is None else int(index == 3)
        return {"gauge": gauge, "F1": index, "joint": joint,
                "gauge_evidence": evidence, "magnetic_evidence": magnetic}


def label_summary(rows):
    def counts(values):
        values = Counter(values)
        return {"positive": values[1], "negative": values[0], "unresolved": values[None],
                "decided": values[0]+values[1]}

    return {
        "gauge": counts(row["gauge"] for row in rows),
        "joint": counts(row["joint"] for row in rows),
        "F1_given_gauge": dict(sorted(Counter(
            str(row["F1"]) if row["F1"] is not None else "unresolved"
            for row in rows if row["gauge"] == 1
        ).items())),
    }


def groups_of(record):
    return {"enriched_union": record["enriched_union"], **record["cohorts"],
            "controls": record["controls"],
            "all": [row["n"] for row in record["rows"]]}


def canonical(record):
    return json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False,
                      separators=(",", ":")).encode("ascii")+b"\n"


def checked_labels(labels, n):
    gauge, index, joint = (labels[field] for field in ("gauge", "F1", "joint"))
    if any(type(v) is not int or v not in (0, 1) for v in (gauge, joint) if v is not None):
        raise ValueError(f"invalid binary label for {n}")
    if index is not None and (type(index) is not int or gauge != 1):
        raise ValueError(f"invalid conditional index for {n}")
    expected = 0 if gauge == 0 else None if index is None else int(index == 3)
    if joint != expected:
        raise ValueError(f"inconsistent joint label for {n}")
    return {"gauge": gauge, "F1": index, "joint": joint}


def score(forecast, forecast_digest, actual):
    if forecast["format"] != FORMAT+"/forecast-v1" or actual["format"] != FORMAT+"/actual-labels-v1":
        raise ValueError("incorrect forecast or actual-label format")
    if actual["forecast_sha256"] != forecast_digest:
        raise ValueError("actual labels must identify the published forecast bytes")
    predicted = {row["n"]: row["predictions"] for row in forecast["rows"]}
    observed = {}
    for row in actual["rows"]:
        n = row["n"]
        if type(n) is not int or n not in predicted or n in observed or set(row) != {"n", "gauge", "F1", "joint"}:
            raise ValueError(f"invalid actual-label row for {n}")
        observed[n] = checked_labels(row, n)
    if observed.keys() != predicted.keys():
        raise ValueError("actual-label rows must cover exactly the frozen selection")

    results = {}
    for group, ns in groups_of(forecast).items():
        group_record = {"count": len(ns), "actual": label_summary([observed[n] for n in ns])}
        for mode in MODELS:
            stats = {}
            for field in ("gauge", "joint"):
                pairs = Counter((predicted[n][mode][field], observed[n][field]) for n in ns)
                both = sum(pairs[x, y] for x in (0, 1) for y in (0, 1))
                stats[field] = {"hit": pairs[1, 1], "false_alarm": pairs[1, 0],
                                "missed": pairs[0, 1], "true_negative": pairs[0, 0],
                                "both_decided": both, "either_unresolved": len(ns)-both,
                                "predicted_unresolved": sum(pairs[None, y] for y in (0, 1, None)),
                                "actual_unresolved": sum(pairs[x, None] for x in (0, 1, None))}
            group_record[mode] = stats
        results[group] = group_record
    return {"format": FORMAT+"/scores-v1", "forecast_sha256": forecast_digest, "groups": results}


def forecast(precision, scratch):
    from tempfile import TemporaryDirectory

    record = pool_commitment(precision)
    with TemporaryDirectory(dir=scratch, prefix=FORMAT+"-") as directory:
        sources = Path(directory)
        source_hash = sha256()
        for name in PINNED_READOUT_SOURCES:
            filename = f"ch39-{name}.py"
            blob = (HERE / filename).read_bytes()
            source_hash.update(filename.encode() + bytes([0]) + sha256(blob).digest())
            (sources / filename).write_bytes(blob)
        if source_hash.hexdigest() != "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6":
            raise ValueError("The bundled readout sources differ from the frozen model.")
        readout = Readouts(sources)
        for row in record["rows"]:
            for mode, prediction in row["predictions"].items():
                prediction.update(readout.labels(prediction["word"]))
                print(f"{row['n']} {mode} gauge={prediction['gauge']} "
                      f"F1={prediction['F1']} joint={prediction['joint']}", file=sys.stderr, flush=True)

    by_index = {row["n"]: row["predictions"] for row in record["rows"]}
    record["forecast_labels"] = {
        group: {mode: label_summary([by_index[n][mode] for n in ns]) for mode in MODELS}
        for group, ns in groups_of(record).items()
    }
    return record


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("forecast", help="emit the pool commitment and certified selected forecasts")
    run.add_argument("--precision", type=int, choices=(256, 384), default=256)
    run.add_argument("--scratch", type=Path, required=True)
    pool = commands.add_parser("pool", help="replay the analytic pool and selection alone")
    pool.add_argument("--precision", type=int, choices=(256, 384), default=256)
    scoring = commands.add_parser("score", help="score certified labels after verified public precommit")
    scoring.add_argument("forecast", type=Path)
    scoring.add_argument("actual", type=Path)
    args = parser.parse_args()
    if args.command == "forecast":
        record = forecast(args.precision, args.scratch)
    elif args.command == "pool":
        record = pool_commitment(args.precision)
    else:
        frozen_bytes = args.forecast.read_bytes()
        record = score(json.loads(frozen_bytes), sha256(frozen_bytes).hexdigest(),
                       json.loads(args.actual.read_bytes()))
    sys.stdout.buffer.write(canonical(record))


if __name__ == "__main__":
    main()
