"""Forecast a prospective, stratified holdout using only the pinned finite models."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import flint
from flint import acb, arb, ctx


STEM = "ch39-gram-parity-33554433-frozen"
HERE = Path(__file__).resolve().parent
REPLAY = "experiments/ch39-omega-research/replay"
PRECEDENT = "5dbf91f0ee138d12579682dc3aa74ed8686e006c"
PIN = "c6a154dc0e811cb96ff833e53374ec6ee3d9639b"
PREVIOUS = "ch39-ranked-saddle-16777217-enriched-forecast.py"
FIXED = "ch39-ranked-saddle-8388609-forecast.py"
SADDLE = "ch39-first-saddle-corrected-gram-heights.py"
NATIVE = "ch39-raw-mirror-enriched-4194305-forecast.py"
PINS = {
    PREVIOUS: (PRECEDENT, "e61825b519d68448412cafabc9fb6750d9c61e44c7290f3593a45f7a6a9299a0"),
    FIXED: (PIN, "9a0abc5211f76150fb2ce67f577e1f84e0e14781a7894c238481946fade93894"),
    SADDLE: (PIN, "7d40c23e7eb749d1987f160fbfba82508e0c1ac19dc0945731b306176037bf60"),
    NATIVE: (PIN, "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb"),
}
START, SIZE, BUFFER, SEPARATION, QUOTA = 2**25 + 1, 4096, 32, 32, 12
GUARD_OFFSETS = (-5, 3)
GUARD = 2**64
SIGN_SCALE = 2**96
REF35 = (1876945321, 1876945322)
HASH_PREFIX = "ch39-gram-parity-fixed-control-v1:"
FIELDS = ("gauge", "F1", "F1_is_3", "joint")


class OracleBlocked(RuntimeError):
    pass


class FiniteAcb(acb):
    @staticmethod
    def zeta_zero(index):
        if index == 35:
            left, right = (arb(tick) / 2**24 for tick in REF35)
            return acb(arb(1) / 2, left.union(right))
        raise OracleBlocked(f"zeta_zero({index})")

    def zeta(self, *args, **kwargs):
        raise OracleBlocked("acb.zeta")


def canonical(value):
    return json.dumps(value, ensure_ascii=True, sort_keys=True, allow_nan=False,
                      separators=(",", ":")).encode("ascii") + b"\n"


def load_sources(directory):
    hashes = {}
    env = {**os.environ, "GIT_NO_LAZY_FETCH": "1", "GIT_OPTIONAL_LOCKS": "0"}

    def stage(name, commit=PIN, expected=None):
        data = check_output(["git", "show", f"{commit}:{REPLAY}/{name}"], cwd=HERE, env=env)
        digest = sha256(data)
        if expected is not None and digest.hexdigest() != expected:
            raise ValueError(f"fixed source SHA-256 mismatch for {name}")
        hashes[name] = {"commit": commit, "sha256": digest.hexdigest()}
        (directory / name).write_bytes(data)
        return digest.digest()

    for name, (commit, digest) in PINS.items():
        stage(name, commit, digest)
    fixed, saddle, previous = (run_path(str(directory / name)) for name in (FIXED, SADDLE, PREVIOUS))

    # Keep the source bytes intact. The sole in-memory change uses the full
    # already frozen reference guard for spectra in place of a live ref35 call.
    path = directory / NATIVE
    code = path.read_text()
    live_reference = ("reference = acb.zeta_zero(35)\n"
                      "        assert reference.real == arb(1)/2 and left < reference.imag < right\n"
                      "        self.reference = self.spectra(reference.imag)")
    assert code.count(live_reference) == 1
    frozen_reference = "self.reference = self.spectra(left.union(right))"
    native = {"__file__": str(path), "__name__": "__frozen_forecast__"}
    exec(compile(code.replace(live_reference, frozen_reference), str(path), "exec"), native)
    assert native["REFERENCE_ENDS"] == REF35
    bundle = sha256()
    for suffix in native["PINNED_READOUT_SOURCES"]:
        name = f"ch39-{suffix}.py"
        bundle.update(name.encode("ascii") + b"\0" + stage(name))
    assert bundle.hexdigest() == fixed["BUNDLE_HASH"]
    return fixed, saddle, previous, native, hashes


def model_guard(saddle, phase, models, m):
    row = {
        "m": m, "nominal_count": m + 1, "expected_sign": (-1)**(m % 2),
        "guard_ticks_2^-64": None, "cutoffs_at_guard_ticks": None,
        "model_sign": None, "model_value_interval_ticks_2^-96": None,
        "flag": None, "reason": None,
    }
    try:
        left, right = phase.gram_guard(m)
        integer = saddle["integer"]
        row["guard_ticks_2^-64"] = [integer(t * GUARD) for t in (left, right)]
        guard = left.union(right)
        if not phase.speed(guard) > 0:
            raise saddle["Unresolved"]("gram_monotonicity_unresolved")
        cutoffs = [(t / phase.two_pi).sqrt().floor().unique_fmpz() for t in (left, right)]
        row["cutoffs_at_guard_ticks"] = [None if k is None else int(k) for k in cutoffs]
        if cutoffs[0] is None or cutoffs[0] != cutoffs[1]:
            raise saddle["Unresolved"]("cutoff_at_lower_guard_unresolved")
        cutoff = int(cutoffs[0])
        if cutoff not in models:
            models[cutoff] = saddle["Model"](phase, cutoff, corrected=True)
        value = models[cutoff].evaluate(guard, guard, arb(0), None)
        interval = saddle["ticks"](value, SIGN_SCALE)
        row["model_value_interval_ticks_2^-96"] = interval
        lower, upper = interval
        observed = 1 if lower > 0 else -1 if upper < 0 else None
        if observed is None:
            raise saddle["Unresolved"]("model_sign_unresolved")
        row["model_sign"] = observed
        row["flag"] = observed != row["expected_sign"]
    except saddle["Unresolved"] as error:
        row["reason"] = str(error)
    return row


def select(saddle, phase, start):
    models = {}
    order = sorted(
        (sha256(f"{HASH_PREFIX}{n}".encode("ascii")).hexdigest(), n)
        for n in range(start + BUFFER, start + SIZE - BUFFER)
    )
    ledger, chosen = [], []
    quotas = {True: 0, False: 0}
    for position, (digest, n) in enumerate(order, 1):
        guard = model_guard(saddle, phase, models, n + GUARD_OFFSETS[0])
        flag = guard["flag"]
        conflicts = [row["n"] for row in chosen if abs(row["n"] - n) < SEPARATION]
        if flag is None:
            status = "unresolved_sign"
        elif quotas[flag] == QUOTA:
            status = "quota_filled"
        elif conflicts:
            status = "separation"
        else:
            status = "selected"
        row = {"n": n, "hash": digest, "hash_position": position, "anchor": guard,
               "selection_status": status, "earlier_selected_within_separation": conflicts}
        ledger.append(row)
        if status == "selected":
            chosen.append(row)
            quotas[flag] += 1
    return ledger, chosen


def predictions(fixed, saddle, previous, phase, chosen):
    cell_at = previous["make_cells"](fixed, saddle, phase)
    rows = []
    for selected in chosen:
        n, anchor = selected["n"], selected["anchor"]
        lower, upper = (n + offset for offset in GUARD_OFFSETS)
        ranks, window = previous["rank_window"](fixed, cell_at, lower, upper)
        assert window["nominal_count_at_lower_gram"] == lower + 1 == anchor["nominal_count"]
        rank = ranks.get(n)
        if rank is None:
            issue = "cumulative_rank_unresolved" if window["first_break"] else "rank_beyond_upper_padding"
            result = {**fixed["null_height"](issue), "gram_left_index": None,
                      "gram_right_index": None, "root_ordinal_in_cell": None,
                      "bracket_ticks_2^-64": None}
        else:
            cell = cell_at(rank["gram_left_index"])
            root = cell["roots"][rank["root_ordinal_in_cell"] - 1]
            result = {**rank, "gram_right_index": cell["gram_right_index"],
                      "bracket_ticks_2^-64": root["bracket_ticks_2^-64"]}
        rows.append({
            "n": n, "nominal_rank": n, "selection_hash": selected["hash"],
            "hash_position": selected["hash_position"], "design": "direct_hash_control",
            "group": "flagged" if anchor["flag"] else "unflagged", "anchor": anchor,
            "corrected": result, "window": window,
        })
    return sorted(rows, key=lambda row: row["n"])


def attach_native(fixed, native, directory, rows):
    words = sorted({row["corrected"]["word_2^-40"] for row in rows} - {None})
    labels = {}
    readout, setup_error = None, None
    if words:
        try:
            readout = native["Readouts"](directory)
        except (*fixed["NATIVE_UNRESOLVED"], OracleBlocked) as error:
            setup_error = fixed["error_evidence"](error)
    preparation_error = None
    for word in words:
        if setup_error is None:
            try:
                label, preparation_error = fixed["read_labels"](readout, word, preparation_error)
            except OracleBlocked as error:
                label = {"gauge_evidence": fixed["error_evidence"](error)}
        else:
            label = {"gauge_evidence": setup_error}
        if "joint" not in label:
            label.update(dict.fromkeys(FIELDS))
            label.update(dict.fromkeys(("gauge_reason", "F1_reason", "joint_reason"),
                                       "finite_native_readout_unavailable"))
        labels[str(word)] = label

    for row in rows:
        word = row["corrected"]["word_2^-40"]
        if word is None:
            reason = row["corrected"]["word_2^-40_reason"]
            row["native"] = {**dict.fromkeys(FIELDS),
                             **dict.fromkeys(("gauge_reason", "F1_reason", "joint_reason"), reason)}
        else:
            row["native"] = {k: v for k, v in labels[str(word)].items() if not k.endswith("_evidence")}
    return labels


def score_plan():
    return {
        "opening": "After public reseal only. Use independently certified absolute-rank true "
                   "intervals at the frozen n and concordant certified strip counts at the "
                   "two frozen endpoints of G_m. Keep each original group, n and prediction.",
        "a_parity": {
            "truth": "delta = N(G_m) - (m+1); odd iff delta mod 2 = 1, including negative delta",
            "prediction": {"flagged": "odd", "unflagged": "even"},
            "report": "2x3 counts by flag vs odd/even/unresolved, both odd rates over the planned "
                      "12 and their resolved denominators, resolved odd-rate difference flagged "
                      "minus unflagged, and all-24 agreement with unresolved counted separately. "
                      "Bound the odd-rate difference using both extreme assignments of missing truth. "
                      "Directional support requires higher resolved odd rate among flagged rows. "
                      "Treat the stratified comparison as descriptive for this sample.",
        },
        "b_retained_coarse": {
            "truth": "Nearest 2^-7 word of the independently certified true zero of frozen index n",
            "report": "Among all 12 unflagged rows, report exact word matches, misses, prediction "
                      "abstentions and truth abstentions, jointly missing counted once. Report "
                      "matches/12 and matches/jointly_decided. List signed word error predicted "
                      "minus true, including exact zero, and report the flagged group separately.",
        },
        "c_even_displacements": {
            "truth": "All rows with resolved even delta, with unflagged primary and flagged secondary",
            "report": "Give signed delta histogram including zero, counts of abs(delta)=0,2,4,>=6, "
                      "and median and maximum abs(delta). List each nonzero even row with abs(delta), "
                      "signed 2^-7 and 2^-40 word errors and their absolute values. Report word-error "
                      "severity for even-zero and even-nonzero separately, with median and max "
                      "absolute ticks among jointly decided and explicit unavailable counts. "
                      "Count coarse errors at delta=0 as well.",
        },
        "fixed_denominators": {"all": 24, "flagged": 12, "unflagged": 12},
        "secondary_native": "Compare original predicted gauge, F1 and joint to independent ref35 "
                            "s=1 truth at index n, with 24 planned and full coverage by group. "
                            "Keep word errors and label errors regardless of delta.",
        "missing_and_reanchoring": "Keep every selected row and each unavailable field and reason. "
                                  "No replacements or shifted-root rescoring in primary results.",
    }


def forecast(directory, start):
    ctx.prec, ctx.threads = 160, 1
    flint.acb = FiniteAcb
    try:
        fixed, saddle, previous, native, hashes = load_sources(directory)
        assert fixed["PRECISION"] == ctx.prec
        phase = saddle["Phase"]()
        ledger, chosen = select(saddle, phase, start)
        if Counter(row["anchor"]["flag"] for row in chosen) != {True: QUOTA, False: QUOTA}:
            return {"stage": "selection_incomplete", "selection": ledger, "start": start}
        print(f"Certified model signs for {len(ledger)} candidates; ranking {len(chosen)} windows",
              file=sys.stderr, flush=True)
        rows = predictions(fixed, saddle, previous, phase, chosen)
        print("Completed Gram windows; evaluating fixed-reference native predictions",
              file=sys.stderr, flush=True)
        labels = attach_native(fixed, native, directory, rows)
    finally:
        flint.acb = acb
    plan = score_plan()
    summary = {}
    for group in ("flagged", "unflagged"):
        members = [row for row in rows if row["group"] == group]
        summary[group] = {
            "selected": len(members),
            "word_2^-7_decided": sum(r["corrected"]["word_2^-7"] is not None for r in members),
            "word_2^-40_decided": sum(r["corrected"]["word_2^-40"] is not None for r in members),
            "native_decided": {f: sum(r["native"][f] is not None for r in members) for f in FIELDS},
        }
    return {
        "format": STEM + "/v1", "stage": "forecast", "scope": "fixed finite model",
        "source_sha256": hashes, "native_bundle_sha256": fixed["BUNDLE_HASH"],
        "selection_rule": {
            "nominal_pool_inclusive": [start, start + SIZE - 1], "pool_size": SIZE,
            "edge_buffer_each_side": BUFFER, "edge_excluded": 2 * BUFFER,
            "hash_prefix_ascii": HASH_PREFIX, "hash_input": "prefix + n in decimal ASCII",
            "visit_rule": "sort by ascending (SHA-256 hex, n), evaluate entire eligible range; "
                          "accept first resolved row per stratum with quota and separation",
            "eligible_count": len(ledger), "planned_by_flag": QUOTA,
            "minimum_target_distance_inclusive": SEPARATION,
            "lower_and_upper_gram_offsets": list(GUARD_OFFSETS),
            "flag_rule": "strict corrected finite model sign over whole lower guard differs "
                         "from (-1)^m; unresolved sign skips selection",
            "nominal_count_rule": "m+1 at G_m; count ascending roots of fixed finite model",
            "selection_status_counts": dict(Counter(r["selection_status"] for r in ledger)),
            "flags_over_entire_eligible_pool": dict(Counter(str(r["anchor"]["flag"]).lower()
                                                            for r in ledger)),
            "ordered_eligible_pairs_sha256": sha256(canonical([[r["hash"], r["n"]]
                                                              for r in ledger])).hexdigest(),
            "selected_in_hash_order": [r["n"] for r in chosen],
        },
        "numerics": {"arb_precision_bits": ctx.prec, "threads": ctx.threads,
                     "gram_guard_fraction_bits": 64, "model_value_fraction_bits": 96,
                     "cell_partition_max_depth": 16, "root_refinement_max_rounds": 80,
                     "word_rule": "nearest integer after scaling by 2^7 or 2^40; "
                                  "require strict containment in the rounding cell"},
        "native_model": {
            "reference_index": 35, "reference_guard_ticks_2^-24": list(REF35), "feedback": 1,
            "reference_input": "full published guard, no live reference evaluation",
            "target_input": "closed nearest integer 2^-40 word cell",
            "joint_rule": "gauge and F1=3; a decided false component sets joint=0",
            "gauge_window": [["-9/20", "-2/5"], ["12 log(10)", "13 log(10)"]],
            "wilson_mass": "139/40", "wilson_charge": 1, "clock_winding": 1,
        },
        "score_plan": plan, "forecast_denominators": summary,
        "selection": ledger, "rows": rows, "native_readouts_by_word_2^-40": labels,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pool-exponent", type=int, default=25,
                        help="25 for the nominal pool; higher only after metadata collision audit")
    args = parser.parse_args()
    if args.pool_exponent < 25:
        parser.error("pool exponent must be >= 25")
    with TemporaryDirectory(prefix=STEM + "-") as temporary:
        result = forecast(Path(temporary), 2**args.pool_exponent + 1)
    sys.stdout.buffer.write(canonical(result))
    return int(result["stage"] != "forecast")


if __name__ == "__main__":
    raise SystemExit(main())
