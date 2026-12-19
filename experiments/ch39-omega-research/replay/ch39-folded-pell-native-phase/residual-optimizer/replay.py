"""Replay the fixed Pell optimizer and finite endpoint exclusions through depth 282."""

import argparse
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
import json
from math import comb
import os
from pathlib import Path
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
REPOSITORY_REPLAY = Path("experiments/ch39-omega-research/replay")


def checked(data, digest, label):
    actual = sha256(data).hexdigest()
    if actual != digest:
        raise ValueError(f"SHA-256 mismatch for {label}: expected {digest}, got {actual}")
    return data


def read_experiments(repo, source):
    env = dict(os.environ, GIT_ALLOW_PROTOCOL="", GIT_NO_LAZY_FETCH="1")
    files = {}
    for name, digest in source["sha256"].items():
        ref = f"{source['commit']}:{name}"
        data = run(
            ["git", "--no-replace-objects", "-C", str(repo), "cat-file", "blob", ref],
            env=env,
            stdout=PIPE,
            check=True,
        ).stdout
        files[Path(name)] = checked(data, digest, ref)
    return files


def load_module(data, filename):
    namespace = {"__name__": Path(filename).stem, "__file__": str(filename)}
    exec(compile(data, str(filename), "exec"), namespace)
    return namespace


def exact_stdout(entry_point, expected, label):
    output = StringIO()
    with redirect_stdout(output):
        entry_point()
    receipt = output.getvalue().encode("utf-8")
    if receipt != expected:
        raise ValueError(f"Recomputed {label} receipt differs from the frozen bytes")
    return receipt


def read_archive(manifest):
    return {
        Path(name): checked((HERE / name).read_bytes(), digest, name)
        for name, digest in manifest["archive_sha256"].items()
    }


def compute_prerequisites(experiments, manifest, archive):
    residual_path = Path(manifest["residual_source"])
    residual = load_module(archive[residual_path], HERE / residual_path)

    # The original absolute names remain as provenance keys in both receipts.
    # Rebase their reads to the packaged archives and pinned Git blobs.
    def archive_key(original):
        return Path("archive") / original.relative_to(residual["EVIDENCE"])

    raw = {
        original: checked(archive[archive_key(original)], digest, archive_key(original))
        for original, digest in residual["PINS"].items()
    }
    frontier_path = residual["ARCHIVE"] / "frontier.py"
    frontier = load_module(raw[frontier_path], HERE / archive_key(frontier_path))

    def frontier_bytes(original):
        if original.is_relative_to(frontier["REPLAY"]):
            path = REPOSITORY_REPLAY / original.relative_to(frontier["REPLAY"])
            return experiments[path]
        return archive[archive_key(original)]

    inputs = {
        original: checked(frontier_bytes(original), digest, original)
        for original, digest in frontier["PINS"].items()
    }
    phase = frontier["PHASE"]
    phase_ref = REPOSITORY_REPLAY / phase.relative_to(frontier["REPLAY"])
    endpoint_path = residual["ENDPOINT"] / "endpoint-data.json"
    endpoint = json.loads(raw[endpoint_path])
    tie_window = json.loads(inputs[phase / "tie-124/endpoint-window.json"])
    audit_path = residual["INCLUSIVE_AUDIT"].with_name("independent-audit.json")
    audit = json.loads(archive[archive_key(audit_path)])
    assert tie_window["source_sha256"]["R547 endpoint-data.json"] == residual["PINS"][endpoint_path]
    assert endpoint["strength_bracket"] == tie_window["strength_bracket"]
    assert endpoint["dyadic_denominator"] == tie_window["dyadic_denominator"] == audit["dyadic_denominator"]
    assert endpoint["terminal_window_numerators"] == tie_window["terminal_window_numerators"] == audit["target_dyadic"]
    assert audit["cut_counts"] == [39, 169, 107] and max(audit["cut_maxima_e105"]) < 0
    assert experiments[phase_ref / "closure-124/original/tail.exit"] == b"0\n"

    matched_path = phase / "tie-124/matched.py"
    matched_ref = phase_ref / "tie-124/matched.py"
    matched = load_module(inputs[matched_path], matched_ref)

    # Run both original numerical entry points with only their I/O rebound.
    frontier["source_bytes"] = lambda: inputs
    frontier["run_path"] = {str(matched_path): matched}.__getitem__
    frontier_receipt = raw[residual["ARCHIVE"] / "frontier-receipt.json"]
    exact_stdout(frontier["main"], frontier_receipt, "frontier")

    residual["load_sources"] = lambda: (
        raw, SimpleNamespace(**frontier), inputs, SimpleNamespace(**matched)
    )
    report = residual["main"]()
    receipt = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("utf-8")
    if receipt != archive[residual_path.with_name("residual-receipt.json")]:
        raise ValueError("Recomputed residual receipt differs from the frozen bytes")
    return SimpleNamespace(
        frontier=SimpleNamespace(**frontier),
        matched=SimpleNamespace(**matched),
        inputs=inputs,
        frontier_report=json.loads(frontier_receipt),
        residual_report=report,
    )


def compute_optimizer(experiments, manifest, archive):
    source = Path(manifest["optimizer_source"])
    expected = archive[source.with_name("optimizer-receipt.json")]
    optimizer = load_module(archive[source], HERE / source)
    prerequisite = compute_prerequisites(experiments, manifest, archive)
    frontier_report = prerequisite.frontier_report
    residual_report = prerequisite.residual_report

    evidence = optimizer["SEAT"].parents[1]
    certificate = json.loads(expected)
    for original, digest in certificate["source_sha256"].items():
        path = Path("archive") / Path(original).relative_to(evidence)
        checked(archive[path], digest, path)

    stages = {name: Path(path) for name, path in manifest["stage_results"].items()}
    prior_results = [str(evidence / stages[name].relative_to("archive")) for name in ("R560", "R561")]
    assert certificate["stage_receipts"] == prior_results
    frontier_result = json.loads(archive[stages["R560"]])["conclusion"]
    residual_result = json.loads(archive[stages["R561"]])["conclusion"]
    assert frontier_result["verdict"] == residual_result["verdict"] == "propose"
    approval = json.loads(archive[stages["R564"]])["conclusion"]
    assert approval["verdict"] == "approve"
    approved = approval["verification"]["artifacts"]
    for filename in ("optimizer.py", "proof.md", "optimizer-receipt.json"):
        artifact = source.with_name(filename)
        pin = approved[filename]
        assert Path(pin["path"]) == evidence / artifact.relative_to("archive")
        checked(archive[artifact], pin["sha256"], artifact)

    audit_path = Path(manifest["audit_receipt"])
    audit_pin = approved["audit-receipt.json"]
    assert Path(audit_pin["path"]) == evidence / audit_path.relative_to("archive")
    audit = json.loads(checked(archive[audit_path], audit_pin["sha256"], audit_path))
    assert audit["closure"] == certificate["closure"]
    for field in (
        "minimum_depth",
        "strict_log_radius_about_either_admitted_optimizer",
        "closed_phase_window_e105",
    ):
        assert audit["1322"][field] == certificate["1322"][field]
    assert sorted(audit["1322"]["strict_radius_direct_checks"]) == certificate["1322"]["layers"][-1]["survivors"]

    frontier = prerequisite.frontier
    inputs = prerequisite.inputs
    eta = tuple(map(Fraction, frontier_report["strength_bracket"]))
    denominator = frontier_report["original_terminal_window_denominator"]
    window = tuple(Fraction(n, denominator) for n in frontier_report["original_terminal_window_numerators"])
    suffixes = sorted(
        word for word, row in frontier_report["physical_even_suffixes"].items()
        if row["score_minus_tail_e100"][1] >= 0
    )
    assert suffixes == [row["even_suffix"] for row in frontier_result["survivors"]]
    assert [word[:4] for word in suffixes] == ["1322", "2322"]
    edges = frontier.quotient(inputs[frontier.REPLAY / "ch39-folded-pell-native-language.py"])["TRANSITIONS"]

    def load():
        return prerequisite.matched, frontier, eta, window, suffixes, edges, frontier_report, inputs

    def preceding_contexts(first, second):
        assert residual_report["witness"]["ending"] == optimizer["PREPEND"] + first
        assert set(residual_report["layers"]) == {first, second}
        contexts = residual_report["layers"][first][-1]["survivors_at_this_or_greater_depth"]
        assert contexts == residual_result["residual_pairs"][1]["necessary_contexts_at_greater_depth"]
        assert len(contexts) == 18 and residual_report["remaining_ratio_condition"]["minimum_depth"] == 84
        return contexts, residual_report["optimizer"]["tail_optimizer_ratio_e100"]

    # Bind the verified local inputs before invoking the original optimizer arithmetic.
    optimizer["load"] = load
    optimizer["preceding_contexts"] = preceding_contexts
    receipt = exact_stdout(optimizer["main"], expected, "optimizer")
    return receipt, SimpleNamespace(**optimizer)


def compare_visit_receipts(prepend, audit):
    labels = {
        None: "short",
        "exclude_by_P": "excluded_by_P",
        "exclude_by_Q": "excluded_by_Q",
        "outscore_P_threshold_open": "residual",
    }
    assert prepend["prepend_automaton"].keys() == audit["graphs"].keys()
    for orientation, contexts in prepend["prepend_automaton"].items():
        assert contexts.keys() == audit["graphs"][orientation].keys()
        for context, states in contexts.items():
            keys = [
                state["context"] + ":" + ",".join(map(str, state["cut_tags"]))
                for state in states
            ]
            assert len(keys) == len(set(keys))
            independent = audit["graphs"][orientation][context]
            assert independent["initial"] == keys[0]
            assert independent["states"] == {
                key: {
                    "kind": labels[state["cylinder"]],
                    "rooted": state["rooted_stop"],
                    "edges": {row: keys[i] for row, i in state["edges"].items()},
                }
                for key, state in zip(keys, states, strict=True)
            }

    bands = audit["cylinder_comparisons"]
    assert len(bands) == sum(len(rows) for rows in prepend["cylinder_bounds"].values()) == 18
    for context, rows in prepend["cylinder_bounds"].items():
        for word, row in rows.items():
            independent = bands[context + "/" + word]
            assert independent["classification"] == labels[prepend["labels"][context][word]]
            assert independent["shared_rows"] == row["shared_rows"]
            lo, hi = row["score_minus_admitted_times_1e107"]
            other_lo, other_hi = independent["score_gap_e107"]
            assert max(lo, other_lo) <= min(hi, other_hi)
    assert prepend["upgrade"]["finite_guide_cross_check_tail_gap_times_1e107"] == (
        audit["guide_to_guide_gap"]["score_gap_e107"]
    )


def compute_visits(manifest, archive, optimizer_receipt, optimizer):
    visit = manifest["visit_induction"]
    source = Path(visit["prepend_source"])
    audit_source = Path(visit["audit_source"])
    prepend = load_module(archive[source], HERE / source)
    audit = load_module(archive[audit_source], HERE / audit_source)
    evidence = audit["EVIDENCE"]

    def archived(original):
        return archive[Path("archive") / original.relative_to(evidence)]

    proposal = json.loads(archive[Path(visit["proposal_result"])])["conclusion"]
    approval = json.loads(archive[Path(visit["approval_result"])])["conclusion"]
    assert (proposal["verdict"], approval["verdict"]) == ("propose", "approve")
    assert approval["scope"]["audited_target"] == proposal["publication"]["work_target"]
    for path, names, native in (
        (source, (source.name, "proof.md", "prepend-receipt.json"), proposal),
        (audit_source, (audit_source.name, "audit.md", "audit-receipt.json"), approval),
    ):
        for name in names:
            artifact = path.with_name(name)
            pin = native["verification"]["artifacts"][name]
            assert Path(pin["path"]) == evidence / artifact.relative_to("archive")
            checked(archive[artifact], pin["sha256"], artifact)
            if native is proposal:
                checked(archive[artifact], approval["verification"]["original_sha256"][name], artifact)

    for path, digest in prepend["PINS"].items():
        checked(archived(path), digest, path)
    attempt = prepend["ATTEMPT"]
    status = json.loads(archived(attempt / "status.json"))
    stage = json.loads(archived(attempt / "result.json"))
    assert set(stage) == {"conclusion", "log_ref"}
    assert status["status"] == "COMPLETE" and status["stage"] == "thinking"
    assert status["carrier_exit"] == 0 and status["verdict"] == stage["conclusion"]["verdict"] == "propose"
    assert status["work_target"] == str(prepend["SEAT"])
    assert status["result_ref"] == str(attempt / "result.json")
    assert status["completion_sentinel_ref"] == str(attempt / "completion.sentinel")
    for path, digest in prepend["PINS"].items():
        if path.parent == prepend["SEAT"]:
            assert stage["conclusion"]["verification"]["artifacts"][path.name] == {
                "path": str(path), "sha256": digest,
            }
    assert optimizer_receipt == archived(prepend["SEAT"] / "optimizer-receipt.json")

    matched, _, eta, window, suffixes, edges, _, inputs = optimizer.load()
    for path, digest in audit["PINS"].items():
        data = inputs[path] if path.is_relative_to(audit["REPLAY"]) else archived(path)
        checked(data, digest, path)

    # Rebind the archived workers' input loaders to verified package data.
    # Their independent graph and interval calculations execute as archived.
    prior = json.loads(optimizer_receipt)
    prepend["inputs"] = lambda: prior
    prepend["run_path"] = {str(prepend["SEAT"] / "optimizer.py"): vars(optimizer)}.__getitem__
    audit["load_inputs"] = lambda: (edges, eta, window, suffixes[0], prior)
    audit["run_path"] = {str(audit["TIE"] / "matched.py"): vars(matched)}.__getitem__
    prepend_receipt = exact_stdout(prepend["main"], archive[source.with_name("prepend-receipt.json")], "prepend")
    audit_receipt = exact_stdout(audit["main"], archive[audit_source.with_name("audit-receipt.json")], "visit audit")
    compare_visit_receipts(json.loads(prepend_receipt), json.loads(audit_receipt))
    return {"prepend": prepend_receipt, "audit": audit_receipt}, prepend


def compute_depth_91(manifest, archive, experiments, optimizer, prepend, receipt):
    endpoint = manifest["depth_91_endpoint"]
    source = Path(endpoint["comparison_source"])
    audit_source = Path(endpoint["audit_source"])
    comparison = load_module(archive[source], HERE / source)
    audit = load_module(archive[audit_source], HERE / audit_source)
    evidence = audit["SOURCE"].parent
    theory = audit["REPLAY"]

    def original(path):
        return evidence / path.relative_to("archive")

    def original_bytes(path):
        if path.is_relative_to(theory):
            return experiments[REPOSITORY_REPLAY / path.relative_to(theory)]
        if path == localization:
            return (HERE.parents[1] / manifest["depth_113_to_153"]["localization_source"]).read_bytes()
        return archive[Path("archive") / path.relative_to(evidence)]

    def native_attempt(attempt, target, stage, verdict):
        result = json.loads(archive[attempt / "result.json"])
        status = json.loads(archive[attempt / "status.json"])
        assert set(result) == {"conclusion", "log_ref"}
        assert isinstance(result["log_ref"], str) and result["log_ref"]
        conclusion = result["conclusion"]
        assert status["status"] == "COMPLETE" and status["carrier_exit"] == 0
        assert status["stage"] == conclusion["stage"] == stage
        assert status["verdict"] == conclusion["verdict"] == verdict
        assert status["work_target"] == str(original(target))
        assert status["result_ref"] == str(original(attempt / "result.json"))
        assert status["completion_sentinel_ref"] == str(original(attempt / "completion.sentinel"))
        assert archive[attempt / "carrier.exit"] == b"0\n"
        assert archive[attempt / "completion.sentinel"] == b"complete\n"
        assert conclusion["issue"] == 8453
        return conclusion

    proposal_attempt = Path(endpoint["proposal_attempt"])
    review_attempt = Path(endpoint["review_attempt"])
    proposal = native_attempt(proposal_attempt, source.parent, "thinking", "propose")
    approval = native_attempt(review_attempt, audit_source.parent, "review", "approve")
    approved_proposal = approval["audited_original_native_attempt"]
    assert approved_proposal["path"] == str(original(proposal_attempt))
    for name in ("result.json", "status.json"):
        checked(archive[proposal_attempt / name], approved_proposal["source_sha256"][name], name)

    comparison_receipt = source.with_name("comparison-receipt.json")
    audit_receipt = audit_source.with_name("audit-receipt.json")
    for artifact, native in (
        (source, proposal),
        (comparison_receipt, proposal),
        (source.with_name("proof.md"), proposal),
        (audit_source, approval),
        (audit_receipt, approval),
    ):
        pin = native["verification"]["artifacts"][artifact.name]
        assert pin["path"] == str(original(artifact))
        checked(archive[artifact], pin["sha256"], artifact)
        if native is proposal:
            assert pin["sha256"] == approved_proposal["source_artifacts_sha256"][artifact.name]

    localization = None
    # Bind only the archived workers' I/O. Paths keep their original spelling
    # in the verification checks and in the emitted provenance fields.
    class EvidencePath(type(Path())):
        def read_bytes(self):
            return original_bytes(self)

        def read_text(self):
            return self.read_bytes().decode("utf-8")

    comparison["Path"] = EvidencePath
    for name in ("PINNED", "ATTEMPT"):
        comparison[name] = EvidencePath(comparison[name])
    comparison["PINS"] = {EvidencePath(path): digest for path, digest in comparison["PINS"].items()}
    comparison["run_path"] = {
        str(comparison["PINNED"] / "prepend_automaton.py"): prepend,
        str(prepend["SEAT"] / "optimizer.py"): vars(optimizer),
    }.__getitem__
    audit["Path"] = EvidencePath
    for name in ("NATIVE", "TARGET"):
        audit[name] = EvidencePath(audit[name])
    audit["run_path"] = {str(original(source)): comparison}.__getitem__

    def emit(record):
        print(json.dumps(record(), indent=2, sort_keys=True, allow_nan=False))

    compared = exact_stdout(lambda: emit(comparison["certificate"]), archive[comparison_receipt], "depth-91 comparison")
    audited = exact_stdout(lambda: emit(audit["audit"]), archive[audit_receipt], "depth-91 audit")
    report = json.loads(audited)
    residual = approval["residual"]
    assert report["strict_depth_counts"] == approval["findings"]["strict_depth_counts"]
    assert report["necessary_contexts"] == residual["necessary_contexts"]
    assert report["depth_113_boundary_ratio_checks"] == residual["depth_113_boundary_checks"]
    assert report["minimum_depth_113_ratio_separation"] == residual["minimum_depth_113_ratio_separation"]
    assert residual["audited_minimum_depth"] == max(report["strict_depths"]) + 2 == 114
    if receipt in ("depth-91", "depth-91-audit"):
        return {"depth-91": compared, "depth-91-audit": audited}[receipt]

    endpoint = manifest["depth_113_to_153"]
    proposal_source = Path(endpoint["proposal_source"])
    review_source = Path(endpoint["review_source"])
    dominance = load_module(archive[proposal_source], HERE / proposal_source)
    independent = load_module(archive[review_source], HERE / review_source)
    localization = independent["TIGHT"]
    proposal_attempt = Path(endpoint["proposal_attempt"])
    review_attempt = Path(endpoint["review_attempt"])
    proposal = native_attempt(proposal_attempt, proposal_source.parent, "thinking", "propose")
    approval = native_attempt(review_attempt, review_source.parent, "review", "approve")
    approved_proposal = approval["verification"]["original_native_stage"]
    assert approved_proposal["attempt"] == str(original(proposal_attempt))
    for name in ("result.json", "status.json", "carrier.exit", "completion.sentinel"):
        checked(archive[proposal_attempt / name], approved_proposal["receipt_sha256"][name], name)
    for worker_source, proof, expected, native in (
        (proposal_source, "proof.md", "dominance-receipt.json", proposal),
        (review_source, "REVIEW.md", "independent-receipt.json", approval),
    ):
        for name in (worker_source.name, proof, expected):
            artifact = worker_source.with_name(name)
            pin = native["verification"]["artifacts"][name]
            assert pin["path"] == str(original(artifact))
            checked(archive[artifact], pin["sha256"], artifact)

    for worker, path_names in (
        (dominance, ("ATTEMPT", "SEAT")),
        (independent, ("NATIVE", "ENTRY", "TARGET", "TIGHT", "ENDPOINT", "DFA")),
    ):
        for name in path_names:
            worker[name] = EvidencePath(worker[name])
        worker["PINS"] = {EvidencePath(path): digest for path, digest in worker["PINS"].items()}
    dominance["run_path"] = {str(original(source)): comparison}.__getitem__
    # The proposal refines the grid of its own instance of the matched kernel.
    # Run it after the depth-91 workers, which use the original grid.
    original_receipt = archive[proposal_source.with_name("dominance-receipt.json")]
    exact_stdout(lambda: emit(dominance["certificate"]), original_receipt, "through-153 proposal")
    independent_receipt = exact_stdout(
        lambda: emit(independent["audit"]),
        archive[review_source.with_name("independent-receipt.json")],
        "through-153 independent audit",
    )
    check_depth_113_overlap(report, json.loads(original_receipt), json.loads(independent_receipt), approval)
    if receipt in ("depth-261", "through-264"):
        return compute_depth_261(manifest, archive, experiments, dominance,
                                 json.loads(independent_receipt), receipt)
    return independent_receipt


def check_depth_113_overlap(entry, proposal, audit, approval):
    assert proposal["contexts_even"] == [item["even_before_S"] for item in entry["necessary_contexts"]]
    assert proposal["contexts_odd"] == [item["odd_before_exchanged_S"] for item in entry["necessary_contexts"]]
    assert proposal["range"]["terminal_ratio"] == audit["closed_physical_ratio"]
    original = entry["depth_113_boundary_ratio_checks"]
    visits = audit["layers"]["113"]
    assert len(original) == len(visits) == 6
    window_lo, window_hi = map(Fraction, audit["closed_physical_ratio"])
    grid = int(audit["grid"])
    for older, visit in zip(original, visits, strict=True):
        assert older["normalized_prepend"] == visit["prepend"]
        assert older["even_context_before_S"] == proposal["contexts_even"][("A", "B").index(visit["stem"])]
        if visit["stem"] == "B" or visit["prepend"] == "3":
            assert visit["score_difference"][1] < 0 and "stop" not in visit
            continue
        stop = visit["stop"]
        assert stop["tag"] == older["exchanged_literal_root_tag"] == 10
        old_lo, old_hi = (Fraction(n, 10**12) for n in older["both_literal_ratios_times_1e12"])
        lo, hi = (Fraction(n, grid) for n in stop["ratio"])
        if older["relative_to_closed_window"] == "above":
            assert window_hi < old_lo <= lo <= hi <= old_hi
        else:
            assert older["relative_to_closed_window"] == "below"
            assert old_lo <= lo <= hi <= old_hi < window_lo

    results = approval["results"]
    assert results["finite_depth_exclusion_inclusive"] == [113, 153]
    assert results["comparison_count"] == audit["comparisons"] == 239
    assert results["permanent_exclusions"] == audit["permanent_exclusions"] == 152
    assert results["ratio_disjoint_rooted_stops"] == audit["rooted_stops"] == 87
    assert results["ratio_disjoint_rooted_stops_at_depth_112"] == sum(
        "stop" in item for item in audit["layers"]["112"]
    ) == 2
    residual = results["residual"]
    assert residual["minimum_depth"] == audit["first_possible_depth"] == 154
    assert residual["necessary_even_suffixes"] == audit["even_suffixes"]
    assert residual["necessary_odd_suffixes"] == audit["odd_suffixes"]
    assert residual["accepting_cut_tags"] == audit["surviving_suffixes_required_cut_tags"]


def compute_depth_261(manifest, archive, experiments, dominance, through_153, receipt):
    entry = manifest["depth_261"]
    source = Path(entry["review_source"])
    attempt = Path(entry["review_attempt"])
    result = json.loads(archive[attempt / "result.json"])
    status = json.loads(archive[attempt / "status.json"])
    assert set(result) == {"conclusion", "log_ref"}
    assert isinstance(result["log_ref"], str) and result["log_ref"]
    approval = result["conclusion"]
    assert (approval["issue"], approval["stage"], approval["verdict"]) == (8453, "review", "approve")
    assert (status["status"], status["carrier_exit"], status["stage"], status["verdict"]) == (
        "COMPLETE", 0, "review", "approve",
    )
    assert Path(status["run_dir"]).parts[-2:] == attempt.parts[-2:]
    assert status["result_ref"] == str(Path(status["run_dir"]) / "result.json")
    assert status["completion_sentinel_ref"] == str(Path(status["run_dir"]) / "completion.sentinel")
    assert archive[attempt / "carrier.exit"] == b"0\n"
    assert archive[attempt / "completion.sentinel"] == b"complete\n"
    original_target = Path(status["work_target"])
    assert original_target.parts[-2:] == source.parent.parts[-2:]
    for name, pin in approval["independent_path"]["artifacts"].items():
        assert pin["path"] == str(original_target / name)
        checked(archive[source.with_name(name)], pin["sha256"], name)

    independent = load_module(archive[source], HERE / source)
    expected = archive[source.with_name("independent-boundary.json")]
    reviewed = json.loads(expected)
    glue = json.loads(archive[Path(entry["finite_inputs"])])
    pins = json.loads(archive[source.with_name("input-pins.json")])
    for name in glue["original_source_paths"].values():
        original_pin = {"path": str(original_target.parents[1] / name), "sha256": pins[name]}
        assert any(
            original_pin in (item["original_script"], item["original_receipt"])
            and item["rerun_exit"] == 0 and item["receipt_byte_identical"]
            for item in approval["original_replays"].values()
        )

    # The inherited replay supplies the already verified chart kernel and inputs.
    a, edges, eta, window, _, _, prior, _ = dominance["inputs"]()
    native_source = REPOSITORY_REPLAY / "ch39-folded-pell-native-language.py"
    native = load_module(experiments[native_source], native_source)
    assumptions = approval["hypotheses"]
    assert list(map(tuple, edges)) == list(native["TRANSITIONS"])
    assert tuple(assumptions["seed"]) == native["SEED"]
    assert native["SEED_COORDINATES"] == tuple(map(Fraction, ("4/5", "3/5", "3/5", "1")))
    assert assumptions["root_tag"] == 0
    assert assumptions["inlet_R_s_squared_t_h"] == ["3/4", "0", "0", "0"]
    assert through_153["squared_threshold"] == "196/25"
    assert assumptions["accepting_terminal_tags"] == {"even": 4, "odd": 10}
    assert set(assumptions["accepting_terminal_tags"].values()) == native["CENTER_SCORE_STATES"]
    assert list(map(str, eta)) == glue["eta"] == assumptions["eta_closed"] == through_153["closed_eta"]
    assert list(map(str, window)) == glue["terminal_ratio"] == assumptions["terminal_ratio_J_plus_closed"]
    assert glue["terminal_ratio"] == through_153["closed_physical_ratio"]
    assert through_153["first_possible_depth"] == 154
    eight = through_153["even_suffixes"]
    assert eight == assumptions["eight_even_suffixes"] and len(set(eight)) == 8
    assert through_153["odd_suffixes"] == assumptions["eight_odd_suffixes"]
    common = eight[0][3:]
    assert len(common) == 150 and all(word[3:] == common for word in eight)

    cut = load_module((HERE / "finite_cut.py").read_bytes(), HERE / "finite_cut.py")
    follow = independent["follow"]
    mirror = independent["MIRROR"]
    u, b, d = (cut[name] for name in ("U", "B", "D"))
    e6 = "13" + common
    e7 = b + u * 4 + e6
    routes = reviewed["validated_profile_routes"]
    pairs = independent["reachable_pairs"](edges)
    assert len(pairs) == 16
    prefix_tags = {}
    for parity, (orientation, target) in enumerate((("even", 4), ("odd", 10))):
        prefix_tags[orientation] = sorted(tag for tag, p in pairs if p == 1 - parity)
        p9_period, p9_ending = (d.translate(mirror), e7.translate(mirror)) if parity else (d, e7)
        assert (routes["P9"][orientation]["period"], routes["P9"][orientation]["ending"]) == (p9_period, p9_ending)
        for profile_routes in routes.values():
            route = profile_routes[orientation]
            connector, period, ending = (route[name] for name in ("root_connector", "period", "ending"))
            tag = route["cut_tag"]
            assert follow(edges, connector) == tag
            assert period and len(period) % 2 == 0 and (len(connector) + len(ending)) % 2 == parity
            assert follow(edges, period, tag) == tag and follow(edges, ending, tag) == route["terminal_tag"] == target

    # R569 uses the same kernel on its original grid, with three path passes.
    arithmetic = a.Interval.__init__.__globals__
    saved_grid, saved_class_grid, saved_passes = a.GRID, arithmetic["GRID"], a.PASSES
    try:
        a.GRID = arithmetic["GRID"] = cut["GRID"]
        a.PASSES = cut["PASSES"]
        comparison = cut["Comparison"](a, prior, edges, eta, window, e7, follow)
        suffixes, permanent, roots = cut["replay_cover"](comparison, eight, glue["r569_layers_sha256"])
    finally:
        a.GRID, arithmetic["GRID"], a.PASSES = saved_grid, saved_class_grid, saved_passes

    residual = approval["residual"]
    assert residual["minimum_depth"] == cut["LAST_DEPTH"] + 4 == 261
    assert suffixes == residual["even_literal_suffixes"] == [head + u * 3 + d * 2 + e7 for head in ("131", "231")]
    assert all(len(word) == residual["necessary_suffix_length"] == 257 for word in suffixes)
    reflected = [word.translate(mirror) for word in suffixes]
    assert reflected == residual["odd_literal_suffixes"]
    assert prefix_tags == residual["older_prefix_tags_by_total_depth_parity"]
    for endings, orientation, target in ((suffixes, "even", 4), (reflected, "odd", 10)):
        assert all(follow(edges, word, tag) == target for word in endings for tag in prefix_tags[orientation])
    cut_tails = (d * 2 + e7, d + e7, e7, e6, "")
    assert [len(word) for word in cut_tails] == residual["cut_lengths_before_terminal"] == [236, 210, 184, 152, 0]
    assert all(word.endswith(tail) for word in suffixes for tail in cut_tails)
    report = cut["replay_boundary"](independent, glue, edges, suffixes, routes, pairs, prefix_tags, permanent, roots)
    verified = exact_stdout(
        lambda: print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False)),
        expected, "R572 independent depth-261 boundary",
    )
    if receipt == "depth-261":
        return verified

    rooted_inputs = json.loads(archive[Path(manifest["through_264_inputs"])])
    report = cut["replay_rooted_cut"](a, native, report, rooted_inputs)
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_rooted_scope(scope, report):
    for field, computed in (
        ("seed", "root_seed"), ("root_chart", "root_chart"), ("root_tag", "root_tag"),
        ("squared_threshold", "squared_threshold"), ("eta_closed", "eta_closed"),
        ("retention_c_closed", "retention_c_closed"), ("J_plus_closed", "J_plus_closed"),
        ("R571_narrow_ratio_closed", "R571_narrow_ratio_closed"),
        ("normalized_endings", "necessary_even_suffixes"),
    ):
        assert scope[field] == report[computed], field


def check_rooted_receipt(receipt, report, depths):
    """Compare the computed partition with either historical receipt format."""
    check_rooted_scope(receipt.get("scope", receipt), report)
    expected = receipt.get("groups", receipt.get("boundary"))
    observed = [group for group in report["groups"] if group["depth"] in depths]
    assert len(observed) == len(expected) == 4
    for old, new in zip(expected, observed, strict=True):
        head = old.get("normalized_ending_head", old.get("normalized_head"))
        assert (old["depth"], head) == (new["depth"], new["ending_head"])
        if "physical_ending" in old:
            assert old["physical_ending"] == new["physical_ending"]

        sides, tags = {"below": 0, "above": 0}, {}
        routes = 0
        for row in new["classes"]:
            routes += row["routes"]
            for side, count in row["ratio_side_counts"].items():
                sides[side] += count
            for tag, count in row["prefix_tag_counts"].items():
                tags[str(tag)] = tags.get(str(tag), 0) + count
        if "classes" in old:
            assert old["terminal_tag"] == new["terminal_tag"]
            for a, b in zip(old["classes"], new["classes"], strict=True):
                assert all(a[key] == b[key] for key in ("routes", "row_3_count"))
                assert b["ratio_side_counts"] == {a["ratio_side"]: a["routes"]}
                assert a["prefix_tag_counts"] == {str(tag): n for tag, n in b["prefix_tag_counts"].items()}
            continue

        assert all(old[key] == 0 for key in ("J_plus_intersections", "R571_window_intersections", "weak_hits"))
        assert old["routes"] == routes
        side_counts = old.get("ratio_side_counts", old.get("side_counts"))
        if side_counts is None:
            side_counts = {side: record["routes"] for side, record in old["sides"].items()}
        assert side_counts == sides
        assert old.get("prefix_tag_counts", old.get("cut_tag_counts", old.get("prefix_tags"))) == tags
        tag_counts = old.get("terminal_tag_counts", old.get("accepted_terminal_tag_counts", old.get("terminal_tags")))
        if tag_counts is None:
            tag_counts = {str(old["terminal_tag"]): routes}
        assert tag_counts == {str(new["terminal_tag"]): routes}


def refine_rooted_prefix(binary, eta, length, k, ending, windows, threshold):
    grid = 2**58
    a, b = map(Fraction, eta)

    def floor(value):
        return value * grid // 1

    def ceil(value):
        return -floor(-value)

    left, right = windows[0]
    arguments = (
        floor(1-b), ceil(1-a), floor(a/(2-a)), ceil(b/(2-b)),
        floor(left), ceil(right), floor(threshold), length, k, ending,
    )
    data = " ".join(map(str, arguments)) + "\n"
    output = run([binary], input=data, stdout=PIPE, text=True, check=True).stdout
    blocks = []
    for side, line in zip(("below", "above"), output.splitlines(), strict=True):
        edge, score, routes, count = map(int, line.split())
        if routes:
            ratio = Fraction(edge, grid)
            gaps = tuple(a - ratio if side == "below" else ratio - b for a, b in windows)
            upper = Fraction(score, grid)
            assert min(gaps) > 0 and upper < threshold and 0 < count <= routes
            blocks.append((side, gaps, upper, routes, count))
    return blocks


def read_rooted_pin(pin):
    return json.loads(read_rooted_bytes(pin))


def read_rooted_bytes(pin):
    name = pin["path"]
    return checked((HERE / name).read_bytes(), pin["sha256"], name)


def rooted_sources(manifest):
    def source(name):
        path = HERE.parents[1] / name
        key = str(REPOSITORY_REPLAY / name)
        return load_module(checked(path.read_bytes(), manifest["experiments"]["sha256"][key], key), path)

    chart = SimpleNamespace(**source("ch39-folded-pell-native-phase/tie-124/matched.py"))
    native = source("ch39-folded-pell-native-language.py")
    cut = load_module((HERE / "finite_cut.py").read_bytes(), HERE / "finite_cut.py")
    return chart, native, cut


def compute_through_272(manifest):
    """Replay the increment from the frozen #3835 receipt and extracted sources."""
    inputs = json.loads((HERE / "through-272-inputs.json").read_bytes())
    prior = read_rooted_pin(inputs["prior"])
    gluing = read_rooted_pin(inputs["narrow_window"])
    assert prior["first_possible_nonempty_depth_at_crossing"] == 265
    narrow = gluing["curvature_anchor"]["terminal_ratio_window"]
    assert gluing["eta"] == prior["eta_closed"] and gluing["terminal_ratio"] == prior["J_plus_closed"]
    assert gluing["residual_even_suffixes"] == prior["necessary_even_suffixes"]
    source_receipts = []
    for pair, first in zip(inputs["depth_pairs"], range(265, 272, 2), strict=True):
        assert pair["depths"] == [first, first + 1]
        for provenance in ("original", "independent"):
            source_receipts.append((read_rooted_pin(pair[provenance]), pair["depths"]))

    chart, native, cut = rooted_sources(manifest)
    with TemporaryDirectory(prefix="pell-rooted-") as build:
        binary = Path(build) / "rooted-refine"
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             HERE / "rooted_refine.cpp", "-o", binary], check=True)

        def refine(length, k, ending, windows, threshold):
            return refine_rooted_prefix(binary, prior["eta_closed"], length, k, ending, windows, threshold)

        report = cut["replay_rooted_extension"](chart, native, prior, narrow, 272, refine, {272: (16, 64)})
    for historical, depths in source_receipts:
        check_rooted_receipt(historical, report, depths)
    report["prior_candidate"] = inputs["candidate"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_through_276_pair(original, independent, report, depths):
    # Reuse the original receipt comparison. The two independent audits
    # record the same class counts under slightly different field names.
    check_rooted_receipt(original, report, depths)
    assert original["scope_depths"] == depths
    assert original["report_grid"] == independent["report_grid"]
    scope = independent["scope"]
    assert all(scope[key] == original[key] for key in scope)
    threshold = Fraction(report["squared_threshold"]) * original["report_grid"]
    groups = [group for group in report["groups"] if group["depth"] in depths]
    for published, audited, computed in zip(original["groups"], independent["groups"], groups, strict=True):
        assert audited["depth"] == computed["depth"]
        ending = audited.get("physical_ending", audited.get("ending"))
        assert ending == computed["physical_ending"]
        if "native_frames" in audited:
            frames = audited["native_frames"]
            assert frames["correct_tag"] == computed["terminal_tag"]
            assert frames["frames_per_subset"] == 96
            assert frames["positive_matching_frames_per_subset"] == frames["negative_matching_frames_per_subset"] == 4
        else:
            frames = audited["parity_and_reader"]
            assert frames["phase_correct_tag"] == computed["terminal_tag"]
            assert frames["terminal_frames"] == 96 and frames["reader_sign_counts"] == {"-1": 4, "0": 88, "1": 4}
        assert frames["terminal_frame_subsets"] == 1
        for old, audit, new in zip(published["classes"], audited["classes"], computed["classes"], strict=True):
            assert audit.get("row_3_count", audit.get("k")) == new["row_3_count"]
            assert audit["routes"] == new["routes"]
            assert new["ratio_side_counts"] == {audit["ratio_side"]: audit["routes"]}
            assert old["prefix_tag_counts"] == audit["prefix_tag_counts"]
            for field in ("J_plus_gap_lower", "R571_window_gap_lower"):
                assert 0 < int(old[field]) <= int(audit[field])
            assert int(audit["H_upper"]) <= int(old["H_upper"]) < threshold


def compute_through_276(manifest):
    """Replay depths 273–276 from the portable through-272 checkpoint."""
    inputs = json.loads((HERE / "through-276-inputs.json").read_bytes())
    prior = read_rooted_pin(inputs["prior"])
    assert prior["first_possible_nonempty_depth_at_crossing"] == 273
    pinned_pairs = []
    for pair, first in zip(inputs["depth_pairs"], (273, 275), strict=True):
        assert pair["depths"] == [first, first + 1]
        pinned_pairs.append((read_rooted_pin(pair["original"]), read_rooted_pin(pair["independent"]), pair["depths"]))

    chart, native, cut = rooted_sources(manifest)
    report = cut["replay_rooted_extension"](
        chart, native, prior, prior["R571_narrow_ratio_closed"], 276, None, {275: (12, 32)}
    )
    for original, independent, depths in pinned_pairs:
        check_through_276_pair(original, independent, report, depths)
    report["prior_tree"] = inputs["prior_tree"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_through_278_receipts(original, independent, report):
    """Compare the joint certificate and the per-ending audit with the replay."""
    scope = independent["scope"]
    check_rooted_scope(scope, report)
    assert all(original[key] == value for key, value in scope.items())
    assert scope["suffix_length"] == 257
    assert original["scope_depths"] == independent["depths"] == [277, 278]
    assert original["issue"] == independent["issue"] == report["issue"]
    assert original["conditional_next_possible_nonempty_depth"] == (
        independent["conditional_next_possible_nonempty_depth"]
    ) == report["first_possible_nonempty_depth_at_crossing"]
    historical_grid = original["report_grid"]
    assert historical_grid == independent["report_grid"]
    computed_grid = report["report_grid"]
    threshold = Fraction(report["squared_threshold"])
    summary = {}
    for depth, published in zip(original["scope_depths"], original["groups"], strict=True):
        assert published["depth"] == depth
        key = str(depth)
        groups = [group for group in report["groups"] if group["depth"] == depth]
        assert [group["physical_ending"] for group in groups] == published["physical_endings"]
        rows = independent["ending_evidence"][key]
        audit_rows = {(row["ending_head"], row["prefix_row_3_count"]): row for row in rows}
        assert len(audit_rows) == len(rows) == 2 * len(published["classes"])
        original_total = original["depth_totals"][key]
        audit_total = independent["depth_totals"][key]
        sides = Counter()
        classes = []
        for group, frames, audit_frames in zip(
            groups, published["native_frame_checks_per_ending"], audit_total["parity_and_frames"],
            strict=True,
        ):
            assert frames["correct_tag"] == audit_frames["correct_tag"] == group["terminal_tag"]
            assert frames["opposite_tag"] == audit_frames["opposite_tag"] == (9 if depth % 2 else 14)
            assert frames["terminal_frame_subsets"] == audit_frames["correct_terminal_subsets"] == 1
            assert frames["frames_per_subset"] == audit_frames["frames_per_correct_subset"] == 96
            assert frames["signed_linear_forms"] == audit_frames["signed_bell_forms"]
            assert frames["positive_matching_frames_per_subset"] == (
                frames["negative_matching_frames_per_subset"]
            ) == audit_frames["matching_frames_per_sign"] == 4
            for claim, computed in zip(published["classes"], group["classes"], strict=True):
                k = computed["row_3_count"]
                audit = audit_rows[group["physical_ending"][:3], k]
                assert k == claim["row_3_count"]
                routes = computed["routes"]
                assert routes == audit["routes"] == claim["routes_per_ending"]
                assert 2 * routes == claim["routes"]
                assert computed["ratio_side_counts"] == {audit["side"]: routes}
                assert audit["side"] == claim["ratio_side"]
                tags = {str(tag): count for tag, count in computed["prefix_tag_counts"].items()}
                assert tags == audit["prefix_tags_and_counts"] == claim["prefix_tag_counts_per_ending"]
                published_score = Fraction(int(claim["H_upper"]), historical_grid)
                assert Fraction(audit["H_upper_at_1e18"], historical_grid) <= published_score < threshold
                assert Fraction(computed["H_upper"], computed_grid) <= published_score
                for window, bound in (
                    ("J_plus_closed", "J_plus_gap_lower"),
                    ("R571_narrow_ratio_closed", "R571_window_gap_lower"),
                ):
                    published_gap = Fraction(int(claim[bound]), historical_grid)
                    assert 0 < published_gap <= Fraction(audit["window_gap_lower_at_1e18"][window], historical_grid)
                    assert published_gap <= Fraction(computed[bound], computed_grid)
                sides.update(computed["ratio_side_counts"])
                classes.append(computed)

        routes = sum(sides.values())
        assert original_total["classes"] == audit_total["published_joint_classes"] == len(published["classes"])
        assert audit_total["physical_ending_classes"] == len(classes)
        assert dict(sides) == original_total["ratio_side_counts"] == audit_total["ratio_side_counts"]
        assert routes == original_total["routes"] == audit_total["routes"]
        assert original_total["strictly_below_threshold"] == audit_total["strictly_below_threshold"] == routes
        assert original_total["weak_hits"] == audit_total["weak_hits"] == 0
        assert original_total["J_plus_intersections"] == audit_total["window_intersections"]["J_plus_closed"] == 0
        assert original_total["R571_window_intersections"] == (
            audit_total["window_intersections"]["R571_narrow_ratio_closed"]
        ) == 0
        summary[key] = {
            "routes": routes, "classes": len(classes), "ratio_side_counts": dict(sides),
            "terminal_tag": original_total["terminal_tag"],
            "J_plus_gap_lower": min(row["J_plus_gap_lower"] for row in classes),
            "R571_window_gap_lower": min(row["R571_window_gap_lower"] for row in classes),
            "H_upper": max(row["H_upper"] for row in classes), "weak_hits": 0,
        }
        assert {group["terminal_tag"] for group in groups} == {summary[key]["terminal_tag"]}
    assert sum(total["routes"] for total in summary.values()) == (
        independent["total_chronological_row_words"]
    ) == report["additional_checked_words"]
    report["depth_totals"] = summary


def compute_through_278(manifest):
    """Replay depths 277–278 from the portable through-276 checkpoint."""
    inputs = json.loads((HERE / "through-278-inputs.json").read_bytes())
    prior = read_rooted_pin(inputs["prior"])
    assert prior["first_possible_nonempty_depth_at_crossing"] == 277
    original = read_rooted_pin(inputs["original"])
    independent = read_rooted_pin(inputs["independent"])

    chart, native, cut = rooted_sources(manifest)
    report = cut["replay_rooted_extension"](
        chart, native, prior, prior["R571_narrow_ratio_closed"], 278, None, {278: (12, 4)}
    )
    check_through_278_receipts(original, independent, report)
    report["prior_tree"] = inputs["prior_tree"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_through_280_receipts(original, independent, report, native):
    """Match the two archived partitions to the computed per-ending classes."""
    check_rooted_scope(original, report)
    depths = [279, 280]
    assert report["issue"] == original["issue"] == independent["issue"] == 8453
    assert original["scope_depths"] == independent["depths"] == depths
    assert original["suffix_length"] == 257 and independent["original_comparison_classes_recomputed"] == 47
    assert original["model"]["reader"] == "ZZ+ZX+XZ-XX"
    assert original["model"]["row_alphabet"] == ["1", "2", "3"]
    assert original["empty_word_absolute_score"] == (
        independent["empty_and_full_retention_matched_absolute_score"]
    ) == "14/5"
    assert original["conditional_next_possible_nonempty_depth"] == (
        report["first_possible_nonempty_depth_at_crossing"]
    ) == 281
    windows = ["J_plus_closed", "R571_narrow_ratio_closed"]
    assert independent["windows"] == [report[window] for window in windows]
    assert original["squared_threshold"] == independent["squared_threshold"] == "196/25"
    threshold = Fraction(report["squared_threshold"])
    old_grid, grid = original["report_grid"], report["report_grid"]
    bands = independent["closed_band_and_endpoints"]
    eta = report["eta_closed"]
    assert set(bands) == {"closed_band", "eta_lower_endpoint", "eta_upper_endpoint"}
    assert bands["closed_band"]["eta_closed"] == eta
    assert bands["closed_band"]["retention_closed"] == report["retention_c_closed"]
    for name, strength in zip(("eta_lower_endpoint", "eta_upper_endpoint"), eta, strict=True):
        assert bands[name]["eta_closed"] == [strength, strength]
        assert list(map(Fraction, bands[name]["retention_closed"])) == [1 - Fraction(strength)] * 2

    summary = {}
    for depth, joint in zip(depths, original["groups"], strict=True):
        key = str(depth)
        length = depth - original["suffix_length"]
        assert (joint["depth"], joint["prefix_length"]) == (depth, length)
        groups = [group for group in report["groups"] if group["depth"] == depth]
        endings = [group["physical_ending"] for group in groups]
        assert endings == joint["physical_endings"] == independent["physical_endings"][key]
        assert len(endings) == len(set(endings)) == 2
        heads = {ending[:3] for ending in endings}
        opposite_endings = report["necessary_even_suffixes" if depth % 2 else "necessary_odd_suffixes"]
        audit_native = independent["native"][key]
        assert audit_native["prefix_tags"] == joint["reachable_prefix_tags"]
        sides, classes = Counter(), []
        for group, archived_frames, audited_frames, opposite_ending in zip(
            groups, joint["native_frame_checks_per_ending"], audit_native["endings"], opposite_endings,
            strict=True
        ):
            physical = group["physical_ending"]
            head = physical[:3]
            opposite = 9 if depth % 2 else 14
            assert head == audited_frames["head"]
            assert archived_frames["correct_tag"] == audited_frames["terminal_tag"] == group["terminal_tag"]
            assert archived_frames["opposite_tag"] == audited_frames["opposite_phase_tag"] == opposite
            prefix_tags = {tag for row in group["classes"] for tag in row["prefix_tag_counts"]}
            assert sorted(prefix_tags) == audit_native["prefix_tags"]
            assert {native["follow"](opposite_ending, tag) for tag in prefix_tags} == {opposite}
            assert archived_frames["terminal_frame_subsets"] == 1
            assert archived_frames["frames_per_subset"] == audited_frames["frames"] == 96
            assert archived_frames["signed_linear_forms"] == audited_frames["signed_linear_forms"]
            for sign in ("positive", "negative"):
                assert archived_frames[f"{sign}_matching_frames_per_subset"] == audited_frames[f"{sign}_matching"] == 4

            for archived, row in zip(joint["classes"], group["classes"], strict=True):
                k, routes = row["row_3_count"], row["routes"]
                side = "above" if k <= 7 else "below"
                assert k == archived["row_3_count"]
                assert routes == archived["routes_per_ending"] and 2 * routes == archived["routes"]
                assert row["ratio_side_counts"] == {side: routes} and archived["ratio_side"] == side
                assert {str(tag): n for tag, n in row["prefix_tag_counts"].items()} == (
                    archived["prefix_tag_counts_per_ending"]
                )
                archived_score = Fraction(int(archived["H_upper"]), old_grid)
                archived_gaps = [Fraction(int(archived[field]), old_grid)
                                 for field in ("J_plus_gap_lower", "R571_window_gap_lower")]
                assert Fraction(row["H_upper"], grid) <= archived_score < threshold
                assert 0 < archived_gaps[0] <= Fraction(row["J_plus_gap_lower"], grid)
                assert 0 < archived_gaps[1] <= Fraction(row["R571_window_gap_lower"], grid)
                sides.update(row["ratio_side_counts"])
                classes.append(row)

        routes = sum(sides.values())
        total = original["depth_totals"][key]
        assert routes == total["routes"] == total["strictly_below_threshold"] == 2 * 3**length
        assert dict(sides) == total["ratio_side_counts"]
        assert total["classes"] == length + 1
        assert {group["terminal_tag"] for group in groups} == {total["terminal_tag"]}
        assert all(total[field] == 0 for field in (
            "J_plus_intersections", "R571_window_intersections", "weak_hits", "unclassified_routes"
        ))
        expected = {}
        for head in heads:
            for k in range(length + 1):
                if k < length:
                    count = comb(length - 1, k) * 2**(length - 1 - k)
                    expected[head, k, "1"] = expected[head, k, "2"] = count
                if k > 0:
                    expected[head, k, "3"] = comb(length - 1, k - 1) * 2**(length - k)
        for band in bands.values():
            audit_total = band["totals"][key]
            assert audit_total["routes"] == routes and audit_total["ratio_side_counts"] == dict(sides)
            assert audit_total["classes"] == length + 1 and audit_total["weak_hits"] == 0
            subclasses = band["subclasses"][key]
            subclass_counts = {}
            for audit in subclasses:
                k, last = audit["prefix_centers"], audit["prefix_last_row"]
                head = audit["ending_head"]
                subclass = (head, k, last)
                assert subclass in expected and subclass not in subclass_counts
                archived = joint["classes"][k]
                assert k == archived["row_3_count"]
                assert Fraction(audit["score_squared_upper"]) <= Fraction(int(archived["H_upper"]), old_grid)
                for gap, field in zip(audit["window_gap_lower"],
                                      ("J_plus_gap_lower", "R571_window_gap_lower"), strict=True):
                    assert Fraction(gap) >= Fraction(int(archived[field]), old_grid) > 0
                subclass_counts[subclass] = audit["routes"]
            assert subclass_counts == expected
            assert len(subclasses) == audit_total["ending_and_last_row_subclasses"] == len(expected)

        summary[key] = {
            "routes": routes, "classes": len(classes), "ratio_side_counts": dict(sides),
            "terminal_tag": total["terminal_tag"], "weak_hits": 0,
            "J_plus_gap_lower": min(row["J_plus_gap_lower"] for row in classes),
            "R571_window_gap_lower": min(row["R571_window_gap_lower"] for row in classes),
            "H_upper": max(row["H_upper"] for row in classes),
        }
    assert sum(row["routes"] for row in summary.values()) == report["additional_checked_words"]
    report["depth_totals"] = summary


def compute_through_280(manifest):
    """Replay depths 279–280 from the portable through-278 checkpoint."""
    inputs = json.loads((HERE / "through-280-inputs.json").read_bytes())
    prior, original, independent = (read_rooted_pin(inputs[key]) for key in ("prior", "original", "independent"))
    assert prior["first_possible_nonempty_depth_at_crossing"] == 279
    chart, native, cut = rooted_sources(manifest)
    report = cut["replay_rooted_extension"](
        chart, native, prior, prior["R571_narrow_ratio_closed"], 280, None, {}
    )
    check_through_280_receipts(original, independent, report, native)
    report["prior_tree"] = inputs["prior_tree"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_through_282_receipts(original, independent, report, native):
    """Check the joint and last-row partitions against the portable cover."""
    model = independent["model"]
    check_rooted_scope(original, report)
    check_rooted_scope(model, report)
    assert report["issue"] == original["issue"] == independent["issue"] == 8453
    assert original["scope_depths"] == independent["scope_depths"] == [281, 282]
    assert original["unresolved_classes"] == independent["unresolved_classes"] == []
    assert original["suffix_length"] == model["suffix_length"] == 257
    assert original["pinned_native_gate_commit"] == model["pinned_native_gate_commit"]
    assert all(model[key] == value for key, value in original["model"].items())
    assert model["reader"] == "ZZ+ZX+XZ-XX" and model["row_alphabet"] == list("123")
    assert model["row_step"] == "Pinch, then square and normalize by the trace."
    assert model["shared_retention"] == "One c=1-eta is used for the whole chronological word."
    assert original["conditional_next_possible_nonempty_depth"] == (
        report["first_possible_nonempty_depth_at_crossing"]
    ) == 283
    assert original["empty_word_absolute_score"] == original["full_retention_absolute_score"] == (
        independent["score_normalization"]["root_absolute_score"]
    ) == "14/5"

    grid = report["report_grid"]
    archived_grid = original["report_grid"]
    assert archived_grid == 10**18
    threshold = Fraction(report["squared_threshold"])
    gap_fields = ("J_plus_gap_lower", "R571_window_gap_lower")
    windows = [tuple(map(Fraction, report[field])) for field in ("J_plus_closed", "R571_narrow_ratio_closed")]
    summary = {}
    for depth, joint in zip(original["scope_depths"], original["groups"], strict=True):
        key = str(depth)
        length = depth - original["suffix_length"]
        assert (joint["depth"], joint["prefix_length"]) == (depth, length)
        groups = [group for group in report["groups"] if group["depth"] == depth]
        endings = [group["physical_ending"] for group in groups]
        assert len(endings) == len(set(endings)) == 2
        assert endings == joint["physical_endings"] == independent["physical_endings"][key]
        opposite_endings = report["necessary_even_suffixes" if depth % 2 else "necessary_odd_suffixes"]
        parity = independent["native_parity"][key]
        assert parity["prefix_tags"] == joint["reachable_prefix_tags"]
        sides, classes = Counter(), []
        expected_subclasses = {}
        for group, archived_frames, audited_frames, opposite_ending in zip(
            groups, joint["native_frame_checks_per_ending"], parity["endings"], opposite_endings, strict=True
        ):
            head = group["physical_ending"][:3]
            assert head == audited_frames["head"]
            terminal = group["terminal_tag"]
            opposite = 9 if depth % 2 else 14
            assert terminal == archived_frames["correct_tag"] == audited_frames["correct_tag"]
            assert opposite == archived_frames["opposite_tag"] == audited_frames["opposite_tag"]
            tags = {tag for row in group["classes"] for tag in row["prefix_tag_counts"]}
            assert sorted(tags) == parity["prefix_tags"]
            assert {native["follow"](opposite_ending, tag) for tag in tags} == {opposite}
            assert archived_frames["terminal_frame_subsets"] == 1
            assert archived_frames["frames_per_subset"] == audited_frames["frames"] == 96
            assert archived_frames["signed_linear_forms"] == audited_frames["signed_linear_forms"]
            assert [
                archived_frames[f"{sign}_matching_frames_per_subset"] for sign in ("positive", "negative")
            ] == audited_frames["full_retention_matching_counts"] == [4, 4]
            if joint["refinement_last_rows"] is not None:
                assert group["physical_ending"].endswith(joint["refinement_last_rows"])

            for archived, row in zip(joint["classes"], group["classes"], strict=True):
                k, routes = row["row_3_count"], row["routes"]
                side = "above" if k <= 8 else "below"
                assert k == archived["row_3_count"]
                assert routes == archived["routes_per_ending"] and 2 * routes == archived["routes"]
                assert row["ratio_side_counts"] == {side: routes} and archived["ratio_side"] == side
                assert {str(tag): count for tag, count in row["prefix_tag_counts"].items()} == (
                    archived["prefix_tag_counts_per_ending"]
                )
                assert Fraction(row["H_upper"], grid) <= Fraction(int(archived["H_upper"]), archived_grid) < threshold
                for field in gap_fields:
                    assert 0 < Fraction(int(archived[field]), archived_grid) <= Fraction(row[field], grid)
                sides.update(row["ratio_side_counts"])
                classes.append(row)
                if k < length:
                    count = comb(length - 1, k) * 2**(length - 1 - k)
                    expected_subclasses[head, k, "1"] = expected_subclasses[head, k, "2"] = count
                if k:
                    expected_subclasses[head, k, "3"] = comb(length - 1, k - 1) * 2**(length - k)

        routes = sum(sides.values())
        total = original["depth_totals"][key]
        audit_total = independent["depth_totals"][key]
        assert routes == total["routes"] == total["strictly_below_threshold"] == audit_total["routes"] == 2 * 3**length
        assert dict(sides) == total["ratio_side_counts"] == audit_total["ratio_side_counts"]
        assert total["classes"] == audit_total["classes"] == length + 1
        assert {group["terminal_tag"] for group in groups} == {total["terminal_tag"]}
        assert all(total[field] == 0 for field in (
            "J_plus_intersections", "R571_window_intersections", "weak_hits", "unclassified_routes"
        ))
        assert audit_total["weak_hits"] == audit_total["unclassified_routes"] == 0

        subclass_counts, audit_sides = {}, Counter()
        for audit in independent["subclasses"][key]:
            head, k, last = (audit[field] for field in ("ending_head", "row_3_count", "prefix_last_row"))
            subclass = (head, k, last)
            assert subclass in expected_subclasses and subclass not in subclass_counts
            lo, hi = map(Fraction, audit["terminal_R_P_t_h"][0])
            side = "above" if k <= 8 else "below"
            archived = joint["classes"][k]
            assert Fraction(audit["H_upper"]) <= Fraction(audit_total["score_squared_upper_grid_1e18"], archived_grid)
            assert Fraction(audit["H_upper"]) <= Fraction(int(archived["H_upper"]), archived_grid) < threshold
            for field, (left, right) in zip(gap_fields, windows, strict=True):
                gap = lo - right if side == "above" else left - hi
                assert gap == Fraction(audit[field]) >= Fraction(int(archived[field]), archived_grid) > 0
            subclass_counts[subclass] = audit["routes"]
            audit_sides[side] += audit["routes"]
        assert subclass_counts == expected_subclasses and audit_sides == sides
        assert len(subclass_counts) == audit_total["ending_and_last_row_subclasses"]
        summary[key] = {
            "routes": routes, "classes": total["classes"], "ratio_side_counts": dict(sides),
            "ending_and_count_classes": len(classes), "independent_subclasses": len(subclass_counts),
            "terminal_tag": total["terminal_tag"], "weak_hits": 0,
            **{field: min(row[field] for row in classes) for field in gap_fields},
            "H_upper": max(row["H_upper"] for row in classes),
        }
    assert sum(row["routes"] for row in summary.values()) == report["additional_checked_words"]
    report["depth_totals"] = summary


def compute_through_282(manifest):
    """Replay depths 281–282 from the portable through-280 checkpoint."""
    inputs = json.loads((HERE / "through-282-inputs.json").read_bytes())
    prior, original, independent = (read_rooted_pin(inputs[key]) for key in ("prior", "original", "independent"))
    for key in ("original_source", "independent_source"):
        read_rooted_bytes(inputs[key])
    assert prior["first_possible_nonempty_depth_at_crossing"] == 281
    refinement = original["refinement"]
    assert refinement == {"bins": 4, "passes": 2, "tail_length": 12}
    chart, native, cut = rooted_sources(manifest)
    report = cut["replay_rooted_extension"](
        chart, native, prior, prior["R571_narrow_ratio_closed"], 282, None,
        {281: (refinement["tail_length"], refinement["bins"])},
    )
    check_through_282_receipts(original, independent, report, native)
    report["prior_tree"] = inputs["prior_tree"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    report["model"] = original["model"]
    report["empty_word_absolute_score"] = original["empty_word_absolute_score"]
    report["terminal_ratio_refinement"] = {"depth": 281, **refinement}
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def check_through_284_receipts(original, independent, report, native):
    """Bind both archived partitions to the same rooted model and exact cut."""
    model = independent["verified_scope"]
    check_rooted_scope(original, report)
    check_rooted_scope(model, report)
    assert report["issue"] == original["issue"] == independent["issue"] == 8453
    assert original["scope_depths"] == [283, 284]
    assert original["unresolved_classes"] == independent["unresolved_classes"] == []
    assert all(model[key] == value for key, value in original["model"].items())
    assert original["suffix_length"] == model["suffix_length"] == 257
    assert model["reader"] == "ZZ+ZX+XZ-XX" and model["row_alphabet"] == list("123")
    assert model["row_step"] == "Pinch, then square and normalize by the trace."
    assert model["shared_retention"] == "One c=1-eta is used for the whole chronological word."
    assert original["conditional_next_possible_nonempty_depth"] == (
        report["first_possible_nonempty_depth_at_crossing"]
    ) == 285
    normalization = independent["score_normalization"]
    assert Fraction(normalization["seed_signed_numerator"], normalization["seed_trace"]) == Fraction(14, 5)
    assert original["empty_word_absolute_score"] == original["full_retention_absolute_score"] == "14/5"
    assert independent["native_source_checks"] == original["native_checks"]

    grid = report["report_grid"]
    original_grid = original["report_grid"]
    assert original_grid == 10**18
    threshold = Fraction(report["squared_threshold"])
    windows = {"J_plus_closed": "J_plus_gap_lower", "R571_narrow_ratio_closed": "R571_window_gap_lower"}
    summary = {}
    for depth, joint in zip(original["scope_depths"], original["groups"], strict=True):
        key = str(depth)
        length = depth - original["suffix_length"]
        assert (joint["depth"], joint["prefix_length"]) == (depth, length)
        groups = [group for group in report["groups"] if group["depth"] == depth]
        endings = [group["physical_ending"] for group in groups]
        assert endings == joint["physical_endings"] and len(set(endings)) == 2
        opposite_endings = report["necessary_even_suffixes" if depth % 2 else "necessary_odd_suffixes"]
        parity = independent["native_parity"][key]
        assert parity["reachable_prefix_tags"] == joint["reachable_prefix_tags"]
        terminal, opposite = (10, 9) if depth % 2 else (4, 14)
        split = 8 if depth % 2 else 9
        expected_subclasses = {}
        sides, classes = Counter(), []
        for group, old_frames, audited_frames, opposite_ending in zip(
            groups, joint["native_frame_checks_per_ending"], parity["ending_checks"],
            opposite_endings, strict=True
        ):
            head = group["physical_ending"][:3]
            assert head == audited_frames["ending_head"]
            tags = {tag for row in group["classes"] for tag in row["prefix_tag_counts"]}
            assert sorted(tags) == parity["reachable_prefix_tags"]
            assert {native["follow"](opposite_ending, tag) for tag in tags} == {opposite}
            assert group["terminal_tag"] == old_frames["correct_tag"] == audited_frames["correct_tag"] == terminal
            assert old_frames["opposite_tag"] == audited_frames["opposite_tag"] == opposite
            assert old_frames["terminal_frame_subsets"] == 1
            assert old_frames["frames_per_subset"] == audited_frames["terminal_frames"] == 96
            assert old_frames["signed_linear_forms"] == audited_frames["signed_forms"]
            assert [
                old_frames[f"{sign}_matching_frames_per_subset"] for sign in ("positive", "negative")
            ] == audited_frames["full_retention_matches_by_sign"] == [4, 4]

            for archived, row in zip(joint["classes"], group["classes"], strict=True):
                k, routes = row["row_3_count"], row["routes"]
                side = "above" if k <= split else "below"
                assert k == archived["row_3_count"]
                assert routes == archived["routes_per_ending"] and 2 * routes == archived["routes"]
                assert row["ratio_side_counts"] == {side: routes}
                assert {str(tag): n for tag, n in row["prefix_tag_counts"].items()} == (
                    archived["prefix_tag_counts_per_ending"]
                )
                assert archived["score_status"] == "strictly_below"
                assert Fraction(row["H_upper"], grid) <= Fraction(int(archived["H_upper"]), original_grid) < threshold
                for window, field in windows.items():
                    bound = archived["windows"][window]
                    assert bound["side"] == side
                    assert 0 < Fraction(int(bound["gap_lower"]), original_grid) <= Fraction(row[field], grid)
                sides.update(row["ratio_side_counts"])
                classes.append(row)
                if k < length:
                    count = comb(length - 1, k) * 2**(length - 1 - k)
                    expected_subclasses[head, k, "1"] = expected_subclasses[head, k, "2"] = count
                if k:
                    expected_subclasses[head, k, "3"] = comb(length - 1, k - 1) * 2**(length - k)

        routes = sum(sides.values())
        total, audit_total = original["depth_totals"][key], independent["depth_totals"][key]
        assert routes == total["routes"] == total["strictly_below_threshold"] == audit_total["words"] == 2 * 3**length
        assert total["classes"] == audit_total["classes"] == length + 1
        assert total["terminal_tag"] == terminal
        assert total["score_undecided_routes"] == total["weak_hits"] == audit_total["weak_hits"] == 0
        assert all(bound["route_counts"] == dict(sides) for bound in total["windows"].values())
        assert audit_total["window_side_counts"] == dict(sides)

        subclass_counts, audit_sides = {}, Counter()
        for audit in independent["subclasses"][key]:
            head, k, last = (audit[field] for field in ("ending_head", "row_3_count", "prefix_last_row"))
            subclass = (head, k, last)
            assert subclass in expected_subclasses and subclass not in subclass_counts
            lo, hi = map(Fraction, audit["terminal_R_P_t_h"][0])
            side = "above" if k <= split else "below"
            archived = joint["classes"][k]
            assert Fraction(audit["squared_score_upper"]) <= Fraction(int(archived["H_upper"]), original_grid)
            assert Fraction(audit["squared_score_upper"]) <= Fraction(
                audit_total["squared_score_upper_grid_1e18"], original_grid
            ) < threshold
            for window in windows:
                left, right = map(Fraction, report[window])
                gap = lo - right if side == "above" else left - hi
                assert audit["windows"][window]["side"] == side
                assert gap == Fraction(audit["windows"][window]["exact_gap"])
                assert gap >= Fraction(int(archived["windows"][window]["gap_lower"]), original_grid) > 0
            subclass_counts[subclass] = audit["words"]
            audit_sides[side] += audit["words"]
        assert subclass_counts == expected_subclasses and audit_sides == sides
        assert len(subclass_counts) == audit_total["subclasses"]
        summary[key] = {
            "routes": routes, "classes": total["classes"], "ratio_side_counts": dict(sides),
            "ending_and_count_classes": len(classes), "independent_subclasses": len(subclass_counts),
            "terminal_tag": terminal, "opposite_phase_tag": opposite, "weak_hits": 0,
            **{field: min(row[field] for row in classes) for field in windows.values()},
            "H_upper": max(row["H_upper"] for row in classes),
        }
    assert sum(row["routes"] for row in summary.values()) == report["additional_checked_words"]
    report["depth_totals"] = summary


def compute_through_284(manifest):
    """Replay depths 283–284 from the portable through-282 checkpoint."""
    inputs = json.loads((HERE / "through-284-inputs.json").read_bytes())
    prior, original, independent = (read_rooted_pin(inputs[key]) for key in ("prior", "original", "independent"))
    for key in ("original_source", "independent_source"):
        read_rooted_bytes(inputs[key])
    assert prior["first_possible_nonempty_depth_at_crossing"] == 283
    refinement = original["refinement"]
    assert refinement == {"bins": 16, "passes": 2, "tail_length": 12}
    chart, native, cut = rooted_sources(manifest)
    report = cut["replay_rooted_extension"](
        chart, native, prior, prior["R571_narrow_ratio_closed"], 284, None,
        {283: (refinement["tail_length"], refinement["bins"])},
    )
    check_through_284_receipts(original, independent, report, native)
    report["prior_tree"] = inputs["prior_tree"]
    report["prior_receipt_sha256"] = inputs["prior"]["sha256"]
    report["model"] = original["model"]
    report["pinned_native_gate_commit"] = original["pinned_native_gate_commit"]
    report["empty_word_absolute_score"] = original["empty_word_absolute_score"]
    report["full_retention_absolute_score"] = original["full_retention_absolute_score"]
    report["terminal_ratio_refinement"] = {"depth": 283, **refinement}
    return (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def replay(experiments_root, receipt="optimizer"):
    manifest = json.loads((HERE / "inputs.json").read_bytes())
    if receipt == "through-284":
        return compute_through_284(manifest)
    if receipt == "through-282":
        return compute_through_282(manifest)
    if receipt == "through-280":
        return compute_through_280(manifest)
    if receipt == "through-278":
        return compute_through_278(manifest)
    if receipt == "through-276":
        return compute_through_276(manifest)
    if receipt == "through-272":
        return compute_through_272(manifest)
    archive = read_archive(manifest)
    experiments = read_experiments(experiments_root, manifest["experiments"])
    optimizer_receipt, optimizer = compute_optimizer(experiments, manifest, archive)
    if receipt == "optimizer":
        return optimizer_receipt
    visits, prepend = compute_visits(manifest, archive, optimizer_receipt, optimizer)
    if receipt in visits:
        return visits[receipt]
    return compute_depth_91(manifest, archive, experiments, optimizer, prepend, receipt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--experiments-root", type=Path, default=Path.cwd(),
        help="Git checkout or bare repository containing the pinned experiments commit",
    )
    parser.add_argument(
        "--receipt",
        choices=("optimizer", "prepend", "audit", "depth-91", "depth-91-audit",
                 "through-153", "depth-261", "through-264", "through-272", "through-276",
                 "through-278", "through-280", "through-282", "through-284"),
        default="optimizer", help="receipt to emit after the corresponding verification",
    )
    args = parser.parse_args()
    if sys.version_info < (3, 10) or not __debug__:
        parser.error("Python 3.10 or later with assertions enabled is required")
    sys.stdout.buffer.write(replay(args.experiments_root, args.receipt))


if __name__ == "__main__":
    main()
