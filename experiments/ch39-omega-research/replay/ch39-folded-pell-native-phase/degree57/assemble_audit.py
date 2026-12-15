"""Assemble the independent degree-57 audit report."""
from fractions import Fraction as Q
import json

from bounds_audit import interval_bounds
from native_audit import native
from rank_audit import DEPTH, ETA
from sources import HERE, PINNED, POSITIVE_56, RANKING_57, UNIFORM_56


def load(path):
    return json.loads(path.read_text())


def main():
    cert = load(RANKING_57)
    rank = load(HERE / "expected-audit-ranking.json")
    p = tuple(map(Q, rank["polynomial"]))
    assert p == tuple(map(Q, cert["suffix_ranking"]["P57_low_to_high"]))
    assert tuple(map(Q, rank["y"])) == tuple(map(Q, cert["suffix_ranking"]["Y29_low_to_high"]))
    bounds = interval_bounds(p)
    uniform = cert["all_word_bound"]
    eta_formula = cert["rational_separation"]["eta_max_formula"]
    assert uniform["eta_min"] == 0 and Q(uniform["eta_max"]) == ETA
    assert (uniform["degree"], uniform["remainder_degree"]) == (57, 58)
    assert bounds["physical_transfer"] == uniform["physical_transfer_coefficient"]
    assert bounds["Taylor_tail"] == Q(uniform["critical_taylor_coefficient"])
    assert bounds["polynomial_test_eta"] == Q(uniform["norm_gate_eta"])
    assert bounds["polynomial_absolute_sum_at_test_eta"] == Q(uniform["polynomial_floor_norm"])
    remainder = bounds["physical_transfer"] + bounds["Taylor_tail"]
    assert remainder == Q(uniform["remainder_coefficient"])

    c56 = load(UNIFORM_56)
    assert bounds["real_derivative_enclosures"] == [
        tuple(map(Q, row)) for row in c56["physical"]["measured_caps_rounded_up"]
    ]
    graph = native(PINNED)
    expected = cert["native_attachments"]
    assert graph["states"] == c56["native"]["states"]
    assert graph["transitions"] == c56["native"]["addressed_transitions"]
    assert sum(graph["incompatible"].values()) == c56["native"]["signed_incompatible_checks"]
    assert min(graph["min_slack"].values()) == Q(c56["native"]["incompatible_minimum_squared_slack"])
    for attachment, claim in zip(graph["attachments"], expected.values(), strict=True):
        for field in ("addresses", "rows", "suffix", "preceding_row", "chronology"):
            assert attachment[field] == claim[field]
        assert claim["pullback"] == "+B"
    assert graph["attachments"][0]["suffix"] == rank["order"][1]
    assert graph["attachments"][1]["suffix"] == rank["winner"]
    positive = load(POSITIVE_56)
    assert graph["attachments"][0]["addresses"] == positive["native"]["addresses"]
    assert tuple(map(Q, rank["y"][:29])) == tuple(map(Q, positive["loss"]["Y28_low_to_high"]))

    assert cert["model_revision"] == "33b070763fe518b562f133e8d4abe9b2ea54f734"
    degree_57_groups = {}
    for word in rank["order"]:
        gap = Q(rank["frontier"][word][57]) - p[57]
        degree_57_groups.setdefault(gap, []).append(word)
    groups = [dict(gap=gap, ending1=words, reflected_count=2*len(words))
              for gap, words in degree_57_groups.items()]
    assert groups == [dict(record, gap=Q(record["gap"]))
                      for record in cert["suffix_ranking"]["depth56_degree57_classes"]]
    assert tuple(degree_57_groups) == (0, Q(3, 2**114), Q(167772157, 2**110),
                                      Q(167772157, 2**110) + Q(3, 2**114))
    order_checks = rank["first_gaps"] + rank["pairs"]
    maximum_error_ratio = max(Q(record["error_over_gap_at_cutoff"]) for record in order_checks)
    degree_58_ties = [record["gap"] for record in rank["pairs"] if record["degree"] == 58]
    assert list(map(Q, degree_58_ties)) == [Q(268435453, 2**112), Q(939524081, 2**112)]
    signs = dict(zero_degrees=[i for i, c in enumerate(p) if c == 0],
                 negative_degrees=[i for i, c in enumerate(p) if c < 0],
                 positive_degrees=[i for i, c in enumerate(p) if c > 0])
    assert signs["zero_degrees"] == [0, 1]
    assert signs["negative_degrees"] == [41, 42, 43, 47, 48, 49, 53, 54, 55]

    conclusion = dict(
        status="verified",
        task="Independent audit of the Chapter 39 degree-57 all-word lower bound",
        model_revision=cert["model_revision"],
        all_word_bound=dict(
            domain=uniform["word_domain"],
            losses=uniform["losses"],
            inequality="D >= P57(eta) - (9*3^56 + 6*2^928)*eta^58",
            eta_interval=dict(minimum=0, maximum=ETA, maximum_formula=eta_formula,
                              minimum_included=True, maximum_included=True),
            coefficient_order="ascending powers eta^0 through eta^57",
            P57_low_to_high=p,
            coefficient_signs=signs,
            remainder_degree=58,
            remainder_coefficient=int(remainder),
            physical_transfer_coefficient=bounds["physical_transfer"],
            Taylor_tail_coefficient=int(bounds["Taylor_tail"]),
        ),
        pure_ranking=dict(
            depth=DEPTH, strict_minimizers=[rank["winner"], rank["reflection"]],
            strict_minimum_interval="0 < eta <= eta_*",
            final_order_ending_1=rank["order"],
            degree57_gap_groups=groups,
            degree58_tie_gaps=degree_58_ties,
            first_losses_checked=len(rank["first_gaps"]), final_pairs_checked=len(rank["pairs"]),
            maximum_error_over_gap_at_cutoff=maximum_error_ratio,
        ),
        signed_native_checks=dict(
            states=graph["states"], addressed_transitions=graph["transitions"],
            compatible_by_sign_and_last_row=graph["compatible"],
            incompatible_by_sign=graph["incompatible"], minimum_slack_by_sign=graph["min_slack"],
            empty_word_covered=True,
        ),
        interval_and_transfer_checks=bounds,
        corrections=dict(
            depth55_side_at_degree57=Q(1, 2**114),
            depth56_side_at_degree58=Q(1, 2**116),
            depth56_center_at_degree58=Q(1, 2**114),
            terminal_log_phase_order=29,
            degree29_stationary_log_phase=rank["y"][29],
            pure_C58=rank["C58"],
            strict_attachment_equal_phase_C58=Q(rank["C58"]) + Q(rank["prepends"]["0"]),
            phase_penalty_formula="lambda^2/8 at degree 58 for a degree-29 terminal log-phase offset lambda",
        ),
        attainment=dict(
            verified_implication="The archived bank-23 phase witness on the 59-address attachment implies P57 + O(eta^58) for both losses.",
            witness_basis="Archived selector proof and certificate replay, independent attachment and stationary jet checks.",
            full_bank_selected_word_numerically_executed=False,
        ),
        verification=dict(
            independent_gauge="plus block trace p=1",
            independent_rank_candidates=rank["candidates"],
            archived_degree57_certificate_byte_match=True,
            archived_degree56_uniform_certificate_byte_match=True,
            archived_degree56_positive_certificate_byte_match=True,
            evidence_sha256_checked=True,
        ),
        artifacts=dict(
            audit="AUDIT.md", exact_ranking="expected-audit-ranking.json",
            verification_entrypoint="assemble_audit.py",
            ranking_certificate="expected-ranking.json", checksums="../SHA256SUMS",
        ),
        findings=[dict(
            source="degree57-phase-audit.md and RANKING-PROOF.md",
            issue="The source gives the wrong zero-defect loss as a function of y=log(V/U).",
            correct_formula="F_a(0,y) = 1 - (1 + tanh(y/2)^2)^(-1/2)",
            impact="The curvature at y=0 remains 1/4. The phase penalty, all coefficients and the lower bound follow with the corrected formula.",
        )],
    )
    print(json.dumps(conclusion,
                     default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
