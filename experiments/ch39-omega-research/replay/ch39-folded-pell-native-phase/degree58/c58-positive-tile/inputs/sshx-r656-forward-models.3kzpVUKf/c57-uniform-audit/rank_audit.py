"""Derive the pruning tree without loading archived jets, then compare the two."""
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from jets import matched, stationary

DEPTH = 56
R = Q(1, 2**16)
ETA = Q(1, 2**30 * 54**2 * 124**54)
EVIDENCE = Path(__file__).resolve().parent / "evidence"
REFLECTION = str.maketrans("01", "10")


def gap_record(lower, upper, low_jet, high_jet, extend):
    degree = next(i for i, (lo, hi) in enumerate(zip(low_jet, high_jet, strict=True)) if lo != hi)
    gap = high_jet[degree] - low_jet[degree]
    assert gap > 0
    common = next(i for i, (a, b) in enumerate(zip(reversed(lower), reversed(upper))) if a != b)
    assert degree >= common + 2
    majorant = (32 if common == len(lower) - 1 else 64) * 31**common
    cauchy = 2 * majorant * R**(common + 1 - degree)
    extension = 64 * 31**len(lower) if extend else 0
    ratio = (cauchy + extension) * ETA / gap
    assert ratio < Q(1, 2)
    return dict(lower=lower, upper=upper, depth=len(lower), degree=degree, gap=gap,
                common_tail=common, taylor_error_coefficient=cauchy,
                extension_error_coefficient=extension, error_over_gap_at_cutoff=ratio)


def derive():
    survivors = ["1"]
    reference = "1"
    polynomial = stationary(reference, 2)
    depths, first_gaps = {}, []
    candidates = 0
    for depth in range(2, DEPTH):
        degree = depth + 1
        jets = {row + suffix: stationary(row + suffix, degree + 1)
                for suffix in survivors for row in "012"}
        candidates += len(jets)
        assert all(jet[:degree] == polynomial for jet in jets.values())
        winner = min(jets, key=jets.__getitem__)
        assert winner[1:] == reference and list(jets.values()).count(jets[winner]) == 1
        polynomial = jets[winner][:degree + 1]
        gaps = {row: jet[degree] - polynomial[degree] for row, jet in jets.items()}
        survivors = sorted(row for row, gap in gaps.items() if gap == 0)
        assert all(gap >= 0 for gap in gaps.values())
        for row in sorted(jets):
            if gaps[row]:
                record = gap_record(winner, row, jets[winner], jets[row], extend=True)
                assert record["degree"] == degree
                first_gaps.append(record)
        depths[str(depth)] = dict(winner=winner, survivors=survivors, polynomial=polynomial,
                                  gaps=gaps)
        reference = winner

    frontier = {row + suffix: stationary(row + suffix, 58, return_target=True)
                for suffix in survivors for row in "012"}
    candidates += len(frontier)
    assert all(jet[:57] == polynomial for jet, _ in frontier.values())
    for rows, (jet, z) in frontier.items():
        reflected_jet, reflected_z = stationary(rows.translate(REFLECTION), 58, return_target=True)
        assert (reflected_jet, reflected_z.values()) == (jet, z.values())
    order = sorted(frontier, key=lambda rows: frontier[rows][0])
    winner = order[0]
    assert winner[1:] == reference
    winner_jet, target = frontier[winner]
    assert all(z.values() == target.values() for _, z in frontier.values())
    y = ((1 + target) / (1 - target)).log()
    pairs = [gap_record(lo, hi, frontier[lo][0], frontier[hi][0], extend=False)
             for lo, hi in combinations(order, 2)]
    increments = {rows: jet[57] - jets[rows[1:]][57] for rows, (jet, _) in frontier.items()}
    mass_probes = []
    for masses in ((1, 0, 0), (0, 1, 0), (0, 1, 1), (Q(1, 64), Q(3, 16), Q(1, 4)),
                   (Q(1, 64), Q(3, 16), -Q(1, 4)), (Q(1, 16), 0, 0)):
        probe = matched(winner, target, 58, masses)
        assert probe[:58] == winner_jet[:58]
        mass_probes.append(probe[58] - winner_jet[58])
    phase_probes = []
    for offset in (-Q(1), Q(1), -y[29]):
        offset_series = target.resize(1).constant(offset / 2, 1)
        shifted = target + type(target)((0,) * 29 + offset_series.coefficients, offset_series.shift)
        probe = matched(winner, shifted, 58)
        assert probe[:58] == winner_jet[:58]
        phase_probes.append(probe[58] - winner_jet[58])
    prepends = {}
    for row in "012":
        probe = stationary(row + winner, 58)
        assert probe[:58] == winner_jet[:58]
        prepends[row] = probe[58] - winner_jet[58]

    return dict(depths=depths, first_gaps=first_gaps, pairs=pairs, candidates=candidates,
                order=order, winner=winner, reflection=winner.translate(REFLECTION),
                frontier={rows: jet for rows, (jet, _) in frontier.items()}, y=y,
                increments=increments, mass_probes=mass_probes, phase_probes=phase_probes,
                prepends=prepends, polynomial=winner_jet[:58], C58=winner_jet[58])


def compare(derived):
    archived = json.loads((EVIDENCE / "certificate.json").read_text())
    prior = json.loads((EVIDENCE / "inputs/c56-uniform/certificate.json").read_text())
    actual = archived["suffix_ranking"]
    p = derived["polynomial"]
    assert p == tuple(map(Q, actual["P57_low_to_high"]))
    assert p[:57] == tuple(map(Q, prior["ranking"]["P56_low_to_high"]))
    assert len(p) == 58 and p[:2] == (0, 0)
    assert derived["winner"] == actual["strict_reference"] == "10" * 27 + "21"
    assert derived["reflection"] == actual["strict_reflection"]
    assert derived["order"] == actual["order_ending1"]
    assert derived["y"] == tuple(map(Q, actual["Y29_low_to_high"]))
    assert derived["y"][:29] == tuple(map(Q, actual["Y28_low_to_high"]))
    for rows, jet in derived["frontier"].items():
        assert jet == tuple(map(Q, actual["depth56_jets_degree58"][rows]))
        assert derived["increments"][rows] == Q(actual["prepended_degree57_increments"][rows])
    for depth, record in derived["depths"].items():
        seen = prior["ranking"]["ranks"][depth]
        assert (seen["winner"], seen["survivors"], tuple(map(Q, seen["polynomial"]))) == (
            record["winner"], record["survivors"], record["polynomial"]
        )
        assert {row["rows"]: Q(row["gap"]) for row in seen["branches"]} == record["gaps"]
    separation = archived["rational_separation"]
    assert Q(separation["eta_max_included"]) == ETA
    assert Q(separation["complex_radius"]) == R
    for expected, seen in ((derived["first_gaps"], separation["first_losses_depth2_to55"]),
                           (derived["pairs"], separation["depth56_pairwise"])):
        for e, s in zip(expected, seen, strict=True):
            assert e.keys() == s.keys()
            assert all(v == (Q(s[k]) if isinstance(v, Q) else s[k]) for k, v in e.items())
    ratio = max(record["error_over_gap_at_cutoff"] for record in derived["first_gaps"] + derived["pairs"])
    assert ratio == Q(separation["maximum_error_over_gap_at_cutoff"]) == Q(31, 34992)
    physical = archived["physical_corrections"]
    assert derived["C58"] == Q(physical["degree58_pure_C58"])
    for field, key, records in (("mass_probes", "degree58_gap", physical["degree58_mass_probes"]),
                                ("phase_probes", "degree58_excess", physical["degree58_phase_probes"])):
        assert derived[field] == [Q(record[key]) for record in records]
    assert derived["prepends"] == {row: Q(gap) for row, gap in physical["physical_prepend_probes"].items()}
    assert derived["C58"] + derived["prepends"]["0"] == Q(physical["strict_attachment_matched_C58"])


if __name__ == "__main__":
    rank = derive()
    compare(rank)
    print(json.dumps(rank, default=str, allow_nan=False, indent=2))
