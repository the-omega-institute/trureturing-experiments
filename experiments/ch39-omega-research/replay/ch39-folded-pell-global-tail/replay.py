#!/usr/bin/env python3
"""Replay the exact closed cover for the Pell accepted depth tail."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import contextmanager
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import interval_guide as arithmetic
from interval_guide import Box as I, Jet, GRID, ONE, ZERO, terminal, audit_grid

HERE = Path(__file__).resolve().parent
ROWS = "123"
SWAP = str.maketrans("12", "21")

T = F(196, 25)
M = F(137, 10000)
SIGNED = (I.make(-F(1, 4), F(1, 4)), I.make(0, M), I.make(-M, M))
# Three global graph slope caps in x=log(R), as checked by retention-slope.md.
SLOPES = tuple(map(I.make, (F(23, 100), F(9, 500), F(1, 200))))
R_WINDOW = I.make("1.00125", "1.00193")
ALPHA = F("0.1871010966621635361442339354994")
CEILING = F("0.1871196")
REPORT = 10**50
INLET_SCALE = 10**60


def endpoints(box):
    return F(box.lo, GRID), F(box.hi, GRID)


def clamp(box, domain):
    lo, hi = max(box.lo, domain.lo), min(box.hi, domain.hi)
    assert lo <= hi
    return I(lo, hi)


def abs_bound(box):
    magnitude = max(-box.lo, box.hi)
    return I(magnitude, magnitude)


def choices(box):
    return (I(box.lo, box.lo), I(box.hi, box.hi))


def hull(boxes):
    boxes = tuple(boxes)
    return I(min(x.lo for x in boxes), max(x.hi for x in boxes))


def step(row, p, states, c, e):
    """Forward state enclosure and transverse derivative at the same input ratio."""
    s, t, h = states
    if row == "3":
        sign, a, d, j, g = 1, ONE, c, t, h
        dt, dh, jt, gh, gamma = ZERO, ZERO, ONE, ONE, ZERO
    else:
        sign = 1 if row == "1" else -1
        den, correction = 1 + e*t, 1 + sign*e*h
        a, d, j, g = (1-e)/den, correction/den, (e+t)/den, (e+sign*h)/correction
        dt, dh = -d*e/den, sign*e/den
        jt, gh = (1-e.sq())/den.sq(), sign*(1-e.sq())/correction.sq()
        gamma = e/correction
    mass = 1-s.sq()
    a2, d2 = a.sq(), d.sq()
    # Preserve the occurrence of p in both terms of the affine mix.
    mix = hull((1-q)*a2 + q*d2 for q in choices(p))
    y, z = mass*p*d2, mass*mix
    den = 1 + z
    out = (2*ONE/den-1, (j.sq()+g.sq()*y)/den, sign*j*g)
    out = tuple(clamp(value, domain) for value, domain in zip(out, SIGNED, strict=True))
    ys, yt, yh = -2*s*p*d2, 2*mass*p*d*dt, 2*mass*p*d*dh
    zs, zt, zh = -2*s*mix, -2*e*z/(1+e*t) if row != "3" else ZERO, yh
    # t' = N/(1+Z). Differentiate with N' - t' Z' in the numerator.
    h_derivatives = (ZERO, sign*jt*g, sign*j*gh)
    n_derivatives = (g.sq()*ys, 2*j*jt+g.sq()*yt, 2*g*gh*y+g.sq()*yh)
    radial_derivatives = (zs, zt, zh)
    matrix = [(abs_bound(-2*zpart/den.sq()),
               abs_bound((npart-out[1]*zpart)/den),
               abs_bound(hpart))
              for zpart, npart, hpart in zip(radial_derivatives, n_derivatives, h_derivatives)]
    # The graph ratio correction depends only on the inlet h coordinate.
    matrix[-1] = tuple(d + slope*gamma for d, slope in zip(matrix[-1], SLOPES, strict=True))
    return out, matrix


def local_error(word, eta, *, exact_e=False):
    """Score discrepancy from the pure guide at any matched R in R_WINDOW."""
    c = I.make(1-eta)
    e = I.make(eta / (2 - eta)) if exact_e else (1-c)/(1+c)
    side = (1+e*SIGNED[2])/(1-e)
    ratios, ratio = [], R_WINDOW
    for row in reversed(word):
        ratio = ratio / (c if row == "3" else side)
        ratios.append(ratio)
    states = SIGNED
    delta = tuple(I.make(value) for value in (F(1, 4), M, M))
    for row, ratio in zip(word, reversed(ratios), strict=True):
        p = ratio.sq().probability()
        states, cols = step(row, p, states, c, e)
        delta = tuple(sum(a*d for a, d in zip(column, delta, strict=True))
                      for column in zip(*cols, strict=True))
    s, t, _ = states
    t_lower = I(t.lo, t.lo)
    error = (
        16*abs_bound(s)*delta[0]/(1+t_lower).sq()
        + 16*delta[1]/((1+t_lower).sq()*(1+t_lower)))
    return F(error.hi, GRID)


def guide_score(word, inlet, eta):
    c = Jet(I.make(1-eta))
    r, s, t, _ = terminal(word, Jet(inlet, dx=ONE), c)
    balance = 8 - 4*(r-1).sq()/(1+r.sq())
    score = balance * (1-s.sq()) / (1+t.sq()+2*t)
    return r.value, score.value, (score.dx*r.value)/(score.value*r.dx), score.dx


def decimal(value):
    with localcontext() as context:
        context.prec = 100
        return format(Decimal(value.numerator) / Decimal(value.denominator), "f")


def score_report(score, scale=REPORT):
    return ((score - T) * scale).__ceil__()


def transport(value, source, target):
    """Integrated matched-ratio log decay using exp(d) >= 1+d."""
    assert ALPHA <= source <= target <= CEILING
    d = F(2, 5) * (target / (2 - target) - source / (2 - source))
    return value / (1 + d)


def checked_guide(word, eta, inlet, *, window=None):
    r, score, slope, _ = guide_score(word, I.make(inlet), eta)
    r_lo, r_hi = endpoints(r)
    assert F(3, 4) <= r_lo <= r_hi <= F(4, 3)
    if window is not None:
        assert window.lo <= r.lo <= r.hi <= window.hi
    q = F(5, 3) * max(map(abs, endpoints(slope)))**2
    assert q < 1
    low, high = endpoints(score)
    return low, high / (1 - q)


def preimages(follow, word, tags):
    found = {str(tag): [] for tag in sorted(tags)}
    for tag in range(16):
        end = str(follow(word, tag))
        if end in found:
            found[end].append(tag)
    return {end: tags for end, tags in found.items() if tags}


def mirrored_preimages(preimage, mirror):
    return {str(mirror[int(tag)]): sorted(mirror[cut] for cut in cuts)
            for tag, cuts in preimage.items()}


def replay_stage(eta, depth, roots, inlets, follow, mirror, *, collect=None,
                 trial_for_word=None, digits=50, window=None):
    scale = 10**digits
    upper_key = f"profile_upper_excess_e{digits}"
    pending = list(roots)
    nodes, leaves = {}, []
    counts = Counter()
    while pending:
        word = pending.pop()
        assert word not in nodes and len(word) <= depth
        node = nodes[word] = {"word": word}
        adm = preimages(follow, word, {2, 10})
        other_adm = preimages(follow, word.translate(SWAP), {0, 4})
        assert other_adm == mirrored_preimages(adm, mirror)
        if not adm:
            decision = "inadmissible"
        else:
            inlet = (F(int(next(inlets)), INLET_SCALE) if trial_for_word is None
                     else trial_for_word(word))
            assert F(1, 2) < inlet < 2
            low, high = checked_guide(word, eta, inlet, window=window)
            error = local_error(word, eta)
            upper_report = score_report(high + error, scale)
            if upper_report < 0:
                decision = "excluded"
            elif len(word) < depth:
                decision = "split"
                pending.extend(row + word for row in ROWS)
            else:
                decision = "survives"
                leaves.append(node)
            node.update({"preimages": adm,
                         f"transfer_upper_e{digits}": (error * scale).__ceil__(),
                         f"guide_lower_excess_e{digits}": ((low - T) * scale).__floor__(),
                         f"guide_upper_excess_e{digits}": score_report(high, scale),
                         upper_key: upper_report,
                         "guide_compensated_inlet": str(inlet)})
        node["classification"] = decision
        counts[decision] += 1
    ordered_rows = [nodes[word] for word in sorted(nodes)]
    canonical = json.dumps(ordered_rows, sort_keys=True, separators=(",", ":")).encode()
    if collect is not None:
        collect(eta, ordered_rows)
    excluded_upper = max((row[upper_key] for row in ordered_rows
                          if row["classification"] == "excluded"), default=None)
    return (sorted(leaves, key=lambda row: row["word"]), dict(counts),
            sha256(canonical).hexdigest(), excluded_upper)


def witness_bounds(follow, mirror, eta, witness, *, window=None):
    suffix, period = witness["suffix"], witness["period"]
    entry, prefix = witness["entry"], witness["prefix"]
    mirror_prefix = witness["mirror_prefix"]
    assert follow(prefix) == entry == follow(period * 2, entry)
    assert follow(suffix, entry) == 10
    other_entry = mirror[entry]
    assert follow(mirror_prefix) == other_entry == follow(period.translate(SWAP) * 2, other_entry)
    assert follow(suffix.translate(SWAP), other_entry) == 4
    guide = period * witness["repetitions"] + suffix
    assert len(guide) > len(suffix)
    guide_lower, guide_upper = checked_guide(guide, eta, F(witness["inlet"]), window=window)
    centers = guide.count("3")
    error = 5 * F(5, 8)**(len(guide) - centers) * F(17, 40)**centers
    return guide_lower - error, guide_upper + error, error


def checked_witness(follow, mirror, eta, witness):
    lower, _, error = witness_bounds(follow, mirror, eta, witness)
    margin = ((lower - T) * REPORT).__floor__()
    assert margin == witness["lower_excess_e50"] > 0
    return margin, error


def strict_upper(eta, bound, digits):
    goal_e = eta / (2 - eta) + F(5, 2) * (bound - T) / T
    scale = 10**digits
    return F(((2 * goal_e / (1 + goal_e)) * scale).__ceil__() + 1, scale)


def replay(config, inlets, native, *, include_cover=False, collect=None):
    follow, transitions, accept = (native[name] for name in ("follow", "TRANSITIONS", "ACCEPTING"))
    mirror = config["mirror"]
    assert native["SEED"] == (2, 1, 1, -2)
    assert len(mirror) == len(transitions) == 16 and sorted(mirror) == list(range(16))
    assert {mirror[tag] for tag in accept} == accept == {0, 2, 4, 10}
    for tag in range(16):
        assert mirror[mirror[tag]] == tag
        for row in ROWS:
            assert mirror[follow(row, tag)] == follow(row.translate(SWAP), mirror[tag])
    reachable, pending = {0}, [0]
    while pending:
        for tag in transitions[pending.pop()]:
            if tag not in reachable:
                reachable.add(tag)
                pending.append(tag)
    assert len(reachable) == 16
    assert set(preimages(follow, "132", accept)) == {"2", "10"}
    assert set(preimages(follow, "231", accept)) == {"0", "4"}

    prior_eta, leaves = ALPHA, []
    stages = []
    complement = []
    for stage in config["stages"]:
        eta, depth = F(stage["eta"]), stage["depth"]
        assert prior_eta <= eta < CEILING
        roots, skipped_bounds = [], []
        for leaf in leaves:
            bound = T + F(leaf["profile_upper_excess_e50"], REPORT)
            if transport(bound, prior_eta, eta) >= T:
                roots.append(leaf["word"])
            else:
                skipped_bounds.append(bound)
        if skipped_bounds:
            complement.append((prior_eta, max(skipped_bounds)))
        skipped = len(leaves) - len(roots)
        if not stages:
            roots = ["132"]
        leaves, counts, digest, cut = replay_stage(
            eta, depth, roots, inlets, follow, mirror, collect=collect
        )
        if cut is not None:
            complement.append((eta, T + F(cut, REPORT)))
        assert skipped == stage["transport_exclusions"]
        assert digest == stage["rows_sha256"], (depth, digest)
        if "witness" in stage:
            checked_witness(follow, mirror, eta, stage["witness"])
        largest = max(leaf["profile_upper_excess_e50"] for leaf in leaves)
        stages.append({"eta": decimal(eta), "depth": depth, "transport_exclusions": skipped,
                       "counts": counts, "largest_survivor_upper_excess_e50": largest})
        prior_eta = eta

    assert next(inlets, None) is None
    witness = config["witness"]
    witness_margin, witness_error = checked_witness(follow, mirror, eta, witness)
    upper = strict_upper(eta, T + F(largest, REPORT), 45)
    upper_margin = score_report(transport(T + F(largest, REPORT), eta, upper))
    assert upper_margin < 0 and eta < upper < CEILING
    survivors = [{"word": row["word"], "tag_preimages": row["preimages"],
                  "mirror": row["word"].translate(SWAP),
                  "mirror_tag_preimages": mirrored_preimages(row["preimages"], mirror)}
                 for row in leaves]
    words = [leaf["word"] for leaf in leaves]
    common = next(words[0][i:] for i in range(len(words[0]) + 1)
                  if all(word.endswith(words[0][i:]) for word in words))
    assert common
    all_words = [cylinder[key] for cylinder in survivors for key in ("word", "mirror")]
    assert len(all_words) == len(set(all_words)) == 124
    assert all(len(w) == depth for w in all_words)
    older, edited = config["older_masks"], config["edited_masks"]
    assert len(older) == len(set(older)) == 42
    assert len(edited) == len(set(edited)) == 16

    def overlaps(word, mask):
        return word.endswith(mask) or mask.endswith(word)

    overlap = {
        "older_masks": len(older),
        "older_matches": [[w, m] for w in all_words for m in older if overlaps(w, m)],
        "edited_matches": {m: sum(overlaps(w, m) for w in all_words) for m in edited},
    }
    report = {"open_eta_bracket": [decimal(eta), decimal(upper)],
            "witness_lower_excess_e50": witness_margin,
            "upper_excess_on_eligible_cylinders_e50": upper_margin,
            "guide_inlet": witness["inlet"], "guide_transfer": str(witness_error),
            "witness_period": witness["period"], "witness_suffix": witness["suffix"],
            "witness_entry": witness["entry"], "witness_prefix": witness["prefix"],
            "stages": stages, "common_suffix": [common, common.translate(SWAP)],
            "survivors": survivors, "overlap": overlap}
    if include_cover:
        complement_upper = max(transport(bound, source, eta) for source, bound in complement)
        assert complement_upper < T
        return report, leaves, complement_upper
    return report


def refine(config, parent, leaves, complement_upper, follow, mirror, *, include_cover=False):
    pin, old_upper = map(F, parent["open_eta_bracket"])
    lower = F(config["lower_eta"])
    assert pin < lower < old_upper
    margins = {}
    for name, witness in config["witnesses"].items():
        lo, hi, _ = witness_bounds(follow, mirror, lower, witness, window=R_WINDOW)
        margins[name] = [((lo - T) * 10**51).__floor__(), ((hi - T) * 10**51).__ceil__()]
    assert margins["original"][1] < 0 < margins["prepend_223"][0]

    branches = config["branches"]
    bounds, refined_cuts = {}, []
    counts = Counter()
    assert branches.keys() <= {leaf["word"] for leaf in leaves}
    for leaf in leaves:
        word = leaf["word"]
        eta = pin
        excess = leaf["profile_upper_excess_e50"]
        if word in branches:
            branch = branches[word]
            eta = lower if branch["at_lower_eta"] else pin
            inlets = iter(branch["inlets"])
            retained, branch_counts, _, cut = replay_stage(
                eta, branch["depth"], [word], inlets, follow, mirror)
            assert next(inlets, None) is None
            counts.update(branch_counts)
            terminal_uppers = [row["profile_upper_excess_e50"] for row in retained]
            if cut is not None:
                terminal_uppers.append(cut)
            excess = max(terminal_uppers)
            if excess < 0:
                refined_cuts.append(word)
        bounds[word] = transport(T + F(excess, REPORT), eta, lower)

    complement_at_lower = transport(complement_upper, pin, lower)
    largest = max(complement_at_lower, *bounds.values())
    upper = strict_upper(lower, largest, 48)
    upper_excess = transport(largest, lower, upper) - T
    assert lower < upper < old_upper and upper_excess < 0

    conservative = [pair for pair in parent["survivors"] if pair["word"] not in refined_cuts]
    survivors, transport_cuts = [], []
    for pair in conservative:
        assert pair["tag_preimages"].keys() == {"10"}
        assert pair["mirror_tag_preimages"].keys() == {"4"}
        bound = bounds[pair["word"]]
        row = dict(pair, upper_at_lower_eta_e50=score_report(bound))
        if bound < T:
            assert pair["word"] not in branches
            transport_cuts.append(dict(row, upper_excess_exact=str(bound - T)))
        else:
            survivors.append(row)

    report = {"open_eta_bracket": [decimal(lower), decimal(upper)],
            "width": decimal(upper - lower),
            "width_reduction_exact": str((old_upper - pin) / (upper - lower)),
            "periodic_excess_at_lower_e51": margins,
            "upper_excess_on_eligible_cylinders_e50": score_report(T + upper_excess),
            "upper_excess_exact": str(upper_excess),
            "limiting_upper_roots": [word for word, bound in bounds.items() if bound == largest],
            "parent_complement_upper_excess_at_pin_e50": score_report(complement_upper),
            "refinement_node_counts": dict(counts),
            "refinement_exclusions": refined_cuts,
            "conservative_pairs": len(conservative),
            "extra_transport_exclusions": transport_cuts,
            "survivors": survivors}
    if include_cover:
        excluded = refined_cuts + [row["word"] for row in transport_cuts]
        refined_complement = max(complement_at_lower, *(bounds[word] for word in excluded))
        assert refined_complement < T
        return report, refined_complement
    return report


@contextmanager
def adaptive_grid():
    """Use the R525 grid for the adaptive stage after the legacy replays."""
    global GRID, ONE, SIGNED, SLOPES, R_WINDOW
    saved = GRID, ONE, SIGNED, SLOPES, R_WINDOW
    factor = 10**120 // GRID

    def rescale(box):
        return I(box.lo * factor, box.hi * factor)

    try:
        GRID *= factor
        arithmetic.configure_grid(GRID)
        ONE = arithmetic.ONE
        SIGNED = tuple(map(rescale, SIGNED))
        SLOPES = tuple(map(rescale, SLOPES))
        R_WINDOW = rescale(R_WINDOW)
        arithmetic.parameters.cache_clear()
        audit_grid()
        yield
    finally:
        GRID, ONE, SIGNED, SLOPES, R_WINDOW = saved
        arithmetic.configure_grid(GRID)
        arithmetic.parameters.cache_clear()


def adaptive(config, refined, complement, follow, mirror):
    lower, upper = map(F, config["open_eta_bracket"])
    parent_pin, parent_upper = map(F, refined["open_eta_bracket"])
    assert parent_pin < lower < upper < parent_upper
    assert upper - lower < F("1.803e-47")
    roots = [row["word"] for row in refined["survivors"]]
    assert len(roots) == len(set(roots)) == 33 and all(len(word) == 38 for word in roots)
    children = [row + word for word in roots for row in ROWS]
    depth = 44
    digits = 80
    scale = 10**digits
    trials = dict(config["physical_ratio_inlets"])
    c, e = 1 - lower, lower / (2 - lower)

    def compensated_inlet(word, physical_inlet):
        centers = word.count("3")
        nominal = c**centers / (1-e)**(len(word)-centers)
        return F(physical_inlet) * nominal

    def trial_for_word(word):
        return compensated_inlet(word, trials.pop(word))

    all_rows = []
    with adaptive_grid():
        leaves, counts, digest, cut = replay_stage(
            lower, depth, children, None, follow, mirror,
            collect=lambda _, rows: all_rows.extend(rows), trial_for_word=trial_for_word,
            digits=digits, window=R_WINDOW)
        assert not trials and "inadmissible" not in counts and cut < 0
        witness = dict(config["edited_witness"])
        period, suffix = witness["period"], witness["suffix"]
        entry = witness["entry"]
        assert follow(period, entry) == entry
        assert follow(period.translate(SWAP), mirror[entry]) == mirror[entry]
        guide = period * witness["repetitions"] + suffix
        witness["inlet"] = compensated_inlet(guide, witness.pop("physical_ratio_inlet"))
        witness_lower, _, _ = witness_bounds(follow, mirror, lower, witness, window=R_WINDOW)
    lower_margin = ((witness_lower - T) * scale).__floor__()
    assert lower_margin > 0

    census = {}
    for length in range(39, depth + 1):
        rows = [row for row in all_rows if len(row["word"]) == length]
        cut_count = sum(row["classification"] == "excluded" for row in rows)
        census[str(length)] = {"tested": len(rows), "cut": cut_count, "kept": len(rows) - cut_count}
    assert census == config["census"]
    cuts = {row["word"] for row in all_rows if row["classification"] == "excluded"}
    assert all(not any(word[i:] in cuts for i in range(1, len(word)-38)) for word in cuts)
    assert len(leaves) + sum(3**(depth-len(word)) for word in cuts) == len(roots)*3**(depth-38)
    largest = max(row["profile_upper_excess_e80"] for row in leaves)
    caps = {
        "inherited_complement": transport(complement, parent_pin, upper),
        "adaptive_cuts": transport(T + F(cut, scale), lower, upper),
        "depth44_frontier": transport(T + F(largest, scale), lower, upper),
    }
    margins = {name: score_report(bound, scale) for name, bound in caps.items()}
    assert max(margins.values()) < 0, margins
    survivors = [{"word": row["word"], "mirror": row["word"].translate(SWAP),
                  "tag_preimages": row["preimages"],
                  "mirror_tag_preimages": mirrored_preimages(row["preimages"], mirror)}
                 for row in leaves]
    assert all(set(row["tag_preimages"]) == {"10"} and set(row["mirror_tag_preimages"]) == {"4"}
               and len(row["tag_preimages"]["10"]) == len(row["mirror_tag_preimages"]["4"]) == 8
               for row in survivors)
    return {"open_eta_bracket": config["open_eta_bracket"], "width_exact": str(upper - lower),
            "witness_lower_excess_e80": lower_margin, "upper_excess_e80": margins,
            "census": census, "rows_sha256": digest, "survivors": survivors}


def main():
    if not __debug__:
        raise SystemExit("Run the certificate with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--refined", action="store_true", help="replay the narrower bracket and cover")
    modes.add_argument("--adaptive", action="store_true", help="replay the R525 depth-44 cover")
    args = parser.parse_args()
    audit_grid()
    config = json.loads((HERE / "inputs.json").read_text())
    native = run_path(str(HERE.parent / "ch39-folded-pell-native-language.py"))
    with (HERE / "inlets.txt").open() as inlets:
        baseline, leaves, complement_upper = replay(config, inlets, native, include_cover=True)
    report = json.dumps(baseline, indent=2) + "\n"
    assert sha256(report.encode()).hexdigest() == config["report_sha256"]
    if args.refined or args.adaptive:
        refinement = json.loads((HERE / "refined-inputs.json").read_text())
        refined, complement = refine(refinement, baseline, leaves, complement_upper,
                                     native["follow"], config["mirror"], include_cover=True)
        report = json.dumps(refined, indent=2) + "\n"
        if args.adaptive:
            inputs = json.loads((HERE / "adaptive-inputs.json").read_text())
            assert sha256(report.encode()).hexdigest() == inputs["parent_report_sha256"]
            advanced = adaptive(inputs, refined, complement, native["follow"], config["mirror"])
            report = json.dumps(advanced, indent=2) + "\n"
    print(report, end="")


if __name__ == "__main__":
    main()
