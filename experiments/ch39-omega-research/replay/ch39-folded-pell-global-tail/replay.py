#!/usr/bin/env python3
"""Replay the exact closed cover for the Pell accepted depth tail."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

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


def local_error(word, eta):
    """Score discrepancy from the pure guide at any matched R in R_WINDOW."""
    c = I.make(1-eta)
    e = (1-c)/(1+c)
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


def score_report(score):
    return ((score - T) * REPORT).__ceil__()


def transport(value, source, target):
    """Integrated matched-ratio log decay using exp(d) >= 1+d."""
    assert ALPHA <= source <= target <= CEILING
    d = F(2, 5) * (target / (2 - target) - source / (2 - source))
    return value / (1 + d)


def checked_guide(word, eta, inlet):
    r, score, slope, _ = guide_score(word, I.make(inlet), eta)
    r_lo, r_hi = endpoints(r)
    assert F(3, 4) <= r_lo <= r_hi <= F(4, 3)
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


def replay_stage(eta, depth, roots, inlets, follow, mirror):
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
            inlet = F(int(next(inlets)), GRID)
            assert F(1, 2) < inlet < 2
            low, high = checked_guide(word, eta, inlet)
            error = local_error(word, eta)
            upper_report = score_report(high + error)
            if upper_report < 0:
                decision = "excluded"
            elif len(word) < depth:
                decision = "split"
                pending.extend(row + word for row in ROWS)
            else:
                decision = "survives"
                leaves.append(node)
            node.update(preimages=adm,
                        transfer_upper_e50=(error * REPORT).__ceil__(),
                        guide_lower_excess_e50=((low - T) * REPORT).__floor__(),
                        guide_upper_excess_e50=score_report(high),
                        profile_upper_excess_e50=upper_report,
                        guide_compensated_inlet=str(inlet))
        node["classification"] = decision
        counts[decision] += 1
    ordered_rows = [nodes[word] for word in sorted(nodes)]
    canonical = json.dumps(ordered_rows, sort_keys=True, separators=(",", ":")).encode()
    return sorted(leaves, key=lambda row: row["word"]), dict(counts), sha256(canonical).hexdigest()


def checked_witness(follow, mirror, eta, witness):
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
    guide_lower, _ = checked_guide(guide, eta, F(witness["inlet"]))
    centers = guide.count("3")
    error = 5 * F(5, 8)**(len(guide) - centers) * F(17, 40)**centers
    margin = ((guide_lower - error - T) * REPORT).__floor__()
    assert margin == witness["lower_excess_e50"] > 0
    return margin, error


def replay(config, inlets, native):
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
    for stage in config["stages"]:
        eta, depth = F(stage["eta"]), stage["depth"]
        assert prior_eta <= eta < CEILING
        roots = [leaf["word"] for leaf in leaves
                 if transport(T + F(leaf["profile_upper_excess_e50"], REPORT),
                              prior_eta, eta) >= T]
        skipped = len(leaves) - len(roots)
        if not stages:
            roots = ["132"]
        leaves, counts, digest = replay_stage(eta, depth, roots, inlets, follow, mirror)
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
    goal_e = eta / (2 - eta) + F(5, 2) * F(largest, REPORT) / T
    upper = F(((2 * goal_e / (1 + goal_e)) * 10**45).__ceil__() + 1, 10**45)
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
    return {"open_eta_bracket": [decimal(eta), decimal(upper)],
            "witness_lower_excess_e50": witness_margin,
            "upper_excess_on_eligible_cylinders_e50": upper_margin,
            "guide_inlet": witness["inlet"], "guide_transfer": str(witness_error),
            "witness_period": witness["period"], "witness_suffix": witness["suffix"],
            "witness_entry": witness["entry"], "witness_prefix": witness["prefix"],
            "stages": stages, "common_suffix": [common, common.translate(SWAP)],
            "survivors": survivors, "overlap": overlap}


def main():
    if not __debug__:
        raise SystemExit("Run the certificate with Python assertions enabled.")
    audit_grid()
    config = json.loads((HERE / "inputs.json").read_text())
    native = run_path(str(HERE.parent / "ch39-folded-pell-native-language.py"))
    with (HERE / "inlets.txt").open() as inlets:
        report = json.dumps(replay(config, inlets, native), indent=2) + "\n"
    assert sha256(report.encode()).hexdigest() == config["report_sha256"]
    print(report, end="")


if __name__ == "__main__":
    main()
