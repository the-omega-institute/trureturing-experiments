"""Certify roots of two finite Riemann–Siegel models, then score on public heights."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx


FORMAT = "ch39-first-saddle-corrected-gram-heights"
MODELS = ("corrected", "main_sum")
JOINT = (99596, 4194321)
BLOCK = range(131073, 131329)
SAMPLES = tuple(sorted((*JOINT, *BLOCK)))
WORD_SCALE = 2**40
GUARD_SCALE = 2**64
PRECISION = 160
SOURCE_COMMIT = "f0027eed1ad3e9e2908fd24b87e2ac4141cc1b6b"
SOURCE_HASHES = {
    "ch39-raw-mirror-forward-256-height-truth.json":
        "11097cb3e587040d8bd8fa4f87c4a695bd551bbbdad463cfd78d20b053331be1",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-99596-finite-height-word-gauge-separation.md":
        "ab2a99c13359079cfdce38fb0f9585d22dd130b3f215b8c1b5b1b70dca3bd147",
    "ch39-raw-mirror-finite-integer-secant.md":
        "e709610f117125a023c230d9e6c3cf61a525aa3a248cb7f4d6969bd5e1e21d57",
    "ch39-raw-mirror-enriched-4194305-reveal.json":
        "77f11c2b9507d2f2c4063175925c8c787faf3cc5f6dd80ecbd9820573257a4f2",
}
READOUT = "ch39-raw-mirror-enriched-4194305-forecast.py"
READOUT_HASH = "c69ebf5fc58bde0087a5aaea44fbbb773c1272e120a0bed6e065da05fdeddfcb"
BUNDLE_HASH = "989efb6e4f17c22319f5d5aba16c29bb705200549c639d4aa939b0bc539564c6"


def canonical(record):
    return (json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def integer(value):
    result = value.unique_fmpz()
    if result is None:
        raise ArithmeticError("expected a uniquely enclosed integer")
    return int(result)


def sign(value):
    return 1 if value > 0 else -1 if value < 0 else 0


def ticks(value, scale):
    return [integer((value.lower() * scale).floor()),
            integer((value.upper() * scale).ceil())]


def hull(tick_pair, scale):
    left, right = (arb(tick) / scale for tick in tick_pair)
    return left.union(right)


class Unresolved(ArithmeticError):
    pass


class Phase:
    def __init__(self):
        self.pi = arb.pi()
        self.log_pi = self.pi.log()
        self.two_pi = 2 * self.pi

    def theta(self, height):
        return acb(arb(1) / 4, height / 2).lgamma().imag - height * self.log_pi / 2

    def speed(self, height):
        return (acb(arb(1) / 4, height / 2).digamma().real - self.log_pi) / 2

    @lru_cache(maxsize=256)
    def gram_guard(self, index):
        # Arb proposes the guard. Check the two strict signs independently.
        guess = arb.gram_point(index)
        a, b = ticks(guess, GUARD_SCALE)
        left, right = arb(a - 1) / GUARD_SCALE, arb(b + 1) / GUARD_SCALE
        goal = index * self.pi
        if not self.theta(left) < goal < self.theta(right):
            raise Unresolved("gram_endpoint_sign")
        return left, right


@lru_cache(maxsize=1024)
def sum_term(k):
    number = arb(k)
    return number.log(), 2 / number.sqrt()


def saddle(phase, interval, cutoff, derivative):
    u = (interval / phase.two_pi).sqrt()
    p = u - cutoff
    # For r = 1/4 and 3/4, factor the common sine zero at p = r.
    # The two formulas agree on their overlapping domains.
    left = p.mid() <= arb(1) / 2
    r = arb(1 if left else 3) / 4
    d = p - r
    a = 2 * r - 1 + d
    x, y = 2 * d * a, 2 * d
    sinc_x, sinc_y = x.sinc_pi(), y.sinc_pi()
    if not sinc_y > 0:
        raise Unresolved("saddle_denominator")
    ratio = a * sinc_x / sinc_y
    parity = (-1 if left else 1) * (-1 if cutoff % 2 == 0 else 1)
    amplitude = parity / u.sqrt()
    if not derivative:
        return amplitude * ratio

    # sinc_pi(z) = integral_0^1 cos(pi*z*v) dv, so
    # |sinc_pi'(z)| <= pi^2 * |z| / 3 for real z, including z = 0.
    bound_x = arb(0, (phase.pi**2 * abs(x) / 3).upper())
    bound_y = arb(0, (phase.pi**2 * abs(y) / 3).upper())
    ratio_dp = ((sinc_x + a * bound_x * 2 * (d + a)) / sinc_y
                - ratio * 2 * bound_y / sinc_y)
    u_dt = 1 / (2 * phase.two_pi * u)
    return amplitude * (ratio_dp - ratio / (2 * u)) * u_dt


class Model:
    def __init__(self, phase, cutoff, corrected):
        self.phase, self.cutoff, self.corrected = phase, cutoff, corrected
        self.terms = [sum_term(k) for k in range(1, cutoff + 1)]

    @lru_cache(maxsize=128)
    def value(self, height):
        return self.evaluate(height, height, arb(0), None)

    def evaluate(self, interval, center, delta, speed):
        theta = self.phase.theta(center)
        total = arb(0)
        for log_k, weight in self.terms:
            angle = theta - center * log_k
            if speed is None:
                total += weight * angle.cos()
            else:
                slope = speed - log_k
                total -= weight * slope * (angle + delta * slope).sin()
        if self.corrected:
            total += saddle(self.phase, interval, self.cutoff, speed is not None)
        return total

    def slope(self, left, right):
        interval = left.union(right)
        center = (left + right) / 2
        return self.evaluate(interval, center, interval - center, self.phase.speed(interval))


def refine_root(model, bracket, inner, round_root):
    left, right, direction = bracket
    word = None
    for _ in range(80):
        if left > inner[0] and right < inner[1]:
            if not round_root:
                break
            proposed = integer((left * WORD_SCALE + arb(1) / 2).floor())
            if (left * (2 * WORD_SCALE) > 2 * proposed - 1
                    and right * (2 * WORD_SCALE) < 2 * proposed + 1):
                word = proposed
                break

        mid = (left + right) / 2
        # If the midpoint sign does not resolve, try the two quarter points.
        for point in (mid, (left + mid) / 2, (mid + right) / 2):
            side = sign(model.value(point))
            if side:
                break
        if not side:
            break
        if side == direction:
            right = point
        else:
            left = point

    if not (left > inner[0] and right < inner[1]):
        raise Unresolved("gram_endpoint_root")
    return {
        "direction": direction,
        "bracket_ticks_2^-64": [ticks(left, GUARD_SCALE)[0], ticks(right, GUARD_SCALE)[1]],
    }, word


def count_roots(model, outer, inner):
    # The closed intervals form a partition with shared endpoints. Each
    # accepted segment either excludes zero or is strictly monotone with
    # two certified endpoint signs.
    stack = [(*outer, 0)]
    roots = []
    leaves = 0
    while stack:
        left, right, depth = stack.pop()
        a, b = sign(model.value(left)), sign(model.value(right))
        slope = model.slope(left, right)
        if sign(slope) and a and b:
            leaves += 1
            if a != b:
                roots.append((left, right, b))
            continue

        mid = (left + right) / 2
        if sign(model.value(mid) + (left.union(right) - mid) * slope):
            leaves += 1
            continue
        if depth == 16:
            raise Unresolved("root_count_sign_or_monotonicity")
        stack.extend(((mid, right, depth + 1), (left, mid, depth + 1)))

    # Every outer root must lie strictly inside the true Gram box.
    refined = []
    word = None
    for bracket in roots:
        root, word = refine_root(model, bracket, inner, len(roots) == 1)
        refined.append(root)
    counts = {"up": sum(root["direction"] == 1 for root in refined),
              "down": sum(root["direction"] == -1 for root in refined)}
    endpoints = [sign(model.value(point)) for point in outer]
    if 0 in endpoints or 2 * (counts["up"] - counts["down"]) != endpoints[1] - endpoints[0]:
        raise Unresolved("signed_root_count_check")
    reason = None if word is not None else {
        0: "zero_roots", 1: "rounding_unresolved",
    }.get(len(roots), "multiple_roots")
    return {"word": word, "reason": reason, "signed_counts": counts,
            "outer_endpoint_signs": endpoints, "root_brackets": refined, "partition_leaves": leaves}

def null(reason):
    return {"word": None, "reason": reason, "signed_counts": None, "root_brackets": None}


def estimate(phase, n):
    row = {"n": n}
    try:
        a, b = phase.gram_guard(n - 2)
        c, d = phase.gram_guard(n - 1)
        row["gram_guards_ticks_2^-64"] = [
            [integer(x * GUARD_SCALE) for x in (a, b)],
            [integer(x * GUARD_SCALE) for x in (c, d)],
        ]
        if not a < b < c < d or not phase.speed(a.union(d)) > 0:
            raise Unresolved("gram_order_or_monotonicity")
        cutoff_balls = [(t / phase.two_pi).sqrt().floor() for t in (a, b, c, d)]
        cutoffs = [v.unique_fmpz() for v in cutoff_balls]
        row["cutoffs_at_guard_ticks"] = [int(k) if k is not None else None for k in cutoffs]
        if cutoffs[1] is not None and cutoffs[2] is not None and cutoffs[1] != cutoffs[2]:
            raise Unresolved("cutoff_change_in_gram_box")
        if cutoffs[0] is None or cutoffs[0] != cutoffs[3]:
            raise Unresolved("cutoff_at_gram_boundary_unresolved")
        cutoff = int(cutoffs[0])
    except Unresolved as error:
        row.update((mode, null(str(error))) for mode in MODELS)
        return row

    for mode in MODELS:
        model = Model(phase, cutoff, corrected=mode == "corrected")
        try:
            row[mode] = count_roots(model, (a, d), (b, c))
        except Unresolved as error:
            row[mode] = null(str(error))
        finally:
            model.value.cache_clear()
    return row


def estimates():
    phase = Phase()
    return {"format": FORMAT + "/estimates-v1", "fraction_bits": 40,
            "rows": [estimate(phase, n) for n in SAMPLES]}


def checked_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"frozen source SHA-256 mismatch: {path.name}")
    return data


def truth_data(source):
    blobs = {name: checked_bytes(source / name, digest)
             for name, digest in SOURCE_HASHES.items()}
    block = json.loads(blobs["ch39-raw-mirror-forward-256-height-truth.json"])
    assert block["fraction_bits"] == 40 and [r[0] for r in block["rows"]] == list(BLOCK)
    truth = {}
    for n, word, gauge, joint in block["rows"]:
        assert gauge is None and joint is None
        truth[n] = {"word": word, "height": hull([2 * word - 1, 2 * word + 1], 2 * WORD_SCALE)}

    guard = [1252427438599, 1252427438600]
    density = blobs["ch39-raw-mirror-gauge-density-at-99596.md"].decode()
    secant = blobs["ch39-raw-mirror-finite-integer-secant.md"].decode()
    assert f"| 99596 | {guard} | (99595, 99596)" in density
    assert "| 99596 | 实际 $\\gamma_n$ | 1 | $(3,0,2)$" in secant
    # The published difference to the smooth midpoint provides a finer
    # scoring-only enclosure than the original 2^-24 numbering guard.
    separation = blobs["ch39-99596-finite-height-word-gauge-separation.md"].decode()
    assert "(0.09075013891336,0.09075013891338)" in separation
    phase = Phase()
    left, right = arb(guard[0])/2**24 - arb(1), arb(guard[1])/2**24 + arb(1)
    target = (arb(99596) - arb(3) / 2) * phase.pi
    assert phase.theta(left) < target < phase.theta(right) and phase.speed(left.union(right)) > 0
    for _ in range(80):
        center = (left + right) / 2
        value = sign(phase.theta(center) - target)
        assert value
        if value < 0:
            left = center
        else:
            right = center
    height = left.union(right) + arb("0.09075013891336").union(arb("0.09075013891338"))
    assert arb(guard[0])/2**24 < height < arb(guard[1])/2**24
    truth[99596] = {"word": integer((height * WORD_SCALE + arb(1)/2).floor()),
                    "height": height, "labels": {"gauge": 1, "F1": 3, "joint": 1}}

    reveal = json.loads(blobs["ch39-raw-mirror-enriched-4194305-reveal.json"])
    row, = [r for r in reveal["rows"] if r["n"] == 4194321]
    zero = row["zero"]
    assert zero["hardy_Z_signs"] == [-1, 1] and zero["strip_counts"] == [4194320, 4194321]
    height = hull(zero["height_ticks_2^-100"], 2**100)
    assert integer((WORD_SCALE * height + arb(1) / 2).floor()) == zero["word"]
    truth[4194321] = {"word": zero["word"], "height": height,
                      "labels": {key: row["actual"][key] for key in ("gauge", "F1", "joint")}}
    return truth


def raw_readout(source):
    path = source / READOUT
    checked_bytes(path, READOUT_HASH)
    frozen = run_path(str(path))
    digest = sha256()
    for suffix in frozen["PINNED_READOUT_SOURCES"]:
        name = f"ch39-{suffix}.py"
        digest.update(name.encode("ascii") + b"\0" + sha256((source / name).read_bytes()).digest())
    if digest.hexdigest() != BUNDLE_HASH:
        raise ValueError("frozen gauge/magnetic readout bundle SHA-256 mismatch")
    return frozen["Readouts"](source)


def score_row(row, actual):
    n = row["n"]
    height = actual["height"]
    placement = "unresolved"
    if "gram_guards_ticks_2^-64" in row:
        left, right = row["gram_guards_ticks_2^-64"]
        if height > arb(left[1]) / GUARD_SCALE and height < arb(right[0]) / GUARD_SCALE:
            placement = "inside"
        elif height < arb(left[0]) / GUARD_SCALE or height > arb(right[1]) / GUARD_SCALE:
            placement = "outside"
    record = {"n": n, "truth_word": actual["word"], "truth_gram_placement": placement,
              "truth_height_bounds_e12": ticks(height, 10**12)}
    if "labels" in actual:
        record["actual_labels"] = actual["labels"]
    for mode in MODELS:
        candidate = row[mode]
        word = candidate["word"]
        stats = {"word": word, "reason": candidate["reason"],
                 "signed_counts": candidate["signed_counts"]}
        if word is not None:
            root, = candidate["root_brackets"]
            stats["signed_error_ticks"] = word - actual["word"]
            stats["word_minus_true_height_bounds_e12"] = ticks(arb(word) / WORD_SCALE - height, 10**12)
            stats["root_minus_true_height_bounds_e12"] = ticks(
                hull(root["bracket_ticks_2^-64"], GUARD_SCALE) - height, 10**12)
        record[mode] = stats
    return record


def loss(rows, mode):
    errors = [(abs(row[mode]["signed_error_ticks"]), row["n"])
              for row in rows if row[mode]["word"] is not None]
    maximum = max((error for error, _ in errors), default=None)
    return {"denominator": len(errors), "sum_abs_ticks": sum(error for error, _ in errors),
            "sum_squared_ticks": sum(error**2 for error, _ in errors), "max_abs_ticks": maximum,
            "max_abs_indices": [n for error, n in errors if error == maximum]}


def summarize(rows):
    paired = [row for row in rows if all(row[mode]["word"] is not None for mode in MODELS)]
    result = {
        "denominator": len(rows),
        "truth_gram_placement": dict(Counter(row["truth_gram_placement"] for row in rows)),
        "truth_outside_or_unresolved_indices": [row["n"] for row in rows
                                               if row["truth_gram_placement"] != "inside"],
    }
    for mode in MODELS:
        rows_by_reason = {}
        signed = Counter(up=0, down=0)
        for row in rows:
            stats = row[mode]
            rows_by_reason.setdefault(stats["reason"] or "decided", []).append(row["n"])
            signed.update(stats["signed_counts"] or {})
        result[mode] = {
            "outcome_counts": {reason: len(ns) for reason, ns in rows_by_reason.items()},
            "null_indices": {reason: ns for reason, ns in rows_by_reason.items() if reason != "decided"},
            "signed_root_totals": dict(signed), "word_loss": loss(rows, mode),
            "decided_outside_gram_indices": [row["n"] for row in rows
                                            if row["truth_gram_placement"] == "outside"
                                            and row[mode]["word"] is not None],
        }
    relation = Counter(corrected_closer=0, main_sum_closer=0, tie=0)
    for row in paired:
        a, b = (abs(row[mode]["signed_error_ticks"]) for mode in MODELS)
        relation["corrected_closer" if a < b else "main_sum_closer" if b < a else "tie"] += 1
    result["paired"] = {"denominator": len(paired), "comparison": dict(relation),
                        **{mode: loss(paired, mode) for mode in MODELS}}
    return result


def score(estimate_bytes, source, with_readout):
    forecast = json.loads(estimate_bytes)
    if (forecast["format"] != FORMAT + "/estimates-v1" or forecast["fraction_bits"] != 40
            or [row["n"] for row in forecast["rows"]] != list(SAMPLES)):
        raise ValueError("expected the estimate output for the fixed 258 indices")
    truth = truth_data(source)
    rows = [score_row(row, truth[row["n"]]) for row in forecast["rows"]]
    joint = [row for row in rows if row["n"] in JOINT]
    if with_readout:
        model = None
        for row in joint:
            for mode in MODELS:
                item = row[mode]
                item["estimated_labels"] = None
                if item["word"] is not None:
                    if model is None:
                        model = raw_readout(source)
                    item["estimated_labels"] = model.labels(item["word"])
    return {
        "format": FORMAT + "/score-v1", "fraction_bits": 40,
        "estimates_sha256": sha256(estimate_bytes).hexdigest(),
        "source_commit": SOURCE_COMMIT, "height_and_label_source_sha256": SOURCE_HASHES,
        "raw_readout_bundle_sha256": BUNDLE_HASH if with_readout else None,
        "summary": {"all": summarize(rows), "block": summarize([r for r in rows if r["n"] in BLOCK]),
                    "joint_examples": summarize(joint)},
        "rows": rows,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("estimate", help="construct the two estimates using indices only")
    scorer = commands.add_parser("score", help="read an estimate file and the frozen scoring sources")
    scorer.add_argument("estimates", type=Path)
    scorer.add_argument("--source-dir", type=Path, default=Path(__file__).resolve().parent)
    scorer.add_argument("--raw-labels", action="store_true", help="run the frozen model on decided joint words")
    args = parser.parse_args()
    ctx.prec, ctx.threads = PRECISION, 1
    output = (estimates() if args.command == "estimate"
              else score(args.estimates.read_bytes(), args.source_dir, args.raw_labels))
    sys.stdout.buffer.write(canonical(output))


if __name__ == "__main__":
    main()
