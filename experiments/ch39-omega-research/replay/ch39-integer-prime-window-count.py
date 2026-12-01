"""Combine certified rational enclosures of M(t) and S(t) at twelve heights."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
import re
import subprocess
import sys


# Exact heights and labels from ch39-prime-only-window-endpoints.py at 81a588da.
HEIGHTS = {
    "58850-2^-20": Fraction(61708697599, 1048576),
    "58850+2^-20": Fraction(61708697601, 1048576),
    "e1-": Fraction(7898843997425, 134217728),
    "e1+": Fraction(7898843997937, 134217728),
    "e2-": Fraction(15797746643271, 268435456),
    "e2+": Fraction(15797746643783, 268435456),
    "e3-": Fraction(31595677209597, 536870912),
    "e3+": Fraction(31595677211645, 536870912),
    "e4-": Fraction(63191588501641, 1073741824),
    "e4+": Fraction(63191588501769, 1073741824),
    "58854-2^-20": Fraction(61712891903, 1048576),
    "58854+2^-20": Fraction(61712891905, 1048576),
}
BRACKETS = (
    ("58850-2^-20", "58850+2^-20"),
    ("e1-", "e1+"),
    ("e2-", "e2+"),
    ("e3-", "e3+"),
    ("e4-", "e4+"),
    ("58854-2^-20", "58854+2^-20"),
)
WINDOWS = (("e1", "e2"), ("e3", "e4"))


def exact_integer(value, field):
    if type(value) is int:
        return value
    if isinstance(value, str) and re.fullmatch(r"[+-]?[0-9]+", value):
        return int(value)
    raise ValueError(f"{field} must be an integer or a decimal integer string")


def pair(value, field):
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError(f"{field} must be a two-element JSON array")
    return value


def rational_string(value, field):
    if not isinstance(value, str) or re.fullmatch(r"[+-]?[0-9]+(?:/[0-9]+)?", value) is None:
        raise ValueError(f"{field} must be an exact integer or fraction string")
    try:
        return Fraction(value)
    except ZeroDivisionError as exc:
        raise ValueError(f"{field} has a zero denominator") from exc


def theta_height(row):
    heights = []
    if "t" in row:
        value = row["t"]
        if isinstance(value, dict):
            heights.append(integer_ratio(value.get("numerator"), value.get("denominator")))
        else:
            heights.append(integer_ratio(*pair(value, "t")))
    for numerator, denominator in (("t_num", "t_den"), ("t_numerator", "t_denominator")):
        if numerator in row or denominator in row:
            heights.append(integer_ratio(row.get(numerator), row.get(denominator)))
    if not heights or any(height != heights[0] for height in heights):
        raise ValueError("missing or inconsistent t numerator and denominator")
    return heights[0]


def integer_ratio(numerator, denominator):
    numerator = exact_integer(numerator, "t numerator")
    denominator = exact_integer(denominator, "t denominator")
    if denominator <= 0:
        raise ValueError("t denominator must be positive")
    return Fraction(numerator, denominator)


def theta_interval(document, row):
    scale = exact_integer(row.get("m_scale", document.get("m_scale")), "m_scale")
    if scale <= 0:
        raise ValueError("m_scale must be a positive denominator")
    if "m_scale" in document and scale != exact_integer(document["m_scale"], "m_scale"):
        raise ValueError("row m_scale disagrees with document m_scale")
    return tuple(
        Fraction(exact_integer(bound, "m_interval bound"), scale)
        for bound in pair(row.get("m_interval"), "m_interval")
    )


def read_intervals(document, track):
    if not isinstance(document, dict) or not isinstance(document.get("endpoints"), list):
        raise ValueError(f"{track}: expected an object with an endpoints array")
    intervals = {}
    for row in document["endpoints"]:
        if not isinstance(row, dict):
            raise ValueError(f"{track}: each endpoint must be an object")
        label = row.get("label")
        if not isinstance(label, str) or label not in HEIGHTS:
            raise ValueError(f"{track}: unexpected endpoint label {label!r}")
        if label in intervals:
            raise ValueError(f"{track}: duplicate endpoint {label}")
        try:
            if track == "theta":
                height = theta_height(row)
                bounds = theta_interval(document, row)
            else:
                height = rational_string(row.get("t"), "t")
                bounds = tuple(
                    rational_string(bound, "S_interval bound")
                    for bound in pair(row.get("S_interval"), "S_interval")
                )
            if height != HEIGHTS[label]:
                raise ValueError(f"t is {height}, expected {HEIGHTS[label]}")
            if bounds[0] > bounds[1]:
                raise ValueError("interval lower bound exceeds upper bound")
        except ValueError as exc:
            raise ValueError(f"{track} {label}: {exc}") from exc
        intervals[label] = bounds
    missing = HEIGHTS.keys() - intervals.keys()
    if missing:
        raise ValueError(f"{track}: missing endpoints {', '.join(sorted(missing))}")
    return intervals


def unique_integer(lower, upper):
    first, last = ceil(lower), floor(upper)
    if first > last:
        raise ValueError("M + S interval contains no integer")
    if first < last:
        raise ValueError("M + S interval contains more than one integer")
    return first


def merge(theta, argument):
    m_intervals = read_intervals(theta, "theta")
    s_intervals = read_intervals(argument, "argument")
    endpoints = []
    counts = {}
    previous = 0
    for label, height in HEIGHTS.items():
        m_lower, m_upper = m_intervals[label]
        s_lower, s_upper = s_intervals[label]
        lower, upper = m_lower + s_lower, m_upper + s_upper
        try:
            count = unique_integer(lower, upper)
        except ValueError as exc:
            raise ValueError(f"{label}: {exc} in [{lower}, {upper}]") from exc
        if count < previous:
            raise ValueError(f"{label}: N(t)={count} falls below preceding count {previous}")
        endpoints.append({
            "label": label,
            "t": str(height),
            "M_interval": [str(m_lower), str(m_upper)],
            "S_interval": [str(s_lower), str(s_upper)],
            "count_interval": [str(lower), str(upper)],
            "N": count,
        })
        counts[label] = count
        previous = count

    brackets = []
    for lower, upper in BRACKETS:
        if counts[lower] != counts[upper]:
            raise ValueError(f"[{lower}, {upper}]: count changes from {counts[lower]} to {counts[upper]}")
        brackets.append({"bracket": [lower, upper], "zeros_with_multiplicity": 0})

    windows = []
    for left, right in WINDOWS:
        before, through = counts[left + "+"], counts[right + "-"]
        count = through - before
        sole_zero = {"index": through, "multiplicity": 1, "critical_line": True} if count == 1 else None
        windows.append({
            "closed_window": [left, right],
            "zeros_with_multiplicity": count,
            "first_index": before + 1 if count else None,
            "last_index": through if count else None,
            "sole_zero": sole_zero,
        })
    return {"endpoints": endpoints, "brackets": brackets, "windows": windows}


def json_object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON member {key!r}")
        result[key] = value
    return result


def invalid_constant(token):
    raise ValueError(f"invalid JSON constant {token}")


def merge_json(theta_bytes, argument_bytes):
    inputs = {}
    documents = {}
    for track, raw in (("theta", theta_bytes), ("argument", argument_bytes)):
        try:
            documents[track] = json.loads(
                raw, object_pairs_hook=json_object, parse_float=Fraction, parse_constant=invalid_constant,
            )
        except ValueError as exc:
            raise ValueError(f"{track}: {exc}") from exc
        inputs[track] = sha256(raw).hexdigest()
    return {"input_sha256": inputs, **merge(documents["theta"], documents["argument"])}


def compare(primary, recheck):
    for endpoint, other in zip(primary["endpoints"], recheck["endpoints"], strict=True):
        label = endpoint["label"]
        if endpoint["N"] != other["N"]:
            raise ValueError(f"{label}: derived counts disagree between runs")
        for field in ("M_interval", "S_interval"):
            lower, upper = map(Fraction, endpoint[field])
            other_lower, other_upper = map(Fraction, other[field])
            if max(lower, other_lower) > min(upper, other_upper):
                raise ValueError(f"{label}: {field} enclosures are disjoint between runs")
    return {"primary": primary, "recheck": recheck}


def run_producer(name, flags):
    script = Path(__file__).resolve().with_name(name)
    return subprocess.run(
        [sys.executable, "-B", str(script), *flags],
        cwd=script.parent, stdout=subprocess.PIPE, check=True,
    ).stdout


def run_both(theta_flags, argument_flags):
    theta_script = "ch39-integer-window-theta.py"
    argument_script = "ch39-integer-prime-window-argument.py"
    primary = merge_json(run_producer(theta_script, []), run_producer(argument_script, []))
    recheck = merge_json(run_producer(theta_script, theta_flags), run_producer(argument_script, argument_flags))
    return {
        "producer_arguments": {
            "primary": {"theta": [], "argument": []},
            "recheck": {"theta": theta_flags, "argument": argument_flags},
        },
        **compare(primary, recheck),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("inputs", metavar="JSON", type=Path, nargs="*", help="theta JSON, then argument JSON")
    parser.add_argument("--compare", type=Path, nargs=2, metavar=("THETA", "ARGUMENT"),
                        help="compare a second pair of saved enclosures")
    parser.add_argument("--run", action="store_true", help="run both sibling producers in two parameter sets")
    parser.add_argument("--theta-recheck-arg", action="append", metavar="ARG",
                        help="repeat with =ARG to replace the theta producer's default --recheck argument")
    parser.add_argument("--argument-recheck-arg", action="append", metavar="ARG",
                        help="repeat with =ARG to replace the argument producer's default --recheck argument")
    args = parser.parse_args()
    if args.run:
        if args.inputs or args.compare:
            parser.error("--run and saved JSON inputs are mutually exclusive")
    else:
        if len(args.inputs) != 2:
            parser.error("supply theta and argument JSON files, or use --run")
        if args.theta_recheck_arg or args.argument_recheck_arg:
            parser.error("producer arguments require --run")

    try:
        if args.run:
            result = run_both(args.theta_recheck_arg or ["--recheck"], args.argument_recheck_arg or ["--recheck"])
        else:
            result = merge_json(*(path.read_bytes() for path in args.inputs))
            if args.compare:
                result = compare(result, merge_json(*(path.read_bytes() for path in args.compare)))
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
