"""Freeze three blind height estimates and score separately supplied readouts."""

from argparse import ArgumentParser
import ast
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import pack
import sys


ROOT = Path(__file__).resolve().parent
INDICES = range(131073, 131329)
MODELS = ("g", "H", "R")
LABELS = ("window", "joint")
FRACTION_BITS = 40
SCALE = 1 << FRACTION_BITS
BASELINE = "b50192c213f2c32407f346ef058373eb3522fc81"
FORMAT = "ch39-raw-mirror-forward-256"
IDENTITY = {
    "baseline": BASELINE,
    "reference": 35,
    "feedback": 1,
    "fraction_bits": FRACTION_BITS,
}
HEIGHT_SOURCES = {
    "ch39-smooth-count-gauge-control.py": "e53ccabf58bc339bce544cdce878c4e31757e6f1793950d8fb121b79dc2ba9b0",
    "ch39-first-prime-height-correction.py": "80e92d440494fdaf1377f569d57f1977bea40d16054310b8d26746c42cf00719",
}
WORDS_SHA256 = "e83be68fde680514a0a33184e55a1b417071244cdf8469fb3f0661ef26213293"


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def height_definitions(filename, names, **bindings):
    # These pinned modules eagerly load unrelated replays. Compile only the
    # named, audited formula definitions with their arithmetic dependencies.
    path = ROOT / filename
    source = path.read_bytes()
    require(sha256(source).hexdigest() == HEIGHT_SOURCES[filename], f"source changed: {filename}")
    tree = ast.parse(source, filename=filename)
    definitions = [
        node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    require(sorted(node.name for node in definitions) == sorted(names), f"missing formula: {filename}")
    scope = {"__builtins__": {"int": int, "range": range, "sum": sum}, **bindings}
    exec(compile(ast.Module(body=definitions, type_ignores=[]), filename, "exec"), scope)
    return tuple(scope[name] for name in names)


def pack_words(rows):
    return b"".join(pack(">QQQ", *row[1:]) for row in rows)


def quantize(height, index, model):
    word = (height*SCALE + 0.5).floor().unique_fmpz()
    require(word is not None, f"rounding cell unresolved at {index}, {model}")
    return int(word)


def forecast(precision=256):
    from flint import acb, arb, ctx, fmpz

    ctx.threads = 1
    smooth, = height_definitions("ch39-smooth-count-gauge-control.py", ("smooth",), arb=arb, acb=acb)
    leading, corrected = height_definitions(
        "ch39-first-prime-height-correction.py", ("leading", "corrected"),
        arb=arb, acb=acb, control={"smooth": smooth},
    )

    with ctx.workprec(precision):
        log_pi, log_two = arb.pi().log(), arb(2).log()
        short_sums = {}
        rows = []
        for n in INDICES:
            midpoint = smooth(n)
            power = (midpoint.log()/log_two).floor().unique_fmpz()
            require(power is not None, f"dyadic height block unresolved at {n}")
            block = 1 << int(power)
            require(block < midpoint < 2*block, f"height block boundary at {n}")
            if block not in short_sums:
                log_t = arb(block).log()
                cutoff = (log_t / log_t.log()**2).exp()
                largest = cutoff.floor().unique_fmpz()
                require(largest is not None, f"short-prime cutoff unresolved in block {block}")
                primes = [p for p in range(2, int(largest)+1) if fmpz(p).is_prime()]
                short_sums[block] = primes, [(arb(p).log(), arb(p).sqrt()) for p in primes]
            _, terms = short_sums[block]
            derivative = (acb(arb(1)/4, midpoint/2).digamma().real-log_pi)/2
            require(derivative > 0, f"midpoint derivative unresolved at {n}")
            short = midpoint + sum((midpoint*log_p).sin()/sqrt_p for log_p, sqrt_p in terms)/derivative
            secant = corrected(n, leading)
            heights = zip(MODELS, (midpoint, short, secant), strict=True)
            rows.append([n, *(quantize(height, n, mode) for mode, height in heights)])

    packed = pack_words(rows)
    digest = sha256(packed).hexdigest()
    require(digest == WORDS_SHA256, "height words differ from the commitment")
    record = {
        **IDENTITY,
        "format": f"{FORMAT}/forecast-v1",
        "models": list(MODELS),
        "height_sources_sha256": HEIGHT_SOURCES,
        "short_primes_by_T": {str(block): primes for block, (primes, _) in short_sums.items()},
        "words_sha256": digest,
        "rows": rows,
    }
    return record, packed


def unique_object(items):
    result = {}
    for key, value in items:
        require(key not in result, f"duplicate JSON key: {key}")
        result[key] = value
    return result


def bad_constant(value):
    raise ValueError(f"non-finite JSON constant: {value}")


def load_rows(path, kind, row_length):
    record = json.loads(
        path.read_bytes(), object_pairs_hook=unique_object, parse_constant=bad_constant
    )
    require(type(record) is dict, f"expected JSON object in {path}")
    require(record.get("format") == f"{FORMAT}/{kind}-v1", f"unexpected format in {path}")
    for name, value in IDENTITY.items():
        supplied = record.get(name)
        require(type(supplied) is type(value) and supplied == value, f"{name} mismatch in {path}")
    rows = record.get("rows")
    require(type(rows) is list and len(rows) == len(INDICES), f"expected 256 rows in {path}")
    for index, row in zip(INDICES, rows, strict=True):
        require(type(row) is list and len(row) == row_length, f"bad row for {index} in {path}")
        require(type(row[0]) is int and row[0] == index, f"expected index {index} in {path}")
    return record, rows


def valid_word(word):
    return type(word) is int and 0 < word < 1 << 64


def read_labels(pair, index):
    require(type(pair) is list and len(pair) == 2, f"expected a label pair at {index}")
    window, joint = pair
    for label in pair:
        require(label is None or (type(label) is int and label in (0, 1)), f"bad label at {index}")
    require(window != 0 or joint == 0, f"excluded window implies excluded joint event at {index}")
    require(window is not None or joint is None, f"joint requires a window decision at {index}")
    return window, joint


def bitmaps(labels):
    positive = bytearray(len(INDICES)//8)
    decided = bytearray(len(positive))
    for offset, label in enumerate(labels):
        byte, bit = divmod(offset, 8)
        if label is not None:
            decided[byte] |= 128 >> bit
        if label == 1:
            positive[byte] |= 128 >> bit
    return {"positive": positive.hex(), "decided": decided.hex()}


def score_labels(predicted, actual):
    pairs = Counter(zip(predicted, actual, strict=True))
    counts = {"tp": pairs[1, 1], "fp": pairs[1, 0], "fn": pairs[0, 1], "tn": pairs[0, 0]}
    return {
        **counts,
        "both_decided": sum(counts.values()),
        "prediction_unresolved": predicted.count(None),
        "actual_unresolved": actual.count(None),
        "either_unresolved": len(INDICES)-sum(counts.values()),
        "predicted_bitmaps": bitmaps(predicted),
        "actual_bitmaps": bitmaps(actual),
    }


def score(forecast_path, truth_path, readout_path):
    frozen, forecasts = load_rows(forecast_path, "forecast", 4)
    require(frozen.get("models") == list(MODELS), "forecast model order changed")
    require(all(valid_word(word) for row in forecasts for word in row[1:]), "bad forecast height word")
    digest = sha256(pack_words(forecasts)).hexdigest()
    require(digest == frozen.get("words_sha256") == WORDS_SHA256, "forecast commitment mismatch")

    _, truth = load_rows(truth_path, "truth", 4)
    require(all(valid_word(row[1]) for row in truth), "bad true height word")
    actual_labels = [read_labels(row[2:], row[0]) for row in truth]
    errors = {
        mode: [abs(row[col]-actual[1]) for row, actual in zip(forecasts, truth, strict=True)]
        for col, mode in enumerate(MODELS, 1)
    }
    heights = {}
    for mode, distances in errors.items():
        maximum = max(distances)
        heights[mode] = {
            "sum_absolute_error_ticks": sum(distances),
            "sum_squared_error_ticks2": sum(error**2 for error in distances),
            "maximum_absolute_error_ticks": maximum,
            "maximum_indices": [n for n, error in zip(INDICES, distances, strict=True) if error == maximum],
            "continuous_sum_squared_error_ticks2_bounds": [
                sum(max(0, error-1)**2 for error in distances),
                sum((error+1)**2 for error in distances),
            ],
        }

    comparisons = {}
    for left, right in combinations(MODELS, 2):
        paired = list(zip(errors[left], errors[right], strict=True))
        comparisons[f"{left}/{right}"] = {
            "left_closer": sum(u < v for u, v in paired),
            "equal": sum(u == v for u, v in paired),
            "right_closer": sum(u > v for u, v in paired),
        }
    result = {
        **IDENTITY,
        "format": f"{FORMAT}/scores-v1",
        "words_sha256": digest,
        "count": len(INDICES),
        "height_scores": heights,
        "pairwise_absolute_error": comparisons,
    }

    if readout_path is not None:
        readout, rows = load_rows(readout_path, "readout", 4)
        require(readout.get("words_sha256") == digest, "readout commitment mismatch")
        require(readout.get("models") == list(MODELS), "readout model order changed")
        predictions = [[read_labels(pair, row[0]) for pair in row[1:]] for row in rows]
        result["label_scores"] = {
            name: {
                mode: score_labels([row[m][j] for row in predictions], [row[j] for row in actual_labels])
                for m, mode in enumerate(MODELS)
            }
            for j, name in enumerate(LABELS)
        }
    return result


def main():
    if not __debug__:
        raise SystemExit("Arb replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prediction = commands.add_parser("forecast", help="generate the fixed 256-row forecast")
    prediction.add_argument("--binary", action="store_true", help="emit the packed height words")
    scoring = commands.add_parser("score", help="score independently supplied post-publication inputs")
    scoring.add_argument("forecast_path", type=Path)
    scoring.add_argument("truth_path", type=Path)
    scoring.add_argument("--readout", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "forecast":
            record, words = forecast()
            if args.binary:
                sys.stdout.buffer.write(words)
                return
        else:
            record = score(args.forecast_path, args.truth_path, args.readout)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    print(json.dumps(record, allow_nan=False, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
