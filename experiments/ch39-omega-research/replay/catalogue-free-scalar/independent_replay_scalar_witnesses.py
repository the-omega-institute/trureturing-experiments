"""Portable, read-only mathematical replay of the sibling scalar witnesses.

No producer is imported. This checks exact values and declared source identities;
it does not authenticate a host run, test log, process, or resource policy.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import gcd
import hashlib
import json

ROOT = Path(__file__).resolve().parent
PRODUCER_SHA256 = {
    "scalar_intervals.py": "057a08dbbd461cce633b804ab9845ec1012fad496c2be251685b20e4f60cbda5",
    "write_witnesses.py": "536f759f5f6f79bee29b94095d23797af6055a8be18dd72dd2bea0fbc9b2f4b4",
}
REFERENCE_FIELDS = ("arithmeticU2", "completeCorrectionU2", "log2", "pi", "sqrt2")
REFERENCE_VALUES_SHA256 = "35535ab3adfe5edfd3984d131e074cb21cda32d0dd1534c669083acea5a9ca56"
COUNTS = {"hexRationals": 0, "decimalEndpoints": 0, "stagesReconstructed": 0}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def check_ratio(obj):
    need(type(obj) is dict and set(obj) == {"num_hex", "den_hex"}, "ratio schema")
    ntext, dtext = obj["num_hex"], obj["den_hex"]
    need(type(ntext) is str and type(dtext) is str, "hex strings")
    numerator, denominator = int(ntext, 16), int(dtext, 16)
    need(ntext == hex(numerator) and dtext == hex(denominator), "canonical signed hex")
    need(denominator > 0 and gcd(abs(numerator), denominator) == 1, "reduced ratio")
    COUNTS["hexRationals"] += 1
    return Q(numerator, denominator)


def decimal_text(value, upper):
    scale = 10**12
    floor = value.numerator * scale // value.denominator
    integer = floor + (1 if upper and Q(floor, scale) < value else 0)
    sign = "-" if integer < 0 else ""
    integer = abs(integer)
    return sign + str(integer // scale) + "." + str(integer % scale).zfill(12)


def check_box(saved, calculated):
    need(set(saved) == {"lower", "upper", "width", "outwardDecimalRational"}, "box schema")
    low, high = calculated
    need(low <= high, "calculated interval order")
    need(check_ratio(saved["lower"]) == low, "lower exact endpoint")
    need(check_ratio(saved["upper"]) == high, "upper exact endpoint")
    need(check_ratio(saved["width"]) == high - low, "exact width")
    display = saved["outwardDecimalRational"]
    need(display == [decimal_text(low, False), decimal_text(high, True)], "outward strings")
    dl, dh = map(Q, display)
    unit = Q(1, 10**12)
    need(dl <= low < dl + unit and dh - unit < high <= dh, "tight outward rational grid")
    COUNTS["decimalEndpoints"] += 2


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def times(scalar, interval):
    endpoints = [scalar * v for v in interval]
    return min(endpoints), max(endpoints)


def quotient(a, b):
    need(0 < b[0] <= b[1], "positive reciprocal interval")
    corners = [v / d for v in a for d in b]
    return min(corners), max(corners)


def basic_log(value, terms):
    need(1 <= value <= 2 and terms >= 1, "basic log domain")
    z = (value - 1) / (value + 1)
    # Explicit powers/sum, independent of the prototype's running-power recurrence.
    lower = 2 * sum((z**(2*j + 1) / (2*j + 1) for j in range(terms)), Q(0))
    error = 2 * z**(2*terms + 1) / ((2*terms + 1) * (1 - z*z))
    return lower, lower + error


def logarithm(value, terms):
    need(value > 0, "log domain")
    # Exact bit-length range reduction, rather than repeated doubling/halving.
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    power_two = Q(2**exponent) if exponent >= 0 else Q(1, 2**(-exponent))
    reduced = value / power_two
    if reduced < 1:
        exponent -= 1
        reduced *= 2
    elif reduced >= 2:
        exponent += 1
        reduced /= 2
    need(1 <= reduced < 2, "dyadic reduction")
    return plus(times(exponent, basic_log(Q(2), terms)), basic_log(reduced, terms))


def prime_powers(x):
    limit = x.numerator // x.denominator
    # Enumerate primes first by all smaller trial divisors, then generate powers.
    primes = [p for p in range(2, limit + 1)
              if all(p % d for d in range(2, p))]
    rows = []
    for prime in primes:
        power = prime
        while power <= limit:
            rows.append((power, prime, x / power - 1))
            power *= prime
    return sorted(rows)


def square_grid(x, grid):
    # Integer binary search against x directly; no isqrt/floor-square-root helper.
    target = x.numerator * grid * grid
    denominator = x.denominator
    lower, upper = 0, target // denominator + 1
    while lower + 1 < upper:
        middle = (lower + upper) // 2
        if middle * middle * denominator <= target:
            lower = middle
        else:
            upper = middle
    low, high = Q(lower, grid), Q(lower + 1, grid)
    need(1 <= low and low*low <= x < high*high, "sqrt grid exact inequalities")
    return low, high


def calculate(x, rows, stage):
    r = 2**stage
    two = basic_log(Q(2), r)
    harmonic = sum((Q(1, j) for j in range(1, r + 1)), Q(0))
    gamma = (harmonic - stage * two[1] - Q(1, 2*r),
             harmonic - stage * two[0] - Q(1, 2*(r+1)))
    prime_sum = (Q(0), Q(0))
    for _, prime, weight in rows:
        need(weight >= 0, "finite prime-power coefficient")
        prime_sum = plus(prime_sum, times(weight, logarithm(Q(prime), r)))
    u = plus(minus(prime_sum, times(x, logarithm(x, r))),
             times(x, plus((Q(1), Q(1)), gamma)))
    pilow = 4 * sum((Q((-1)**j, 2*j + 1) for j in range(2*r)), Q(0))
    pihigh = pilow + Q(4, 4*r + 1)
    need(1 < pilow/2 <= pihigh/2 < 2, "variable pi range")
    logpi_low = basic_log(pilow/2, r)
    logpi_high = basic_log(pihigh/2, r)
    logtwo_pi = (2*two[0] + logpi_low[0], 2*two[1] + logpi_high[1])
    q = 1 / (x*x)
    trivial_low = sum((q**j / (2*j*(2*j+1)) for j in range(1, r+1)), Q(0))
    trivial_high = trivial_low + q**(r+1) / ((1-q)*2*(r+1)*(2*r+3))
    correction = minus(logtwo_pi, (trivial_low, trivial_high))
    root = square_grid(x, r)
    trace = quotient(minus(u, correction), root)
    COUNTS["stagesReconstructed"] += 1
    return {"U": u, "trace": trace, "correction": correction, "sqrt": root}


def input_hashes():
    """Bind fixed producers, but permit a new witness UTC and content hash."""
    hashes = {name: digest(ROOT / name) for name in
              ("scalar_intervals.py", "write_witnesses.py", "reference.json", "witnesses.json")}
    for name, expected in PRODUCER_SHA256.items():
        need(hashes[name] == expected, "fixed producer source: " + name)
    return hashes


def references():
    ref = load(ROOT / "reference.json")
    need(ref.get("schema") == "omega.scalar-value.portable-reference.v1", "reference schema")
    values = {}
    for name in REFERENCE_FIELDS:
        pair = ref[name]
        need(type(pair) is list and len(pair) == 2
             and all(type(v) is str for v in pair), "exact reference pair: " + name)
        values[name] = pair
    canonical = json.dumps(values, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    need(hashlib.sha256(canonical.encode("ascii")).hexdigest() == REFERENCE_VALUES_SHA256,
         "retained mathematical reference values")
    lo, hi = basic_log(Q(2), 8)
    rl, rh = map(Q, ref["log2"])
    need(lo <= rl <= rh <= hi, "independent log8 contains log reference")
    pi2 = 4 * sum((Q((-1)**j, 2*j+1) for j in range(4)), Q(0))
    pl, ph = map(Q, ref["pi"])
    need(pi2 <= pl < ph <= pi2 + Q(4, 9), "independent pi2 contains reference")
    sl, sh = map(Q, ref["sqrt2"])
    need(0 < sl and sl*sl <= 2 < sh*sh, "sqrt reference witness")
    return ref


def main():
    before = input_hashes()
    ref = references()
    witnesses = load(ROOT / "witnesses.json")
    need(type(witnesses) is dict
         and witnesses["schema"] == "omega.catalogue-free-value.four-executed-witnesses.v1",
         "witness schema")
    need(witnesses["moduleSHA256"] == PRODUCER_SHA256["scalar_intervals.py"]
         and witnesses["writerSHA256"] == PRODUCER_SHA256["write_witnesses.py"],
         "witness declared producer identities")
    need(witnesses["algorithmInstancesRun"] == 4
         and witnesses["nativeCliCountContribution"] == 0
         and witnesses["newFlintOperation"] is False, "witness declared scope")
    # These fields describe the writer's recorded run; mathematical replay does
    # not certify that execution. In particular, UTC is not a fixed input hash.
    need(type(witnesses["utc"]) is str and witnesses["utc"], "recorded witness UTC")
    flags = witnesses["pythonFlags"]
    need(type(flags) is dict and set(flags) == {"isolated", "optimize"}
         and type(flags["isolated"]) is int and flags["isolated"] in (0, 1)
         and type(flags["optimize"]) is int and flags["optimize"] in (0, 1, 2),
         "recorded Python flag schema")
    cases = witnesses["cases"]
    need(type(cases) is list and [c["X"] for c in cases] == ["3/2", "2", "9/4", "4"],
         "four selected rational inputs")
    summaries = []
    for case in cases:
        need(type(case["epsilon"]) is str, "exact rational epsilon")
        x, epsilon = Q(case["X"]), Q(case["epsilon"])
        need(epsilon == Q(1, 100)
             and type(case["maxStage"]) is int and case["maxStage"] == 6
             and type(case["maxFloor"]) is int and case["maxFloor"] == 64,
             "declared caller limits")
        need(x > 1 and x.numerator // x.denominator <= case["maxFloor"], "admitted floor")
        rows = prime_powers(x)
        saved = case["primePowerWeights"]
        need(type(saved) is list
             and all(type(row) is dict and set(row) == {"n", "prime", "weight"}
                     and type(row["n"]) is int and type(row["prime"]) is int for row in saved),
             "prime-power row schema")
        need([(row["n"], row["prime"]) for row in saved] == [(n, p) for n, p, _ in rows],
             "primes-then-powers list")
        need([check_ratio(row["weight"]) for row in saved] == [w for _, _, w in rows],
             "prime-power weights")
        chosen = None
        for stage in range(1, case["maxStage"] + 1):
            boxes = calculate(x, rows, stage)
            if max(boxes[name][1] - boxes[name][0] for name in ("U", "trace")) <= epsilon:
                chosen = stage
                break
        need(chosen is not None and type(case["stage"]) is int and chosen == case["stage"]
             and case["converged"] is True and case["status"] == "converged",
             "first passing stage and convergence")
        for name in ("U", "trace", "correction", "sqrt"):
            check_box(case[name], boxes[name])
        if x == 2:
            ul, uh = map(Q, ref["arithmeticU2"])
            cl, ch = map(Q, ref["completeCorrectionU2"])
            sl, sh = map(Q, ref["sqrt2"])
            need(boxes["U"][0] <= ul <= uh <= boxes["U"][1], "independent U2 reference")
            need(boxes["correction"][0] <= cl <= ch <= boxes["correction"][1],
                 "complete correction reference")
            reftrace = quotient((ul-ch, uh-cl), (sl, sh))
            need(boxes["trace"][0] <= reftrace[0] <= reftrace[1] <= boxes["trace"][1],
                 "trace reference")
        summaries.append({"X": case["X"], "stage": chosen,
                          "U": case["U"]["outwardDecimalRational"],
                          "trace": case["trace"]["outwardDecimalRational"]})
    need(COUNTS == {"hexRationals": 53, "decimalEndpoints": 32, "stagesReconstructed": 20},
         "complete mathematical replay counts")
    need(input_hashes() == before, "inputs unchanged during read-only replay")
    print(json.dumps({
        "schema": "omega.scalar-value.portable-mathematical-replay.v1",
        "status": "PASS_CONDITIONAL_PAPER_NUMERICAL_REPLAY",
        "replayerSHA256": digest(Path(__file__)),
        "inputSHA256": before,
        "witnessesSHA256": before["witnesses.json"],
        "fixedProducerHashesVerified": len(PRODUCER_SHA256),
        "referenceValuesSHA256": REFERENCE_VALUES_SHA256,
        "referenceFieldsChecked": len(REFERENCE_FIELDS),
        "casesReplayed": len(cases),
        "counts": COUNTS,
        "cases": summaries,
        "recordedWitnessMetadata": {"utc": witnesses["utc"], "pythonFlags": flags},
        "scope": "Read-only exact rational reconstruction under the stated PAPER/source contracts. "
                 "Host execution, test results and resource limits are not authenticated here. "
                 "No producer import, zero catalogue, preparation or native/kernel claim.",
    }, ensure_ascii=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
