"""Rational certificates for the dyadic duration bands and loss comparison."""
from argparse import ArgumentParser
from collections import namedtuple
from fractions import Fraction
from hashlib import sha1, sha256
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIGINALS = HERE / "originals"
R639 = ORIGINALS / "r639"
AUDIT = R639 / "pell-shortest-audit"
JET_INPUTS = AUDIT / "inputs/r638/pell-native-shortest/inputs"
LOSS_BOUNDS = ORIGINALS / "r636/c39-loss-bounds"
ETA = Fraction(1, 2**30)
Q = 617_792_545
SIGN = {"0": 1, "1": -1, "2": 0}
Summary = namedtuple("Summary", "length centers first last lag")
EMPTY = Summary(0, 0, 0, 0, 0)


def read(path):
    return json.loads(path.read_bytes())


def check_provenance():
    provenance = read(HERE / "provenance.json")
    retained = provenance["retained"]
    assert {str(path.relative_to(ORIGINALS)) for path in ORIGINALS.rglob("*")
            if path.is_file()} == set(retained)
    for name, record in retained.items():
        assert sha256((ORIGINALS / name).read_bytes()).hexdigest() == record["sha256"], name
    model = (AUDIT / "inputs/pinned-model.lean").read_bytes()
    header = f"blob {len(model)}\0".encode()
    assert sha1(header + model).hexdigest() == provenance["model"]["blob"]
    assert model == (JET_INPUTS / "pinned.lean").read_bytes()
    assert model == (LOSS_BOUNDS / "workspace/inputs/pinned.lean").read_bytes()
    assert (LOSS_BOUNDS / "workspace/jets/stdout").read_bytes() == (
        JET_INPUTS / "C39-jets/stdout").read_bytes()

    batch = read(R639 / "batch/batch-report.json")
    assert batch["all_workers_waited"] and not batch["interrupted"]
    assert (R639 / "batch/batch.exit").read_text().strip() == "0"
    worker = next(item for item in batch["resolved_manifest"]["workers"]
                  if Path(item["work_target"]).name == "pell-shortest-audit")
    receipt = R639 / "receipts" / worker["flight_id"]
    status = read(receipt / "status.json")
    assert status["status"] == "COMPLETE" and status["carrier_exit"] == 0
    assert (receipt / "carrier.exit").read_text().strip() == "0"
    assert (receipt / "completion.sentinel").read_text().strip() == "complete"
    assert (receipt / "result.json").read_bytes() == (AUDIT / "result.prepared.json").read_bytes()
    result = read(receipt / "result.json")
    assert set(result) == {"conclusion", "log_ref"}
    assert isinstance(result["conclusion"], dict)
    assert result["log_ref"] == status["log_refs"]["stdout"]
    return model.decode(), len(retained), result["conclusion"]["dyadic_phase_bands"]["bands"]


def log1p_interval(x):
    """Odd and even partial sums of the alternating logarithm series."""
    assert 0 < x < 1
    lower = sum((-1)**(i+1)*x**i/i for i in range(1, 97))
    return lower, lower + x**97/97


def concatenate(left, right):
    if not left.length:
        return right
    if not right.length:
        return left
    return Summary(left.length + right.length, left.centers + right.centers,
                   left.first, right.last, left.lag + left.last*right.first + right.lag)


def summarize(rows):
    result = EMPTY
    for row in rows:
        result = concatenate(result, Summary(1, int(row == "2"), SIGN[row], SIGN[row], 0))
    return result


def repeat(block, count):
    assert count >= 0
    result = EMPTY
    while count:
        if count % 2:
            result = concatenate(result, block)
        block = concatenate(block, block)
        count //= 2
    return result


def native_blocks(source):
    native = run_path(str(JET_INPUTS / "r623_audit.py"))
    graph = native["Native"](source)
    identity = native["I2"]
    a, f = (0, 10), (1, 26)
    assert graph.trace(a) == (identity, "00")
    assert graph.trace(f) == (identity, "10")
    start, first = graph.trace((11,))
    assert first == "2" and graph.trace(a, start) == (start, "22")
    assert graph.trace((16,), start) == (identity, "0")
    return graph


def witness(graph, band, extra_f=0):
    result = EMPTY
    for count in band["clusters"]:
        assert count > 0 and count % 2 == 1
        cluster = concatenate(repeat(summarize("2"), count), summarize("0"))
        result = concatenate(result, cluster)
    result = concatenate(result, repeat(summarize("00"), band["A_pairs"] - extra_f))
    result = concatenate(result, repeat(summarize("10"), band["F_pairs"] + extra_f))
    addresses = (0,)*3 + (8,)*band["attachment_repeat"] + (1, 37)
    product, rows = graph.trace(addresses)
    assert product in graph.positive and rows == band["attachment_rows"]
    for degree in (38, 39):
        jets = read(JET_INPUTS / f"C{degree}-jets/stdout")
        assert rows[-(degree-1):] in jets[f"degree{degree}_classes"][0]["endings"]
    return concatenate(result, summarize(rows)), rows


def certify_bands(graph, bands):
    h = log1p_interval(Fraction(1, 3))
    ell = log1p_interval(ETA/(2*(1-ETA)))
    delta = log1p_interval(ETA**2/(4*(1-ETA)))
    mu = ETA**3/8 + Fraction(8, 5)*ETA**4
    assert h[0] // ell[1] == h[1] // ell[0] == Q
    assert delta[0] > 2*mu and ell[0] > mu
    assert ell[0] + mu > (delta[1] + 2*mu)/3
    phases = []

    def phase(rows):
        n, centers = rows.length, rows.centers
        sides, k = n - centers, n - 3*centers
        assert k > 0
        shift = rows.lag*ETA**3/8
        error = Fraction(8, 5)*sides*ETA**4
        return (-h[1] + k*ell[0] + centers*delta[0] + shift - error,
                -h[0] + k*ell[1] + centers*delta[1] + shift + error)

    for index, band in enumerate(bands):
        n = 6_940_592_347 + 3*index
        m = 2_107_599_934 + index
        low, high = (Fraction(band[f"{endpoint}_tau"]) for endpoint in ("lower", "upper"))
        assert (n, m, Q) == (band["n"], band["m"], band["k"])
        assert Q + 3*m == n
        # For k <= Q-1, replace m by (n-k)/3 in the upper estimate.
        # The resulting affine function of k has positive slope.
        below_q = -h[0] + (Q-1)*(ell[1]+mu) + Fraction(n-Q+1, 3)*(delta[1]+2*mu)
        above_q = -h[1] + (Q+1)*(ell[0]-mu)
        prev_in_q = -h[0] + Q*(ell[1]+mu) + (m-1)*(delta[1]+2*mu)
        assert below_q < -high and prev_in_q < -high and above_q > high
        rows, _ = witness(graph, band)
        assert (rows.length, rows.centers) == (n, m)
        lo, hi = phase(rows)
        assert -low < lo <= hi < low
        phases.append((lo, hi))

    rows, attachment = witness(graph, bands[-1], extra_f=2**28)
    assert rows.length == bands[-1]["n"] and rows.centers == bands[-1]["m"]
    assert attachment == bands[-1]["attachment_rows"]
    shifted = phase(rows)
    assert max(map(abs, shifted)) < ETA**2/5
    return phases, shifted, attachment[-38:]


def certify_loss_gap(fine, shifted, suffix):
    # Both words carry the same final 38 rows and positive terminal reader.
    r = Fraction(1, 2**16)
    epsilon = Fraction(1, 2**12)
    jets = read(JET_INPUTS / "C39-jets/stdout")
    jet = jets["jets_at_Y20"][suffix]
    assert jet["slope"] == ["0"]*21
    p39 = list(map(Fraction, jets["P39_low_to_high"]))
    assert len(p39) == 40 and p39[-1] > 0
    assert list(map(Fraction, jet["loss"][:40])) == p39
    coeffs = list(map(Fraction, jets["phase"]["Y20_low_to_high"]))
    assert sum(abs(value)*r**degree for degree, value in enumerate(coeffs)) < epsilon/2
    center = sum(value*ETA**degree for degree, value in enumerate(coeffs))
    assert abs(center) < ETA**2/1000
    near = max(abs(y-center) for y in fine)
    assert shifted[1] < center
    far_min, far_max = center - shifted[1], center - shifted[0]
    radius = max(abs(center), *(abs(y) for y in shifted), *(abs(y) for y in fine))
    assert ETA <= r/2 and ETA <= Fraction(1, 2**29) and radius < epsilon
    assert 3*ETA < epsilon and epsilon/2 + 38*ETA < epsilon
    curvature_error = 12*128**2*(ETA/r)**2 + 33792*radius**2
    assert curvature_error < Fraction(1, 8)
    # Taylor estimates around Y20 with the centered jet tail and transfer error.
    slope = 768*(ETA/r)**21
    transfer = 9*3**38*ETA**40
    tail = 6*(ETA/r)**40
    alternate_lower = far_min**2/16 - slope*far_max - transfer - tail
    original_upper = Fraction(3, 16)*near**2 + slope*near + transfer + tail
    threshold = ETA**4/2048
    assert alternate_lower - original_upper > threshold
    assert alternate_lower > threshold
    return alternate_lower


def to_billionths(interval):
    return [floor(interval[0]*10**9/ETA**2), ceil(interval[1]*10**9/ETA**2)]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--require-physical-window", action="store_true",
                        help="test the phase-to-physical implication (expected exit 3)")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("The certificate requires Python assertions")

    source, original_count, bands = check_provenance()
    graph = native_blocks(source)
    phases, shifted, suffix = certify_bands(graph, bands)
    assert Fraction(bands[-1]["lower_tau"]) <= ETA**2/5 <= Fraction(bands[-1]["upper_tau"])
    alternate_lower = certify_loss_gap(phases[-1], shifted, suffix)
    if args.require_physical_window:
        windows = {}
        # P39 - P38 is strictly positive, so alternate_lower works for both.
        for degree, budget_exponent in ((38, 1039), (39, 1069)):
            budget = 2**budget_exponent * ETA**(degree + 1)
            assert budget == ETA**4/2048 and alternate_lower > budget
            windows[f"C{degree}"] = {
                "maximum_M": f"2^{budget_exponent}",
                "eta_exponent": degree + 1,
                "excess_strictly_above_budget": True,
            }
        assert ETA > Fraction(1, 2**30 * 39**2 * 124**39)
        print(json.dumps({
            "outcome": "phase-to-physical implication falsified",
            "eta": str(ETA),
            "minimum_length": bands[-1]["n"],
            "centers": bands[-1]["m"],
            "k": bands[-1]["k"],
            "phase_band": "|y| <= eta^2/5",
            "positive_reader_and_common_winning_C38_C39_suffixes": True,
            "alternate_phase_over_eta_squared_in_billionths": to_billionths(shifted),
            "loss_conventions": ["signed", "absolute"],
            "strict_excess_lower_bound_for_both_polynomials": "eta^4/2048",
            "rejected_closed_physical_windows": windows,
        }, indent=2, allow_nan=False))
        raise SystemExit(3)
    print(json.dumps({
        "original_files_verified": original_count,
        "eta": str(ETA),
        "minimum_lengths": [band["n"] for band in bands],
        "phase_intervals_over_eta_squared_in_billionths": list(map(to_billionths, phases)),
        "same_minimum_length_comparison": {
            "tolerance": "eta^2/5",
            "length": bands[-1]["n"],
            "centers": bands[-1]["m"],
            "shared_c39_suffix": suffix,
            "alternate_extra_F_pairs_in_place_of_A": 2**28,
            "alternate_phase_over_eta_squared_in_billionths": to_billionths(shifted),
            "alternate_minus_original_loss_over_eta_fourth_strict_lower_bound": "1/2048",
            "losses": ["signed", "absolute"],
        },
    }, indent=2, allow_nan=False))
