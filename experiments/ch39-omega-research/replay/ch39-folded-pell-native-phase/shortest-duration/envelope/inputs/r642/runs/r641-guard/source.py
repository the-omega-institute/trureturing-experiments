"""Independent exact guard for the R640 duration and loss comparison."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha1
import json
from math import ceil, floor
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
ETA = F(1, 2**30)
Q = 617_792_545
I = tuple(tuple(F(i == j) for j in range(4)) for i in range(4))
SIGN = {"0": 1, "1": -1, "2": 0}


def read(path):
    return json.loads(path.read_bytes())


def table(source, start, stop):
    block = source.partition(start)[2].partition(stop)[0]
    return tuple(
        tuple(tuple(F(x.strip()) for x in row.split(",")) for row in literal.split(";"))
        for literal in re.findall(r"!!\[([^\]]+)\]", block)
    )


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(a*b for a, b in zip(row, col, strict=True))
                       for col in columns) for row in left)


def native_witness_data(r639):
    model = (r639 / "inputs/pinned-model.lean").read_bytes()
    header = f"blob {len(model)}\0".encode()
    assert sha1(header + model).hexdigest() == "1036b38aa9d0e29b89bdd8809f5344f7e53e9617"
    source = model.decode()
    gates = table(source, "private def gateTable", "private theorem gate_eq_table")
    frames = (I, *table(source, "def frame :", "/--"))
    axes = table(source, "def square :", "/--")
    assert (len(gates), len(frames), len(axes)) == (64, 3, 9)
    reader = tuple(tuple(axes[2][i][j] + axes[7][i][j] + axes[6][i][j] - axes[5][i][j]
                         for j in range(4)) for i in range(4))
    for matrix in (*gates, *frames):
        assert multiply(transpose(matrix), matrix) == I

    def trace(addresses, start=I):
        product = start
        rows = []
        for gate in addresses:
            product = multiply(gates[gate], product)
            candidates = []
            for index, frame in enumerate(frames):
                image = multiply(product, frame)
                if all(sum(abs(entry) for entry in row) == 1 and
                       all(entry in (-1, 0, 1) for entry in row) for row in image):
                    candidates.append(str(index))
            assert len(candidates) == 1
            rows.extend(candidates)
        return product, "".join(rows)

    assert trace((0, 10)) == (I, "00")
    assert trace((1, 26)) == (I, "10")
    cluster_start, rows = trace((11,))
    assert rows == "2"
    assert trace((0, 10), cluster_start) == (cluster_start, "22")
    assert trace((16,), cluster_start) == (I, "0")
    attachments = {}
    for r in (34, 35):
        endpoint, rows = trace((0, 0, 0) + (8,) * r + (1, 37))
        assert multiply(multiply(transpose(endpoint), reader), endpoint) == reader
        assert rows.count("2") == 1
        attachments[r] = rows
    return attachments


def log_interval(ratio):
    """Bound log(ratio) by a positive series and its geometric tail."""
    u = (ratio-1)/(ratio+1)
    assert 0 < u < 1
    terms = 32
    lo = 2*sum(u**(2*j+1)/(2*j+1) for j in range(terms))
    tail = 2*u**(2*terms+1)/((2*terms+1)*(1-u*u))
    return lo, lo+tail


def scaled_interval(lo, hi):
    return [floor(lo*10**9/ETA**2), ceil(hi*10**9/ETA**2)]


def certify_duration(r639, attachments):
    h_lo, h_hi = log_interval(F(4, 3))
    ell_lo, ell_hi = log_interval((1-ETA/2)/(1-ETA))
    delta_lo, delta_hi = log_interval((1-ETA/2)**2/(1-ETA))
    mu = ETA**3/8+F(8, 5)*ETA**4
    assert h_lo // ell_hi == h_hi // ell_lo == Q
    assert delta_lo > 2*mu and ell_lo > mu
    assert ell_lo+mu > (delta_hi+2*mu)/3

    def phase(band, extra_f=0):
        a = band["A_pairs"]-extra_f
        f = band["F_pairs"]+extra_f
        clusters = band["clusters"]
        assert a >= 0 and f >= 0 and clusters
        assert all(count > 0 and count % 2 == 1 for count in clusters)
        rows = attachments[band["attachment_repeat"]]
        assert rows == band["attachment_rows"]
        n = sum(count+1 for count in clusters) + 2*(a+f) + len(rows)
        m = sum(clusters) + rows.count("2")
        k = n-3*m
        assert [n, m, k] == [band[key] for key in ("n", "m", "k")]
        # Clusters have zero lag and end in 0. Each pair also ends in 0.
        lag = 2*(a-f) + sum(SIGN[left]*SIGN[right]
                            for left, right in zip("0"+rows, rows))
        margin = F(8, 5)*(n-m)*ETA**4
        shift = lag*ETA**3/8
        interval = (-h_hi+k*ell_lo+m*delta_lo+shift-margin,
                    -h_lo+k*ell_hi+m*delta_hi+shift+margin)
        return interval, lag

    bands = read(r639 / "result.prepared.json")["conclusion"]["dyadic_phase_bands"]["bands"]
    assert len(bands) == 5
    certificates = []
    jet_dir = r639 / "inputs/r638/pell-native-shortest/inputs"
    jets = {d: read(jet_dir / f"C{d}-jets/stdout") for d in (38, 39)}
    for index, band in enumerate(bands):
        n, m = 6_940_592_347+3*index, 2_107_599_934+index
        assert (n, m, Q) == (band["n"], band["m"], band["k"])
        low, high = F(band["lower_tau"]), F(band["upper_tau"])
        assert 0 < low <= high
        # First maximize the exact increasing affine upper bound over k <= Q-1,
        # then round its value outwards at the positive endpoint Q-1.
        below = -h_lo + (Q-1)*(ell_hi+mu) + F(n-Q+1, 3)*(delta_hi+2*mu)
        above = -h_hi + (Q+1)*(ell_lo-mu)
        previous = -h_lo + Q*(ell_hi+mu) + (m-1)*(delta_hi+2*mu)
        assert max(below, previous) < -high and above > high
        interval, lag = phase(band)
        assert -low <= interval[0] <= interval[1] <= low
        rows = attachments[band["attachment_repeat"]]
        for degree, jet in jets.items():
            assert rows[-(degree-1):] in jet[f"degree{degree}_classes"][0]["endings"]
        certificates.append({
            "radius_over_eta_squared": [str(low/ETA**2), str(high/ETA**2)],
            "minimum_length": n,
            "unique_center_count_at_minimum": m,
            "lag": lag,
            "phase_over_eta_squared_in_billionths": scaled_interval(*interval),
            "exclusion_bounds_over_eta_squared_in_billionths": {
                "upper_k_below_Q": scaled_interval(below, below)[1],
                "lower_k_above_Q": scaled_interval(above, above)[0],
                "upper_k_equals_Q_m_below_minimum": scaled_interval(previous, previous)[1],
            },
        })

    last = bands[-1]
    near, near_lag = phase(last)
    far, far_lag = phase(last, 2**28)
    assert far_lag-near_lag == -2**30
    radius = ETA**2/5
    assert F(last["lower_tau"]) <= radius <= F(last["upper_tau"])
    assert all(-radius < y < radius for y in (*near, *far))
    suffix = attachments[last["attachment_repeat"]][-38:]
    return certificates, jets[39], suffix, near, far, radius, far_lag


def certify_loss(jets, suffix, near, far):
    # Use only the matched suffix bounds in the R635 real geometry box.
    r, epsilon = F(1, 2**16), F(1, 2**12)
    jet = jets["jets_at_Y20"][suffix]
    p39 = list(map(F, jets["P39_low_to_high"]))
    matched = list(map(F, jet["loss"]))
    assert len(p39) == 40 and matched[:40] == p39 and p39[-1] > 0
    assert len(jet["slope"]) == 21 and not any(map(F, jet["slope"]))
    coeffs = list(map(F, jets["phase"]["Y20_low_to_high"]))
    assert len(coeffs) == 21 and sum(abs(c)*r**j for j, c in enumerate(coeffs)) < epsilon/2
    center = sum(c*ETA**j for j, c in enumerate(coeffs))
    radius = max(abs(y) for y in (center, *near, *far))
    assert ETA <= min(r/2, F(1, 2**29)) and radius < epsilon
    assert 3*ETA < epsilon and epsilon/2+38*ETA < epsilon
    assert 12*128**2*(ETA/r)**2+33792*radius**2 < F(1, 8)

    slope = 768*(ETA/r)**21
    transfer = 9*3**38*ETA**40
    tail = 6*(ETA/r)**40
    near_max = max(abs(y-center) for y in near)
    far_min, far_max = center-far[1], center-far[0]
    assert 0 < far_min <= far_max
    # Matched phase Taylor bounds with curvature in [1/8, 3/8].
    far_excess = far_min**2/16 - slope*far_max - transfer - tail
    near_excess = F(3, 16)*near_max**2 + slope*near_max + transfer + tail
    gap = far_excess-near_excess
    threshold = ETA**4/2048
    assert far_excess > threshold and gap > threshold
    # A propagation check for the inference from a phase band to a loss window.
    assert 2**1069*ETA**40 == 2**1039*ETA**39 == threshold
    eta39 = F(1, 2**30*39**2*124**39)
    assert ETA > eta39
    return {
        "loss_conventions": ["signed", "absolute"],
        "alternate_phase_over_eta_squared_in_billionths": scaled_interval(*far),
        "Y20_over_eta_squared_in_billionths": scaled_interval(center, center),
        "strict_lower_bound_on_alternate_minus_original": "eta^4/2048",
        "strict_lower_bound_on_alternate_minus_P39_and_P38": "eta^4/2048",
        "alternate_excluded_for_all_nonnegative_M_up_to": {
            "C38_window_M_times_eta^39": "2^1039",
            "C39_window_M_times_eta^40": "2^1069",
        },
        "dyadic_point_within_archived_all_word_C39_rank_cap": False,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--r640-root", type=Path, default=ROOT / "inputs/r640",
                        help="directory of the retained shortest-duration experiment")
    args = parser.parse_args()
    r639 = args.r640_root / "originals/r639/pell-shortest-audit"
    result = certify_duration(r639, native_witness_data(r639))
    bands, jets, suffix, near, far, radius, alternate_lag = result
    loss = certify_loss(jets, suffix, near, far)
    print(json.dumps({
        "eta": str(ETA),
        "k": Q,
        "bands": bands,
        "checked_phase_radius_over_eta_squared": str(radius/ETA**2),
        "alternate_lag": alternate_lag,
        "common_C39_suffix": suffix,
        "physical_loss": loss,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
