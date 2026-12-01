#!/usr/bin/env python3
"""192-bit Arb replay of the fixed first-zero winding holdout."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
DESIGN_COMMIT = "329c56380159f188c324930c5fd6e1e2b2c92264"
DESIGN_FILE = "ch39-first-zero-winding-holdout-design.md"
DESIGN_BLOB_SHA1 = "cb6bd756f120cda2e4b580381796fbd4b8a7be0c"
ZERO_HELPER = "ch39-two-actual-native-dirac-determinant-thresholds.py"
SOURCE_HASHES = {
    DESIGN_FILE:
        "4e9123eb78e92c6357fb1cca9ec3090521b3e665b1a01dda09deaa119cc4b564",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    ZERO_HELPER:
        "a7dae40fa10537d3638f2ea82fa7b7f32dfb435d61d4c00eddf78fe7c239abb2",
}
N = 257
HEIGHT_BITS = 128
CLOCK_DIGITS = 42
ETA_DIGITS = 38
MASS_DIGITS = 12
LOG_DIGITS = 24
SPREAD_DIGITS = 24
MU0 = 10**3
MU_LO, MU_HI = 49 * 10**12, 51 * 10**12
WINDING = (905759, -726773)
F = Fraction
B = (F(41, 10), F(-19, 6), F(-7))
# Name, color dimension, weak dimension, 6Y, choice of flavor dual.
FIELDS = (("Q", 3, 2, 1, 1), ("U", 3, 1, -4, -1), ("D", 3, 1, 2, -1),
          ("L", 1, 2, -3, 1), ("E", 1, 1, 6, -1), ("N", 1, 1, 0, -1))
ZERO_B = (F(0), F(0), F(0))
PAIRS = tuple(combinations(range(3), 2))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


def coefficient(color, weak, charge):
    traces = (F(3, 5)*color*weak*F(charge, 6)**2,
              F(color, 2) if weak == 2 else F(0),
              F(weak, 2) if color == 3 else F(0))
    return tuple(F(4, 3)*trace for trace in traces)


def zero_boxes(helpers, pi):
    # Proposed ordinates only choose the cuts. All claims follow from the two
    # signs per cut, disjointness, and a count for the entire critical strip.
    proposals = acb.zeta_zeros(1, N)
    count_cut = arb(3855)/8
    count = count_cut.zeta_nzeros().unique_fmpz()
    require(count is not None and int(count) == N, "wrong total critical-strip count")
    require(len(proposals) == N, "wrong proposal count")
    scale = 2**HEIGHT_BITS
    previous_right = arb(0)
    boxes = []
    for n, proposal in enumerate(proposals, 1):
        # Add a tick on either side to stay away from a rounding coincidence.
        lo, hi = helpers["outward"](proposal.imag, scale)
        lo, hi = lo-1, hi+1
        left, right = arb(lo)/scale, arb(hi)/scale
        require(previous_right < left < right < count_cut, f"non-disjoint zero cut {n}")
        signs = [helpers["hardy_sign"](endpoint, pi) for endpoint in (left, right)]
        require(signs[0] == -signs[1], f"missing Hardy Z sign change {n}")
        boxes.append((left.union(right), {"n": n, "height_ticks": [lo, hi],
                                         "hardy_signs": signs}))
        previous_right = right
    return boxes


def centered(value):
    integer = (value + arb(1)/2).floor().unique_fmpz()
    require(integer is not None, "phase box overlaps nearest-integer cut")
    residual = value - int(integer)
    require(-arb(1)/2 < residual < arb(1)/2, "nearest integer is not unique")
    return residual


def square_ball(value):
    # Arb's general power returns indeterminate for a base spanning zero.
    return value * value


def short_square(a, b):
    return 5*square_ball(a+b)/6 + square_ball(a-b)/2


def spectrum(x, y, eta, kk, field_b, long_b, cut2):
    """Return mass candidates in the magnetic ground sectors.

    For centered phase the other integer momenta cost >= 1/4 (short)
    or >= 1/32 (long), and positive magnetic excitations are above cut2.
    """
    delta = x-y
    # Both added lines read the same flat part. The curvature sign only
    # exchanges transverse chirality, so their positive masses coincide.
    phase_lines = (("u", x, y, 1), ("added+/-", 3*delta+eta, -3*delta+eta, 2))
    levels = []
    for label, a, b, copies in phase_lines:
        for name, _, _, q, eps in FIELDS:
            p = centered(eps*a+q*delta)
            r = centered(eps*b-q*delta)
            square = short_square(p, r)
            levels.append((f"{label}/{name}", square, field_b[name], copies))
    p, r = centered(x), centered(y+arb(1)/2)
    levels.append(("v/family", 2*square_ball(p-r/2)+square_ball(r)/6, long_b, 1))

    rows, active = [], []
    for name, square, beta, copies in levels:
        require(square > 0, f"positive mass not certified for {name}")
        mass = kk * square.sqrt()
        require(mass > MU0, f"mass intersects the low-energy input for {name}")
        if square > cut2:
            position = "above-window"
        else:
            require(square < cut2, f"threshold at upper endpoint undecided for {name}")
            require(mass < MU_LO or mass > MU_LO,
                    f"threshold at lower endpoint undecided for {name}")
            position = "below-window" if mass < MU_LO else "in-window"
            active.append((name, mass, tuple(copies*b for b in beta), position))
        rows.append((name, mass, copies, position))
    return rows, active


def spread(values):
    differences = [abs(values[i]-values[j]) for i, j in PAIRS]
    return (max(d.lower() for d in differences), max(d.upper() for d in differences))


def minimize(active, ai, pi, rational, packed_log, packed_spread):
    """Enclose the actual closed-window minimum using its finite vertex set."""
    lo, hi = (arb(mu//MU0).log() for mu in (MU_LO, MU_HI))
    charged = [(name, (m/MU0).log(), beta, position)
               for name, m, beta, position in active if beta != ZERO_B]
    live = [level for level in charged if level[-1] == "below-window"]
    # Sort by midpoints for convenience, then rigorously certify the order.
    cuts = sorted((level for level in charged if level[-1] == "in-window"),
                  key=lambda level: level[1].mid())
    boundaries = [("window-low", lo, ZERO_B, ""), *cuts, ("window-high", hi, ZERO_B, "")]
    candidates, segments = [], []
    for left, right in zip(boundaries, boundaries[1:]):
        left_name, t, beta_left, _ = left
        right_name, end, _, _ = right
        require(t < end, "overlapping threshold breakpoints")
        if beta_left != ZERO_B:
            live.append(left)
        offset, slope = [], []
        for i, (a, b) in enumerate(zip(ai, B)):
            exposure = sum((rational(beta[i].numerator, beta[i].denominator)*(t-log_m)
                            for _, log_m, beta, _ in live), arb(0))
            offset.append(a-(rational(b.numerator, b.denominator)*t+exposure)/(2*pi))
            total_b = b + sum(beta[i] for _, _, beta, _ in live)
            slope.append(-rational(total_b.numerator, total_b.denominator)/(2*pi))

        def values(tau):
            return [a+s*tau for a, s in zip(offset, slope)]

        width = end-t
        at_right = values(width)
        candidates.append((left_name, t, spread(offset)))
        roots = []
        for i, j in PAIRS:
            first, last = sign(offset[i]-offset[j]), sign(at_right[i]-at_right[j])
            require(first and last, f"pair {i+1}{j+1} endpoint sign unresolved")
            root = None
            if first != last:
                tau = -(offset[i]-offset[j])/(slope[i]-slope[j])
                require(0 < tau < width, "pairwise crossing location unresolved")
                root = packed_log(t+tau)
                candidates.append((f"crossing-{i+1}{j+1}@{left_name}", t+tau,
                                   spread(values(tau))))
            roots.append([f"{i+1}{j+1}", first, last, root])
        segments.append({"left": left_name, "right": right_name, "pair_checks": roots})
    candidates.append(("window-high", hi, spread(at_right)))
    minimum = [min(bounds[0] for _, _, bounds in candidates),
               min(bounds[1] for _, _, bounds in candidates)]
    lower, upper = (packed_spread(bound)[i] for i, bound in enumerate(minimum))
    possible = [label for label, _, bounds in candidates if bounds[0] <= minimum[1]]
    return {
        "minimum_ticks": [lower, upper],
        "possible_minimizers": possible,
        "segments": segments,
        "vertices": [{"label": label, "log_mu_mu0_ticks": packed_log(t),
                      "spread_ticks": [packed_spread(bounds[0])[0],
                                       packed_spread(bounds[1])[1]]}
                     for label, t, bounds in candidates],
    }


def main():
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == expected,
                f"source hash mismatch for {name}")
    helpers = run_path(str(HERE/ZERO_HELPER))
    rational, outward = helpers["rational"], helpers["outward"]

    def pack(value, digits):
        return outward(value, 10**digits)

    pi = arb.pi()
    ai = tuple(4*pi/(rational(g.numerator, g.denominator)**2)
               for g in map(F, ("0.467453", "0.63811", "1.0583")))
    field_b = {name: coefficient(color, weak, q) for name, color, weak, q, _ in FIELDS}
    long_b = tuple(sum(beta[i] for beta in field_b.values()) for i in range(3))
    require(long_b == (F(8, 3),)*3 and field_b["L"] == (F(2, 5), F(2, 3), F(0)),
            "Dirac beta coefficients disagree with family and doublet traces")

    boxes = zero_boxes(helpers, pi)
    height1, record1 = boxes[0]
    x1, y1 = helpers["raw_clocks"](height1, pi)
    eta1 = centered(WINDING[0]*x1 + WINDING[1]*y1)
    require(abs(eta1) > 0, "first-zero winding vanishes")
    b12, b23 = rational(109, 15), rational(23, 6)
    j0 = b23*(ai[0]-ai[1])-b12*(ai[1]-ai[2])
    w_star = -(15*pi/44)*j0
    t_star = (2*pi*(ai[1]-ai[2])-2*w_star/3)/b23
    mu_star = MU0*t_star.exp()
    m_star = MU0*(t_star-w_star/2).exp()
    kk = m_star/((arb(10)/3).sqrt()*abs(eta1))
    cut2 = (MU_HI/kk)**2
    require(cut2 < arb(1)/32 < arb(3).sqrt()/pi, "omitted spectral tails not certified")
    a_star = ai[2]+7*t_star/(2*pi)
    require(MU_LO < mu_star < MU_HI and MU0 < m_star < mu_star and a_star > 0,
            "first-zero doublet solution is not physical in the window")

    def clocks(record, x, y, eta):
        record.update(x_ticks=pack(x, CLOCK_DIGITS), y_ticks=pack(y, CLOCK_DIGITS),
                      eta_centered_ticks=pack(eta, ETA_DIGITS))

    def evaluate_spectrum(record, x, y, eta):
        rows, active = spectrum(x, y, eta, kk, field_b, long_b, cut2)
        record["spectrum"] = [[name, pack(mass, MASS_DIGITS), copies, position]
                              for name, mass, copies, position in rows]
        return active

    def emit(record):
        raw = json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
        print(raw)
        return (raw+"\n").encode("ascii")

    emit({"type": "metadata", "design_commit": DESIGN_COMMIT, "design_blob_sha1": DESIGN_BLOB_SHA1,
          "source_sha256": SOURCE_HASHES, "winding": WINDING, "precision_bits": ctx.prec,
          "threads": ctx.threads, "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
          "window_GeV": [MU_LO, MU_HI], "height_bits": HEIGHT_BITS, "count_cut": "3855/8",
          "count_at_cut": N, "clock_digits": CLOCK_DIGITS, "eta_digits": ETA_DIGITS,
          "mass_digits": MASS_DIGITS, "log_digits": LOG_DIGITS, "spread_digits": SPREAD_DIGITS,
          "normalized_upper_mass_squared_ticks": pack(cut2, LOG_DIGITS)})
    clocks(record1, x1, y1, eta1)
    active1 = evaluate_spectrum(record1, x1, y1, eta1)
    require([name for name, _, _, _ in active1] == ["added+/-/L"],
            "calibration is not an isolated pair of lepton doublets")
    emit(dict(record1, type="calibration", mass_GeV_ticks=pack(m_star, MASS_DIGITS),
              scale_GeV_ticks=pack(kk, MASS_DIGITS), crossing_GeV_ticks=pack(mu_star, MASS_DIGITS),
              common_inverse_coupling_ticks=pack(a_star, SPREAD_DIGITS)))

    digest = sha256()
    records = []
    for height, record in boxes[1:]:
        record["type"] = "holdout"
        try:
            x, y = helpers["raw_clocks"](height, pi)
            eta = centered(WINDING[0]*x + WINDING[1]*y)
            clocks(record, x, y, eta)
            active = evaluate_spectrum(record, x, y, eta)
            record.update(minimize(active, ai, pi, rational, lambda t: pack(t, LOG_DIGITS),
                                   lambda r: pack(r, SPREAD_DIGITS)))
            record["decision"] = "excluded" if record["minimum_ticks"][0] > 0 else "unresolved"
        except ArithmeticError as error:
            record.update(decision="unresolved", diagnostic=str(error))
        digest.update(emit(record))
        records.append(record)

    counts = Counter(record["decision"] for record in records)
    summary = {"type": "summary", "counts": {s: counts[s] for s in
               ("excluded", "intersection", "unresolved")}, "holdout_sha256": digest.hexdigest(),
               "prediction": "supported" if counts["excluded"] == N-1 else "unresolved"}
    if all("minimum_ticks" in record for record in records):
        lower = min(r["minimum_ticks"][0] for r in records)
        upper = min(r["minimum_ticks"][1] for r in records)
        summary.update(global_minimum_ticks=[lower, upper],
                       smallest_lower_bound_ordinals=[
                           r["n"] for r in records if r["minimum_ticks"][0] == lower],
                       possible_global_minimizers=[
                           r["n"] for r in records if r["minimum_ticks"][0] <= upper])
    emit(summary)


if __name__ == "__main__":
    main()
