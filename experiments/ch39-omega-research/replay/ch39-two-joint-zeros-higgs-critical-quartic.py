"""Enclose the passive SM quartic at 1 TeV on the two full-feedback meetings."""

import argparse
import ast
from io import BytesIO
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tarfile import open as open_tar
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, ctx

PIN = "05efcc1ac314b775c3d8934820d139cfbca8266a"
REPLAY = Path("experiments/ch39-omega-research/replay")
EXPERIMENT = "ch39-two-joint-zeros-higgs-critical-quartic"
FORECAST = "raw-mirror-enriched-4194305-forecast"
REFERENCE = 35
TARGETS = (99596, 4194321)
HEIGHT_GUARDS = {35: (1876945321, [-1, 1]), 99596: (1252427438599, [1, -1]),
                 4194321: (37524902927578, [-1, 1])}
ROOT_BOXES_E12 = {
    99596: ((-406929639492, -404729335935), (28317349391279, 28351248744464)),
    4194321: ((-403021358988, -402752650154), (28294013176981, 28298197175082)),
}
FAMILIES = range(3)
ORDER = 4
MAX_STEP = arb(1)/32


def source_path(name):
    return REPLAY / f"ch39-{name}.py"


def stage_sources(repo, scratch):
    # Reuse the published manifest for the source closure of Readouts.
    manifest = check_output(["git", "-C", repo, "show", f"{PIN}:{source_path(FORECAST)}"])
    declaration, = [node for node in ast.parse(manifest).body
                    if isinstance(node, ast.Assign)
                    and any(isinstance(target, ast.Name) and target.id == "PINNED_READOUT_SOURCES"
                            for target in node.targets)]
    names = (*ast.literal_eval(declaration.value), FORECAST,
             "squared-tower-five-representations", "four-high-magnetic-targets",
             "all-strength-gauge-root-continuation", "all-strength-gauge-root-neighborhood")
    archive = check_output(["git", "-C", repo, "archive", PIN, "--",
                            *(str(source_path(name)) for name in names)])
    with open_tar(fileobj=BytesIO(archive)) as stream:
        stream.extractall(scratch, filter="data")
    return scratch / REPLAY


def intervals(values, scale=10**12):
    return [[int((v*scale).lower().floor().unique_fmpz()),
             int((v*scale).upper().ceil().unique_fmpz())] for v in values]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def ticks_box(faces):
    return tuple((arb(lo)/10**12).union(arb(hi)/10**12) for lo, hi in faces)


def diagonal(squares):
    return acb_mat([[squares[i] if i == j else 0 for j in FAMILIES] for i in FAMILIES])


def trace(matrix):
    return matrix.trace().real


def weighted_traces(traces):
    return 3*(traces[0]+traces[1])+traces[2]


def convolution(left, right, degree):
    return sum(left[j]*right[degree-j] for j in range(degree+1))


def matrix_convolution(left, right, degree):
    value = left[0]*right[degree]
    for j in range(1, degree+1):
        value += left[j]*right[degree-j]
    return value


def matrix_entries(matrix):
    return (matrix[i, j] for i in FAMILIES for j in FAMILIES)


def inflate(value, motion):
    radius = (abs(motion)*2 + arb("1e-20")).upper()
    return value + arb(0, radius)


def expanded(center, speed, duration):
    a, flavor, scalar = center
    da, dh, dl = speed
    radius = abs(duration).upper()
    aw = tuple(inflate(value, radius*rate) for value, rate in zip(a, da, strict=True))
    hw = []
    for h, r in zip(flavor, dh, strict=True):
        hw.append(acb_mat([[acb(inflate(h[i, j].real, radius*r[i, j].real),
                                inflate(h[i, j].imag, radius*r[i, j].imag))
                            for j in FAMILIES] for i in FAMILIES]))
    return aw, tuple(hw), None if scalar is None else inflate(scalar, radius*dl)


def contains_interior(outer, inner):
    a, h, lam = outer
    b, k, mu = inner
    return (all(x.contains_interior(y) for x, y in zip(a, b, strict=True))
            and all(x.contains_interior(y)
                    for m, n in zip(h, k, strict=True)
                    for x, y in zip(matrix_entries(m), matrix_entries(n), strict=True))
            and (lam is None or lam.contains_interior(mu)))


def advance(state, term, weight):
    a, h, lam = state
    da, dh, dl = term
    return (tuple(x+weight*y for x, y in zip(a, da, strict=True)),
            tuple(x+y*weight for x, y in zip(h, dh, strict=True)),
            None if lam is None else lam+weight*dl)


class Flow:
    def __init__(self, gauge, point, angles, ckm):
        self.gauge = gauge
        self.pi4 = 4*arb.pi()
        self.loop = 16*arb.pi()**2
        sm = gauge.flow["sm"]
        self.yukawa_gauge = tuple(tuple(v/(32*arb.pi()**3) for v in row) for row in sm["D"])
        self.gauge_yukawa = sm["C"]
        squares = [arb(y)**2 for y in point["YUKAWA"]]
        a12, a23, a13, phase = map(arb, angles)
        v = acb_mat(ckm(a12.sin(), a23.sin(), a13.sin(), phase))
        up, down, lepton = (diagonal(squares[3*f:3*f+3]) for f in FAMILIES)
        self.initial = (tuple(gauge.source), (up, v*down*v.conjugate().transpose(), lepton), None)

    def coefficients(self, counts):
        g = self.gauge
        one_loop = tuple(-g.b0[i]-sum(n*b[i] for n, b in zip(counts, g.b, strict=True))
                         for i in FAMILIES)
        two_loop = tuple(tuple(-g.m0[i][j]-sum(n*m[i][j] for n, m in zip(counts, g.m, strict=True))
                               for j in FAMILIES) for i in FAMILIES)
        return one_loop, two_loop

    def jet(self, state, coefficients, order):
        """Taylor coefficients of the autonomous system at a point or a tube."""
        base, matrix = coefficients
        a0, h0, lam0 = state
        a, h = [[v] for v in a0], [[v] for v in h0]
        inv = [[1/v] for v in a0]
        lam = [] if lam0 is None else [lam0]
        common = [[] for _ in FAMILIES]
        gp, gw, linear, constant = [], [], [], []
        for k in range(order):
            if k:
                for i in FAMILIES:
                    inv[i].append(-inv[i][0]*sum(a[i][j]*inv[i][k-j] for j in range(1, k+1)))
            inverse = [row[k] for row in inv]
            traces = [trace(row[k]) for row in h]
            total = weighted_traces(traces)
            squares = [matrix_convolution(row, row, k) for row in h]
            for i in FAMILIES:
                ga = dot(matrix[i], inverse)+dot(self.yukawa_gauge[i], traces)
                a[i].append((ga+(base[i] if k == 0 else 0))/(k+1))
                common[i].append(2*(total-self.pi4*dot(self.gauge_yukawa[i], inverse)))
                dh = squares[i]*3
                if i < 2:
                    other = h[1-i]
                    cross = matrix_convolution(h[i], other, k)+matrix_convolution(other, h[i], k)
                    dh -= cross*(arb(3)/2)
                for j in range(k+1):
                    # All h[*][0:k+1] are from the same Taylor degree.
                    dh += h[i][k-j]*common[i][j]
                h[i].append(dh/(self.loop*(k+1)))

            if lam:
                gp.append(arb(3)/5*self.pi4*inverse[0])
                gw.append(self.pi4*inverse[1])
                linear.append(4*total-3*gp[k]-9*gw[k])
                gauge_four = (convolution(gp, gp, k)+2*convolution(gp, gw, k)
                              +3*convolution(gw, gw, k))*3/8
                constant.append(gauge_four-2*weighted_traces([trace(m) for m in squares]))
                rate = 24*convolution(lam, lam, k)+convolution(linear, lam, k)+constant[k]
                lam.append(rate/(self.loop*(k+1)))

        return [(tuple(row[k] for row in a), tuple(row[k] for row in h),
                 lam[k] if lam else None) for k in range(1, order+1)]

    def step(self, state, duration, coefficients, smooth):
        assert not duration.contains(0)
        elapsed = arb(0).union(duration)
        rate, = self.jet(state, coefficients, 1)
        for _ in range(8):
            tube = expanded(state, rate, duration)
            assert all(a > 0 for a in tube[0])
            rate, = self.jet(tube, coefficients, 1)
            if contains_interior(tube, advance(state, rate, elapsed)):
                break
        else:
            raise ArithmeticError(f"Picard inclusion failed at step {duration}")
        if not smooth:
            return advance(state, rate, duration), tube

        terms = self.jet(state, coefficients, ORDER-1)
        remainder = self.jet(tube, coefficients, ORDER)[-1]
        endpoint = state
        for degree, term in enumerate((*terms, remainder), 1):
            endpoint = advance(endpoint, term, duration**degree)
        return endpoint, tube


def schedule(flow, levels, box):
    """Bracket every event on the absolute log-energy axis."""
    w, length = box
    gauge = flow.gauge
    shifts = gauge.flow["mass_shifts"](w)
    events = []
    for levels_for_tower, copies in zip(levels, (1, 12), strict=True):
        for charge, (row, shift) in enumerate(zip(levels_for_tower, shifts, strict=True)):
            for entry in row:
                event = length+entry+shift
                assert event > 0 and event.upper() < length.lower()
                events.append((event.lower(), event.upper(), charge, copies))
    events.sort()
    groups = []
    for lo, hi, q, n in events:
        if not groups or groups[-1][1] < lo:
            groups.append((lo, hi, [(q, n)]))
        else:
            start, end, jumps = groups[-1]
            groups[-1] = start, max(end, hi), [*jumps, (q, n)]

    counts = [0]*len(shifts)
    start = arb(0)
    for lo, hi, jumps in groups:
        assert start < lo < hi
        yield lo-start, flow.coefficients(counts), True
        lower = counts[:]
        for q, n in jumps:
            counts[q] += n
        yield hi-lo, flow.coefficients([arb(a).union(b) for a, b in zip(lower, counts)]), False
        start = hi
    assert counts == [117]*5
    yield length-start, flow.coefficients(counts), True


def forward(flow, levels, box, keep_history=False):
    state = flow.initial
    history = []
    minimum_inverse = min(a.lower() for a in state[0])
    for span, coefficients, smooth in schedule(flow, levels, box):
        assert span > 0
        divisions = 1
        while span.upper() > divisions*MAX_STEP:
            divisions *= 2
        duration = span/divisions
        assert duration.upper() <= MAX_STEP
        for _ in range(divisions):
            state, tube = flow.step(state, duration, coefficients, smooth)
            minimum_inverse = min(minimum_inverse, *(a.lower() for a in tube[0]))
            if keep_history:
                history.append((duration, coefficients, smooth, state))
    return state, history, minimum_inverse


def refine_root(readout, continuation, flow, levels, table, box):
    g = flow.gauge
    jac = g.enclosure(table, None, *box, 64)
    inverse = readout.refined["preconditioner"](jac)
    assert inverse is not None
    rows = [tuple(dot(row, column) for column in zip(*g.rows)) for row in inverse]
    profile = continuation["make_profile"](g, readout.point, table, None, *box)
    derivative = [continuation["adjoint_row"](g, row, box[0], profile)[0] for row in rows]
    error = [tuple(int(i == j)-v for j, v in enumerate(row)) for i, row in enumerate(derivative)]
    norm = max((abs(error[0][0])+16*abs(error[0][1])).upper(),
               (abs(error[1][1])+abs(error[1][0])/16).upper())
    assert norm < 1
    history = []
    for _ in range(5):
        midpoint = tuple(v.mid() for v in box)
        endpoint, _, _ = forward(flow, levels, midpoint)
        shift = tuple(v-m for v, m in zip(box, midpoint, strict=True))
        image = tuple(m-dot(row, endpoint[0])+dot(e, shift)
                      for m, row, e in zip(midpoint, rows, error, strict=True))
        if not history:
            assert all(a.contains_interior(b) for a, b in zip(box, image, strict=True))
            derivative_domain = box
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
        assert all(a.contains_interior(b) for a, b in zip(derivative_domain, box, strict=True))
        history.append(intervals(box))
    return box, {"contraction_upper_e12": intervals([norm])[0][1],
                 "root_refinement_e12": history}


def quartic_boundary(flow, history):
    lam = arb(0)
    lower, upper = arb(0), arb(0)
    for duration, coefficients, smooth, endpoint in reversed(history):
        state, tube = flow.step((*endpoint[:2], lam), -duration, coefficients, smooth)
        lam = state[2]
        lower, upper = min(lower, tube[2].lower()), max(upper, tube[2].upper())
    return lam, lower.union(upper)


def replay(sources):
    ctx.prec, ctx.threads = 160, 1

    def load(name):
        return run_path(str(sources / source_path(name).name))

    readout = load(FORECAST)["Readouts"](sources)
    reps = load("squared-tower-five-representations")
    hardy_z = load("four-high-magnetic-targets")["hardy_z"]
    continuation = load("all-strength-gauge-root-continuation")
    angles = readout.feedback["CKM"]
    flow = Flow(readout.gauge, readout.point, angles, load("flavour-symmetry-gap")["ckm"])
    spectra, heights = {}, {}
    for number in (REFERENCE, *TARGETS):
        height, guard = reps["height_certificate"](number, hardy_z)
        tick, signs = HEIGHT_GUARDS[number]
        assert guard["cut_ticks"] == [tick, tick+1] and guard["hardy_z_signs"] == signs
        spectra[number] = [readout.arcs.certify_levels(links, readout.arcs.float_levels(links))
                           for q in readout.raw["CHARGES"]
                           for links in [readout.arcs.links(height, q, raw=True)]]
        spectra[number] = [[v.log()/2-arb(32).log() for v in row] for row in spectra[number]]
        heights[number] = {k: guard[k] for k in ("cut_ticks", "counts", "hardy_z_signs")}
    results, critical = {}, {}
    for number in TARGETS:
        levels = (spectra[REFERENCE], spectra[number])
        table, threshold_record = readout.raw["threshold_table"](flow.gauge, *levels)
        box, record = refine_root(readout, continuation, flow, levels, table,
                                  ticks_box(ROOT_BOXES_E12[number]))
        endpoint, history, inverse_floor = forward(flow, levels, box, keep_history=True)
        common = endpoint[0][0].intersection(endpoint[0][1]).intersection(endpoint[0][2])
        critical[number], quartic_tube = quartic_boundary(flow, history)
        results[number] = {**record, "inherited_root_box_e12": ROOT_BOXES_E12[number],
                           "thresholds": threshold_record, "steps": len(history),
                           "gauge_inverse_alpha_lower_e12": intervals([inverse_floor])[0][0],
                           "root_energy_GeV": intervals([1000*box[1].exp()], 1)[0],
                           "common_inverse_alpha_e12": intervals([common])[0],
                           "quartic_1tev_e12": intervals([critical[number]])[0],
                           "quartic_tube_e12": intervals([quartic_tube])[0]}
    difference = critical[4194321]-critical[99596]
    return {"experiment": EXPERIMENT, "source_commit": PIN, "reference": REFERENCE,
            "feedback_strength": 1, "height_guard_fraction_bits": 24, "zero_guards": heights,
            "yukawa_1tev": readout.point["YUKAWA"], "ckm_angles_and_phase_rad": angles,
            "quartic_at_crossing": 0, "taylor_remainder_degree": ORDER,
            "maximum_step_log_energy": "1/32", "results": results,
            "difference_4194321_minus_99596_e12": intervals([difference])[0],
            "separated": not difference.contains(0)}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path, help="existing scratch directory")
    args = parser.parse_args()
    repo = Path(__file__).resolve().parents[len(REPLAY.parts)]
    with TemporaryDirectory(prefix=EXPERIMENT+"-", dir=args.cache) as scratch:
        result = replay(stage_sources(repo, Path(scratch)))
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
