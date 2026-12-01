"""Validate a full gauge triple for two actual targets and native references."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np


STEM = "ch39-two-target-full-gauge-triple-reference-domain"
PINS = {
    "7511086aaf2db418ccf998c791ad5291fda261c8": {
        "ch39-fixed-actual-references-exact-common-scale.md":
            "a95ac078c544be73b0d1c0c71d68d5398a31cbb66d48cfded4436efc35397567",
        "ch39-fixed-actual-references-exact-common-scale.py":
            "a776f70dfcf9f35f019ebe660c0cb0283efd106f3b564218d41bc9a04a174096",
    },
    "5240f2851e412d145dff68f21e427484bfe703b9": {
        "ch39-two-independent-reference-energy-overlap.md":
            "c2b94d1ef73a6dc016cddcaabd6c9e8a4c379c6d17cb6fa4ebbeee225099ce5b",
        "ch39-two-independent-reference-energy-overlap.py":
            "444b3021c0ac047a8a8dbd94d10eb4ea0fdef0f7107caf5a74bc6d613341e254",
        "ch39-dilated-zero-phase-independence.md":
            "0ce557a438eed6721e33bbbd47111fbff5c41fc5a6c737174e93345657d45bd2",
    },
    "05efcc1ac314b775c3d8934820d139cfbca8266a": {
        "ch39-two-positive-zeros-common-gauge-scale.md":
            "bd8907a6aed0503cb2b117afcd88176a04d1368663c29575037c78ba42d1a0dd",
        "ch39-two-positive-zeros-common-gauge-scale.py":
            "04da5f17adc185efd73e98c99850da00234bafb3100d2a1fdcbe3ada471af3f5",
    },
}
TARGETS = (99596, 4194321)
REFERENCE = 132
CHORDS = (724, 804)
FIRST_STRENGTH = "0.77845"
HEIGHT_CAP = 2_300_000
FAMILIES = range(3)
COUPLING = (0, 1, 0)
STEPS = 1024
CENTER = ("-.40540081882", "28.33692493268", ".462308913",
          ".14500018274", ".38171140456")
RADII = ("5e-10", "1e-9", "1.2e-6", "2e-8", "5e-8")
# A numerical preconditioner is merely a proposal. All checks use Arb.
PRECONDITIONER = [
    ["-.05822866", ".00161151", 0, 0, 0],
    [".25474687", "1.48364249", 0, 0, 0],
    ["-8.72578", "29.97965", "8.72772", "-29.96985", "-53.31039"],
    ["1.17149", "-4.78136", "-1.17151", "4.78139", ".766451"],
    ["5.09419", "-16.14916", "-5.09422", "16.14928", "2.018887"],
]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def interval(lo, hi):
    return arb(lo).union(arb(hi))


def symmetric(value):
    return arb(0, abs(value).upper())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load_public(sources):
    hashes = {}
    for records in PINS.values():
        for name, expected in records.items():
            hashes[name] = digest(sources/name)
            assert hashes[name] == expected, name
    fixed = run_path(str(sources/"ch39-fixed-actual-references-exact-common-scale.py"))
    forecast, model_hashes = fixed["source_manifest"](sources, False)
    hashes.update(model_hashes)
    seed = run_path(str(sources/"ch39-two-positive-zeros-common-gauge-scale.py"))
    _, model, continuation, cls = seed["load_model"](sources)
    integrator = object.__new__(cls)
    integrator.gauge, integrator.point = model.gauge, model.point
    a, b, c, delta = map(arb, model.feedback["CKM"])
    ckm = model.load("flavour-symmetry-gap")["ckm"]
    integrator.mixing_ball = acb_mat(ckm(a.sin(), b.sin(), c.sin(), delta))
    return forecast, model, seed, continuation, integrator, hashes


def actual_zero(seed, forecast, number):
    if number in seed["CUTS"]:
        return seed["certify_zero"](number, forecast["theta"])
    # The preliminary ordinate chooses cuts only. Their counts and Hardy signs
    # authenticate the ordinal independently in the pinned routine.
    with ctx.workprec(192):
        lo = int((acb.zeta_zero(number).imag*2**24).floor().unique_fmpz())
    signs = (1, -1) if number % 2 == 0 else (-1, 1)
    with patch.dict(seed["CUTS"], {number: (24, (lo, lo+1), signs)}):
        return seed["certify_zero"](number, forecast["theta"])


def to_turns(arcs, height):
    theta = arcs.model["theta"]
    lifts = [height*(theta(d)-theta(244))/(2*arb.pi()) for d in CHORDS]
    return tuple(value-value.floor().unique_fmpz() for value in lifts)


def reference_links(arcs, phase, charge):
    factors = {d: acb(0, 4*arb.pi()*charge*v).exp()
               for d, v in zip(CHORDS, phase, strict=True)}
    return [geometric**charge*factors[d]*arcs.coefficients[d][charge]
            if d in CHORDS else geometric**charge for _, _, d, geometric in arcs.edges]


def ordered_bands(arcs, charge, phase):
    center_phase = [v.mid() for v in phase]
    center = reference_links(arcs, center_phase, charge)
    points = arcs.certify_levels(center, arcs.float_levels(center))
    # The model's geometric links are unit complex phases. Each mirror
    # coefficient is real and has magnitude less than one.
    assert all(0 < arcs.coefficients[d][charge] < 1 for d in CHORDS)
    # Below the first pole the raw pencil's energy derivative is bounded
    # above by -I. Its arc blocks have fading eigenvalues on both edge modes
    # (the constant signed transport magnitude is at most one).
    motion = [arb(0)]*arcs.n
    widths = {d: abs(v-v.mid()).upper() for d, v in zip(CHORDS, phase, strict=True)}
    for i, j, d, geometric in arcs.edges:
        if d in CHORDS:
            x = (16*arcs.weights[d]).sqrt()
            off = x/x.sin()
            gain = abs(geometric**charge)*arcs.coefficients[d][charge]
            extra = off*gain*4*arb.pi()*abs(charge)*widths[d]
            motion[i] += extra
            motion[j] += extra
    radius = max(value.upper() for value in motion)
    result = [point+symmetric(radius) for point in points]
    assert all(0 < e < 16 for e in result)
    assert all(a < b for a, b in zip(result, result[1:]))
    # Counting at these remote endpoints also checks the heavy/light split
    # for the wide reference.
    links = reference_links(arcs, phase, charge)
    assert arcs.count(arb(0), links) == 0 and arcs.count(arb(20000), links) == 9
    return result, links


def pencil(arcs, energy, links):
    coeff = {}
    for chord, weight in arcs.weights.items():
        x = (energy*weight).sqrt()
        off = x/x.sin()
        on = off*x.cos()
        coeff[chord] = on, off
    matrix = acb_mat(arcs.n, arcs.n)
    for i, potential in enumerate(arcs.potential):
        matrix[i, i] = potential-energy
    for (i, j, d, _), link in zip(arcs.edges, links, strict=True):
        on, off = coeff[d]
        matrix[i, i] += on
        matrix[j, j] += on
        matrix[i, j] = -off*link
        matrix[j, i] = matrix[i, j].conjugate()
    return matrix, coeff


def log_mass_gradient(arcs, charge, phase, energy, links):
    center_links = reference_links(arcs, [v.mid() for v in phase], charge)
    center, _ = pencil(arcs, energy.mid(), center_links)
    numeric = np.array(center.tolist(), dtype=complex)
    values, vectors = np.linalg.eigh(numeric)
    guess = vectors[:, np.argmin(abs(values))]
    pivot = int(np.argmax(abs(guess)))
    others = [i for i in range(arcs.n) if i != pivot]
    wide, coefficients = pencil(arcs, energy, links)
    block = acb_mat([[wide[i, j] for j in others] for i in others])
    rhs = acb_mat([[-wide[i, pivot]] for i in others])
    preconditioner = acb_mat(np.linalg.inv(numeric[np.ix_(others, others)]).tolist())
    defect = acb_mat([[int(i == j) for j in others] for i in others])-preconditioner*block
    norm = max(sum(abs(defect[i, j]).upper() for j in range(len(others))).upper()
               for i in range(len(others)))
    assert norm < 1
    proposal = acb_mat([[complex(guess[i]/guess[pivot])] for i in others])
    correction = preconditioner*(rhs-block*proposal)
    radius = norm*max(abs(correction[i, 0]).upper() for i in range(len(others)))/(1-norm)
    padding = acb(symmetric(radius), symmetric(radius))
    # The complementary block is nonsingular. At an eigenvalue the full
    # kernel therefore has pivot coordinate 1.
    vector = [acb(1)]*arcs.n
    for k, i in enumerate(others):
        vector[i] = proposal[k, 0]+correction[k, 0]+padding
    denominator = -sum(abs(z)**2 for z in vector)
    numerator = {d: arb(0) for d in CHORDS}
    for (i, j, d, _), link in zip(arcs.edges, links, strict=True):
        on, off = coefficients[d]
        off_rate = off*(1-on)/(2*energy)
        on_rate = (on-off**2)/(2*energy)
        product = vector[i].conjugate()*link*vector[j]
        denominator += on_rate*(abs(vector[i])**2+abs(vector[j])**2)-2*off_rate*product.real
        if d in numerator:
            numerator[d] += 8*arb.pi()*charge*off*product.imag
    assert denominator < 0
    return tuple(-numerator[d]/(2*energy*denominator) for d in CHORDS)


def logarithms(levels):
    return [[value.log()/2-arb(32).log() for value in row] for row in levels]


def reference_spectrum(model, phase, gradient=False):
    levels, rates = [], []
    for charge in model.raw["CHARGES"]:
        bands, links = ordered_bands(model.arcs, charge, phase)
        levels.append(bands)
        if gradient:
            rates.append([log_mass_gradient(model.arcs, charge, phase, energy, links)
                          for energy in bands])
    return logarithms(levels), rates


def event_order(gauge, table, w, length):
    shifts = gauge.flow["mass_shifts"](w)
    events = sorted((length+mass+shifts[q], q, copies)
                    for q, row in enumerate(table)
                    for masses, copies in ((row[:9], 1), (row[9:18], 12))
                    for mass in masses)
    intervals = [b[0]-a[0] for a, b in zip(events, events[1:])]
    gap = min([events[0][0].lower(), (length-events[-1][0]).lower(),
               *(x.lower() for x in intervals)])
    assert len(events) == 90 and gap > 0, gap
    return gap


def height_exclusion(arcs, root_turns, trial_turns):
    # The amplitudes use doubled native turns. Solve the first winding
    # equation for the height and substitute in the second.
    u, v = (2*x for x in root_turns)
    assert all(0 < x < 1 for x in (u, v))
    theta = arcs.model["theta"]
    nu1, nu2 = ((theta(d)-theta(244))/arb.pi() for d in CHORDS)
    assert 0 < nu1 < nu2
    ratio = nu2/nu1
    last = int((nu1*HEIGHT_CAP-2*trial_turns[0]).upper().floor().unique_fmpz())
    margin = arb(1)
    for k in range(last+1):
        second = ratio*(k+u)-v
        ell = int(second.lower().floor().unique_fmpz())
        assert ell < second < ell+1, k
        margin = min(margin, (second-ell).lower(), (ell+1-second).lower())
    return last+1, ratio, margin


def profile_for(continuation, model, table, box):
    make = continuation["make_profile"]
    # The pinned forward profile encloses all physical strengths. Keep this
    # larger state tube, while using the narrower strength in the adjoint.
    with patch.dict(make.__globals__, STEPS=STEPS):
        return make(model.gauge, model.point, table, None, *box)


def variations(gauge, row, w, profile, strength, rates):
    """Adapt the pinned signed adjoint to individual reference mass tangents."""
    grid, events, samples, start_a, start_tr, yrows = profile
    pi = arb.pi()
    loop = 16*pi**2
    sm = gauge.flow["sm"]
    weights = (3, 3, 1)
    lam, radii = list(row), [arb(0)]*3
    history = []
    d_strength = arb(0)
    tail_lam, tail_radii = None, None
    for tail, dt, counts, inv, traces, common in reversed(samples):
        if not tail and tail_lam is None:
            tail_lam, tail_radii = lam[:], radii[:]

        def speed(vector, norm_bounds):
            gauge_rate = []
            for j in FAMILIES:
                projected = dot(vector, [gauge.m0[i][j] for i in FAMILIES])
                projected += sum(n*dot(vector, [m[i][j] for i in FAMILIES])
                                 for n, m in zip(counts, gauge.m, strict=True))
                cross = sum(abs(sm["C"][f][j])*norm_bounds[f]*traces[f]
                            for f in FAMILIES)/(2*pi)
                gauge_rate.append((projected+symmetric(cross))*inv[j]**2)
            trace_source = dot(traces, norm_bounds)
            matrix_rate = []
            for f in FAMILIES:
                bound = ((6*traces[f]+abs(common[f]))*norm_bounds[f]
                         + 2*weights[f]*trace_source)
                if f < 2:
                    other = 1-f
                    bound += 3*traces[other]*(norm_bounds[f]+norm_bounds[other])
                matrix_rate.append(abs(strength*dot(vector, [yrows[i][f] for i in FAMILIES]))
                                   + bound/loop)
            return gauge_rate, matrix_rate

        # Homogeneity permits these Picard trial radii for the unscaled
        # terminal rows used here. Strict speed checks validate the tube.
        trial = [value+symmetric(16*dt) for value in lam]
        trial_radii = [(value+dt/8).upper() for value in radii]
        v, h = speed(trial, trial_radii)
        assert all(abs(x) < 16 for x in v) and all(x < arb(1)/8 for x in h)
        tube = [value+dt*interval(0, rate) for value, rate in zip(lam, v, strict=True)]
        tube_radii = [(value+dt*rate).upper() for value, rate in zip(radii, h, strict=True)]
        v, h = speed(tube, tube_radii)
        d_strength += dt*sum(tr*dot(tube, [yrows[i][f] for i in FAMILIES])
                             for f, tr in enumerate(traces))
        if tail:
            history.append((tube, inv))
        lam = [value+dt*rate for value, rate in zip(lam, v, strict=True)]
        radii = [(value+dt*rate).upper() for value, rate in zip(radii, h, strict=True)]
    history.reverse()

    def response(q, event):
        lo = bisect_left(grid, event.lower())-1
        hi = bisect_right(grid, event.upper())-1
        assert 0 <= lo <= hi < len(history)
        scores = [dot(vector, [b+dot(m, inv)
                              for b, m in zip(gauge.b[q], gauge.m[q], strict=True)])
                  for vector, inv in history[lo:hi+1]]
        return interval(min(x.lower() for x in scores), max(x.upper() for x in scores))

    jumps = [[n*response(q, time) for time, n in row] for q, row in enumerate(events)]
    mass_shift = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
    dw = sum(mass_shift[q]*sum(jumps[q]) for q in (1, 2, 3))
    inv0 = [1/a for a in start_a]
    total = dot(weights, start_tr)
    velocity_a = [-gauge.b0[i]-dot(gauge.m0[i], inv0)+strength*dot(yrows[i], start_tr)
                  for i in FAMILIES]
    velocity_h = []
    for f in FAMILIES:
        other = start_tr[1-f] if f < 2 else 0
        common = 2*(total-4*pi*dot(sm["C"][f], inv0))
        velocity_h.append(start_tr[f]*(3*(start_tr[f]+other)+abs(common))/loop)
    dl = dot(tail_lam, velocity_a)+symmetric(dot(tail_radii, velocity_h))
    phase = [sum(jumps[q][j]*rates[q][j][k] for q in range(5) for j in range(9))
             for k in range(2)] if rates else [arb(0)]*2
    return [dw, dl, d_strength, *phase]


def matrix_rows(matrix):
    return [[matrix[i, j] for j in range(matrix.ncols())] for i in range(matrix.nrows())]


def replay(sources):
    ctx.prec, ctx.threads = 160, 1
    forecast, model, seed, continuation, integrator, hashes = load_public(sources)
    bound = seed["bounds"]
    gauge = model.gauge
    ordinals, turns, logs = {}, {}, {}
    for number in (REFERENCE, *TARGETS):
        height, ordinals[number] = actual_zero(seed, forecast, number)
        turns[number] = to_turns(model.arcs, height)
        logs[number] = logarithms(seed["spectra"](model, height))
    center = tuple(arb(value).mid() for value in CENTER)
    radii = tuple(map(arb, RADII))
    box = tuple(value+symmetric(radius) for value, radius in zip(center, radii, strict=True))
    strength = arb(FIRST_STRENGTH)
    assert all(axis.contains_interior(x) for axis, x in zip(gauge.window, box[:2]))
    assert 0 < strength < 1 and 0 < box[2] < 1
    reference_center, _ = reference_spectrum(model, center[3:])
    reference_box, rates = reference_spectrum(model, box[3:], gradient=True)
    table = model.raw["threshold_table"]
    table_a, threshold_a = table(gauge, logs[REFERENCE], logs[TARGETS[0]])
    table_b, threshold_b = table(gauge, reference_box, logs[TARGETS[1]])
    table_b_center, _ = table(gauge, reference_center, logs[TARGETS[1]])
    gaps = [event_order(gauge, t, *box[:2]) for t in (table_a, table_b)]
    def endpoint(table, feedback):
        sm = gauge.flow["sm"]
        with patch.dict(sm, D=[[feedback*v for v in row] for row in sm["D"]]):
            return integrator.full_endpoint(table, *center[:2], order=20)

    a = endpoint(table_a, strength)
    b = endpoint(table_b_center, center[2])
    residual = [*(dot(row, a) for row in gauge.rows), *(dot(row, b) for row in gauge.rows),
                a[1]-b[1]]
    profile_a = profile_for(continuation, model, table_a, box[:2])
    profile_b = profile_for(continuation, model, table_b, box[:2])
    rows = (*gauge.rows, COUPLING)
    da = [variations(gauge, row, box[0], profile_a, strength, None) for row in rows]
    db = [variations(gauge, row, box[0], profile_b, box[2], rates) for row in rows]
    jac = arb_mat([[*row[:2], 0, 0, 0] for row in da[:2]]+db[:2]
                  +[[da[2][i]-db[2][i] if i < 2 else -db[2][i] for i in range(5)]])
    precond = arb_mat([[arb(x).mid() for x in row] for row in PRECONDITIONER])
    assert not precond.det().contains(0)
    def projected_side(vector, profile, feedback, rates):
        if all(x == 0 for x in vector):
            return [arb(0)]*5
        scale = max(1, int(max(abs(x).upper() for x in vector).ceil().unique_fmpz()))
        return [scale*x for x in variations(
            gauge, [x/scale for x in vector], box[0], profile, feedback, rates)]

    derivative_rows = []
    for c1, c2, c3, c4, c5 in matrix_rows(precond):
        row_a = [dot((c1, c2, c5), col) for col in zip(*rows, strict=True)]
        row_b = [dot((c3, c4, -c5), col) for col in zip(*rows, strict=True)]
        ja = projected_side(row_a, profile_a, strength, None)
        jb = projected_side(row_b, profile_b, box[2], rates)
        derivative_rows.append([ja[0]+jb[0], ja[1]+jb[1], *jb[2:]])
    defect = arb_mat([[int(i == j) for j in range(5)] for i in range(5)])-arb_mat(derivative_rows)
    correction = [row[0] for row in matrix_rows(precond*arb_mat([[x] for x in residual]))]
    defects = matrix_rows(defect)

    def image_of(region):
        offsets = [x-v for x, v in zip(region, center, strict=True)]
        return [value-shift+dot(row, offsets)
                for value, shift, row in zip(center, correction, defects, strict=True)]

    image = image_of(box)
    norm = max((sum(abs(x)*r for x, r in zip(row, radii, strict=True))/radius).upper()
               for radius, row in zip(radii, defects, strict=True))
    assert all(x.contains_interior(y) for x, y in zip(box, image, strict=True)) and norm < 1
    root = box
    for _ in range(8):
        root = tuple(x.intersection(y) for x, y in zip(root, image_of(root), strict=True))
    inverse_alpha = a[1]+dot(da[2][:2], [x-v for x, v in zip(root[:2], center[:2], strict=True)])
    assert inverse_alpha > 0

    # These determinants also bound every averaged derivative between two
    # points with the same w,L in this box.
    (ft, fu, fv), (gt, gu, gv) = [row[2:] for row in db[:2]]
    partial_det = ft*gu-fu*gt
    assert partial_det < 0
    block_c = arb_mat([row[2:] for row in matrix_rows(precond)[2:]])
    block_pj = arb_mat([row[2:] for row in derivative_rows[2:]])
    full_det = block_pj.det()/block_c.det()
    slope_coupling = full_det/partial_det
    slope_u = (fv*gt-ft*gv)/partial_det
    assert not slope_coupling.contains(0)

    # At its own gauge root the second target has a nonzero length response
    # to the strength. This permits exact length matching for nearby actual
    # reference phases by the implicit function theorem.
    (fw, fl), (gw, gl) = [row[:2] for row in db[:2]]
    gauge_det = fw*gl-fl*gw
    dlength = (gw*ft-fw*gt)/gauge_det
    assert gauge_det < 0 and dlength < 0
    windings, ratio, margin = height_exclusion(model.arcs, root[3:], box[3:])
    third_gap = abs(slope_coupling).lower()*margin/(2*(1+abs(ratio*slope_u).upper()))
    assert third_gap > 0
    print(json.dumps({
        "format": STEM+"/v1", "sources": hashes, "public_objects": PINS,
        "targets": TARGETS, "fixed_actual_reference": REFERENCE, "fixed_strength": FIRST_STRENGTH,
        "zero_certificates": ordinals, "native_turns_of_actual_inputs_e12":
            {n: [bound(x) for x in v] for n, v in turns.items()},
        "window_e12": [bound(x) for x in gauge.window],
        "ordered_event_gaps_e12": [bound(x) for x in gaps], "thresholds": [threshold_a, threshold_b],
        "box_e12": [bound(x) for x in box], "image_e12": [bound(x) for x in image],
        "root_e12": [bound(x) for x in root], "common_inverse_alpha_e12": bound(inverse_alpha),
        "common_Q_GeV": bound(1000*root[1].exp(), 1),
        "third_residual_when_w_L_match": {
            "det_d_second_gauge_residuals_d_t_u_e12": bound(partial_det),
            "det_d_second_gauge_and_third_residuals_d_t_u_v_e12": bound(full_det),
            "delta_u_over_delta_v_e12": bound(slope_u),
            "delta_inverse_alpha_difference_over_delta_v_e12": bound(slope_coupling),
            "second_root_dL_dt_e12": bound(dlength),
        },
        "actual_reference_height_exclusion": {
            "height_cap": HEIGHT_CAP, "first_windings_checked": windings,
            "min_distance_to_second_integer_winding_lower_e12": bound(margin)[0],
            "third_residual_gap_given_exact_w_L_lower_e12": bound(third_gap)[0],
        },
        "center_residual_e12": [bound(x) for x in residual],
        "jacobian_e12": [[bound(x) for x in row] for row in matrix_rows(jac)],
        "defect_e12": [[bound(x) for x in row] for row in matrix_rows(defect)],
        "norm_upper_e12": bound(norm)[1], "certified": True,
        "anchor_inverse_alpha_e12": [bound(a[1]), bound(b[1])],
    }, sort_keys=True, separators=(",", ":"), allow_nan=False))


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    args = parser.parse_args()
    replay(args.sources.resolve())


if __name__ == "__main__":
    main()
