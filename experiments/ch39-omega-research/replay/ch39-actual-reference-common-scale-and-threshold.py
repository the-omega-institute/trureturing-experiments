"""Certify a common (w,L) of two actual raw-mirror towers, and compare alpha."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, acb_mat, arb, arb_mat, ctx

PIN = "7511086aaf2db418ccf998c791ad5291fda261c8"
FIXED = "ch39-fixed-actual-references-exact-common-scale"
FIXED_HASHES = {
    FIXED + ".py": "a776f70dfcf9f35f019ebe660c0cb0283efd106f3b564218d41bc9a04a174096",
    FIXED + ".md": "a95ac078c544be73b0d1c0c71d68d5398a31cbb66d48cfded4436efc35397567",
}
TARGETS = (99596, 4194321)
FIXED_REFS = (161, 92)
MATCH_REFS = (132, 181)
FIXED_GUESSES = ((("-.4059824", "28.3408750"), ("-.4053992", "28.3297618")),
                 (("-.4047605", "28.3409049"), ("-.4041759", "28.3297199")))
MATCH_GUESSES = ((("-0.4058528763", "28.3455739008"), ("-0.4052693560", "28.3344521939")),
                 (("-0.4054496352", "28.3378906522"), ("-0.4048657806", "28.3267472991")))
PROPOSED_STRENGTHS = ("0.778446804645", "0.087289394029")
PROPOSED_POINT = ("-0.405400820668601", "28.336924968016216")
AXES = range(3)


def dot(row, values):
    return sum(a*b for a, b in zip(row, values, strict=True))


def mid(values):
    return arb_mat([[value.mid() for value in row] for row in values.tolist()])


def around(center, radii):
    return tuple(c+arb(0, arb(r).upper()) for c, r in zip(center, radii, strict=True))


def full_curves(proof, fixed, seed, continuation, integrator, logs, references, proposals):
    records = []
    with patch.dict(continuation["make_profile"].__globals__, STEPS=1024):
        for n, ref, guesses in zip(TARGETS, references, proposals, strict=True):
            fixed["root_curve"](proof, seed, continuation, integrator, n, ref, logs, guesses,
                                records.append)
    return records


def fixed_separation(records, emit):
    tubes = [record["root_tube_e12"][0] for record in records]
    gap = tubes[1][0]-tubes[0][1]
    assert gap > 0
    assert all(record["checkpoint_w_L_e12"][4][1][1] < 28330000000000
               and record["checkpoint_w_L_e12"][0][1][0] > 28340000000000
               for record in records)
    checkpoint_differences = []
    for k in (1, 3):
        left, right = (record["checkpoint_w_L_e12"][k][1] for record in records)
        checkpoint_differences.append((left[0]-right[1], left[1]-right[0]))
    assert checkpoint_differences[0][1] < 0 < checkpoint_differences[1][0]
    for record in records:
        emit(record)
    emit({"stage": "fixed_reference_separation", "references": FIXED_REFS,
          "w_tubes_e12": tubes, "minimum_distance_between_tubes_e12": gap,
          "common_L_e12": [28330000000000, 28340000000000],
          "shared_strength_L_gaps_at_quarter_and_three_quarters_e12": checkpoint_differences})


def same_strength_separation(records, emit):
    a, b = records
    at_zero = a["checkpoint_w_L_e12"][0][1][0]-b["checkpoint_w_L_e12"][0][1][1]
    secant = a["strength_secant_L_e12"][0]-b["strength_secant_L_e12"][1]
    common_strength_floor = at_zero+min(0, secant)
    assert common_strength_floor > 0
    emit({"stage": "matching_reference_same_strength_separation", "references": MATCH_REFS,
          "L_difference_at_zero_lower_e12": at_zero, "L_difference_secant_lower_e12": secant,
          "L_difference_all_shared_strengths_lower_e12": common_strength_floor})


class Jet:
    """A value and its partials in (w,L,strength), each enclosed by a ball."""

    def __init__(self, value, partials):
        self.value = value
        self.partials = tuple(partials)

    def __add__(self, other):
        if isinstance(other, Jet):
            return Jet(self.value+other.value, (a+b for a, b in zip(
                self.partials, other.partials, strict=True)))
        return Jet(self.value+other, self.partials)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.value, (-a for a in self.partials))

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, Jet):
            return Jet(self.value*other.value,
                       (a*other.value+self.value*b for a, b in zip(
                           self.partials, other.partials, strict=True)))
        return Jet(self.value*other, (a*other for a in self.partials))

    def __truediv__(self, scalar):
        return Jet(self.value/scalar, (a/scalar for a in self.partials))

    def reciprocal(self):
        value = 1/self.value
        return Jet(value, (-value**2*a for a in self.partials))

    def trace(self):
        def trace_real(matrix):
            return sum(matrix[i, i].real for i in AXES)
        return Jet(trace_real(self.value), map(trace_real, self.partials))


class ValidatedFlow:
    """Taylor integration of the published state equations and their tangents."""

    def __init__(self, integrator, table, parameters, degree=19):
        self.gauge = integrator.gauge
        self.degree = degree
        self.initial = [Jet(v, (arb(0),)*3) for v in self.gauge.source]
        yukawa = list(map(arb, integrator.point["YUKAWA"]))
        for f in AXES:
            h = acb_mat([[yukawa[3*f+i]**2 if i == j else 0 for j in AXES] for i in AXES])
            if f == 1:
                mixing = integrator.mixing_ball
                h = mixing*h*mixing.conjugate().transpose()
            self.initial.append(Jet(h, (acb_mat(3, 3),)*3))

        w, length, strength = [Jet(v, (arb(i == j) for j in AXES))
                               for i, v in enumerate(parameters)]
        self.length = length
        shifts = self.gauge.flow["mass_shifts"](w.value)
        shift_slopes = (0, 5/(1+5*w.value), -5/(1-5*w.value),
                        -1/(1-w.value)-4/(1+4*w.value), 0)
        events = [(length+mass+Jet(shifts[q], (arb(shift_slopes[q]), arb(0), arb(0))), q, count)
                  for q, row in enumerate(table) for masses, count in ((row[:9], 1), (row[9:18], 12))
                  for mass in masses]
        self.events = sorted(events, key=lambda event: event[0].value.mid())
        assert len(self.events) == 90
        assert all(left[0].value < right[0].value
                   for left, right in zip(self.events, self.events[1:])), "event order on box"
        self.identity = acb_mat([[int(i == j) for j in AXES] for i in AXES])
        self.pi = arb.pi()
        self.loop = 16*self.pi**2
        sm = self.gauge.flow["sm"]
        self.c = sm["C"]
        self.d = [[strength*(v/(32*self.pi**3)) for v in row] for row in sm["D"]]

    def coefficients(self, state, beta, matrix, degree):
        a, h = state[:3], state[3:]
        A, H, V, G = [a], [h], [], []
        a_inv = [v.reciprocal() for v in a]
        for k in range(degree):
            inv = [a_inv[i] if k == 0 else
                   -sum(A[j][i]*V[k-j][i] for j in range(1, k+1))*a_inv[i] for i in AXES]
            V.append(inv)
            trace = [v.trace() for v in H[k]]
            common = (trace[0]+trace[1])*3+trace[2]
            G.append([(H[k][f]-H[k][1-f] if f < 2 else H[k][f])*(arb(3)/2)
                      +(common-dot(inv, self.c[f])*(4*self.pi))*self.identity for f in AXES])
            A.append([(-dot(inv, matrix[i])+dot(self.d[i], trace)-int(k == 0)*beta[i])/(k+1)
                      for i in AXES])
            H.append([sum((G[j][f]*H[k-j][f]+H[k-j][f]*G[j][f] for j in range(k+1)))
                      /(self.loop*(k+1)) for f in AXES])
        return [a_k+h_k for a_k, h_k in zip(A, H, strict=True)]

    @staticmethod
    def tube(state, rates, dt):
        # Inflate the Picard image about the initial state. Each scalar
        # rectangle gets a strict absolute margin even for a zero rate.
        def pad(value):
            return arb(0, (arb("1.25")*abs(value)+arb("1e-22")).upper())

        def radius(value):
            if isinstance(value, arb):
                return pad(value)
            return acb_mat([[acb(pad(value[i, j].real), pad(value[i, j].imag))
                             for j in AXES] for i in AXES])

        return [Jet(v.value+radius(d.value),
                    (a+radius(b) for a, b in zip(v.partials, d.partials, strict=True)))
                for v, d in zip(state, (r*dt for r in rates), strict=True)]

    @staticmethod
    def included(outer, inner):
        def interior(box, value):
            if isinstance(box, arb):
                return box.contains_interior(value)
            return all(box[i, j].real.contains_interior(value[i, j].real)
                       and box[i, j].imag.contains_interior(value[i, j].imag)
                       for i in AXES for j in AXES)

        return all(interior(b.value, p.value) and all(interior(x, y) for x, y in
                   zip(b.partials, p.partials, strict=True))
                   for b, p in zip(outer, inner, strict=True))

    def step(self, state, beta, matrix, dt):
        base = self.coefficients(state, beta, matrix, self.degree)
        wide = self.tube(state, base[1], dt)
        unit = arb(0).union(1)
        for _ in range(8):
            assert all(v.value > 0 for v in wide[:3])
            rates = self.coefficients(wide, beta, matrix, 1)[1]
            displacement = [rate*dt for rate in rates]
            picard = [val+d*unit for val, d in zip(state, displacement, strict=True)]
            if self.included(wide, picard):
                break
            wide = self.tube(state, rates, dt)
        else:
            raise ArithmeticError("Picard inclusion failed")
        remainder = self.coefficients(picard, beta, matrix, self.degree+1)[-1]
        result = remainder
        for row in reversed(base):
            result = [a+b*dt for a, b in zip(row, result, strict=True)]
        return result

    def endpoint(self):
        beta = list(self.gauge.b0)
        matrix = [list(row) for row in self.gauge.m0]
        state = self.initial
        time = Jet(arb(0), (arb(0),)*3)
        for end, q, copies in [*self.events, (self.length, 0, 0)]:
            total = end-time
            assert total.value > 0
            steps = max(1, int((total.value.upper()*8).ceil().unique_fmpz()))
            for _ in range(steps):
                state = self.step(state, beta, matrix, total/steps)
            beta = [v+copies*b for v, b in zip(beta, self.gauge.b[q], strict=True)]
            matrix = [[v+copies*b for v, b in zip(row, add, strict=True)]
                      for row, add in zip(matrix, self.gauge.m[q], strict=True)]
            time = end
        return state[:3]


def residual(gauge, endpoint):
    return [dot(endpoint, row) for row in gauge.rows]


def endpoints(integrator, table, center, strength, degree=32):
    # The public point integrator uses fixed substeps and the full matrix flow.
    sm = integrator.gauge.flow["sm"]
    with patch.dict(sm, D=[[strength*v for v in row] for row in sm["D"]]):
        return integrator.full_endpoint(table, *center, order=degree)


def make_curves(integrator, tables, strength_boxes, center, strengths, emit, bounds):
    curves = []
    for table, strength_box, strength in zip(tables, strength_boxes, strengths, strict=True):
        box = around(center, ("1e-10", "2e-9"))
        assert all(window.contains_interior(axis) for window, axis in
                   zip(integrator.gauge.window, box, strict=True))
        assert 0 < strength_box < 1
        fbox = ValidatedFlow(integrator, table, (*box, strength_box)).endpoint()
        projected = residual(integrator.gauge, fbox)
        jacobian = arb_mat([f.partials[:2] for f in projected])
        fs = arb_mat([[f.partials[2]] for f in projected])
        assert not jacobian.det().contains(0)
        c = mid(mid(jacobian).inv())
        assert not c.det().contains(0)
        defect = arb_mat([[1, 0], [0, 1]])-c*jacobian
        at = endpoints(integrator, table, center, strength)
        anchor = arb_mat([[f] for f in residual(integrator.gauge, at)])
        seed_point = arb_mat([[v] for v in center])

        def mapped(domain, strengths_delta):
            return (seed_point-c*(anchor+fs*strengths_delta)
                    +defect*(arb_mat([[v] for v in domain])-seed_point)).entries()

        image = mapped(box, strength_box-strength)
        assert all(x.contains_interior(y) for x, y in zip(box, image, strict=True)), (
            "parametric inclusion", bounds(box), bounds(image))
        p = box
        for _ in range(8):
            p = tuple(x.intersection(y) for x, y in zip(p, mapped(p, arb(0)), strict=True))
        slope = (-jacobian.solve(fs)).entries()
        curves.append((p, slope, at[0], fbox[0].partials))
        emit({"stage": "parametric_root", "w_L_test_box_e12": bounds(box),
              "w_L_image_e12": bounds(image), "w_L_at_strength_center_e12": bounds(p),
              "endpoint_at_center_e12": bounds(at), "projected_jacobian_e12":
              [bounds(row) for row in jacobian.tolist()], "projected_strength_partial_e12":
              bounds(fs.entries()), "root_derivative_e12": bounds(slope)})
    return curves


def common_point(integrator, tables, emit, bounds):
    strength_centers = tuple(arb(v).mid() for v in PROPOSED_STRENGTHS)
    strength_boxes = around(strength_centers, ("1e-7", "1e-7"))
    center = tuple(arb(v).mid() for v in PROPOSED_POINT)
    curves = make_curves(integrator, tables, strength_boxes, center, strength_centers, emit, bounds)
    a, b = curves
    jacobian = arb_mat([[x, -y] for x, y in zip(a[1], b[1], strict=True)])
    values = arb_mat([[x-y] for x, y in zip(a[0], b[0], strict=True)])
    inverse = mid(mid(jacobian).inv())
    defect = arb_mat([[1, 0], [0, 1]])-inverse*jacobian
    norm = max(sum(abs(v) for v in row).upper() for row in defect.tolist())
    assert not jacobian.det().contains(0) and norm < 1, (bounds([jacobian.det(), norm]),
                                            [bounds(row) for row in defect.tolist()])
    base = arb_mat([[s] for s in strength_centers])
    offsets = arb_mat([[x-s] for x, s in zip(strength_boxes, strength_centers, strict=True)])
    image = (base-inverse*values+defect*offsets).entries()
    assert all(x.contains_interior(y) for x, y in zip(strength_boxes, image, strict=True)), (
        "two-dimensional inclusion", bounds(strength_boxes), bounds(image), bounds(values.entries()))
    assert 0 < image[1] < image[0] < 1
    common = tuple((p+da*(image[0]-strength_centers[0])).intersection(
                    q+db*(image[1]-strength_centers[1]))
                    for p, q, da, db in zip(a[0], b[0], a[1], b[1], strict=True))
    alpha = [record[2]+dot(record[3], [*(p-c for p, c in zip(common, center, strict=True)),
                                       strength-s])
             for record, strength, s in zip(curves, image, strength_centers, strict=True)]
    gap = alpha[0]-alpha[1]
    assert min(alpha) > 0 and gap > 0
    emit({"stage": "two_dimensional_root", "references": MATCH_REFS,
          "strength_test_box_e12": bounds(strength_boxes), "strength_image_e12": bounds(image),
          "jacobian_determinant_e12": bounds([jacobian.det()])[0],
          "contraction_upper_e12": bounds([norm])[0][1],
          "shared_w_L_e12": bounds(common), "shared_Q_GeV": bounds([1000*common[1].exp()], 1)[0],
          "inverse_alpha_at_common_w_L_e12": bounds(alpha),
          "inverse_alpha_difference_e12": bounds([gap])[0]})


def refined_spectra(proof, height, original):
    bands = original(proof, height)
    result = []
    for charge, row in zip(proof.raw["CHARGES"], bands, strict=True):
        links = proof.arcs.links(height, charge, raw=True)
        refined = []
        for rank, band in enumerate(row):
            lo, hi = band.lower(), band.upper()
            assert (proof.arcs.count(lo, links), proof.arcs.count(hi, links)) == (rank, rank+1)
            while hi-lo > arb("1e-27"):
                center = ((lo+hi)/2).mid()
                count = proof.arcs.count(center, links)
                assert count in (rank, rank+1)
                if count == rank:
                    lo = center
                else:
                    hi = center
            refined.append(lo.union(hi))
        result.append(refined)
    return result



def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--list-sources", action="store_true")
    args = parser.parse_args()
    directory = args.sources.resolve()
    ctx.prec, ctx.threads = 160, 1
    for name, expected in FIXED_HASHES.items():
        assert sha256((directory/name).read_bytes()).hexdigest() == expected
    fixed = run_path(str(directory/(FIXED+".py")))
    if args.list_sources:
        print("\n".join(FIXED_HASHES))
        fixed["source_manifest"](directory, True)
        return
    forecast, hashes = fixed["source_manifest"](directory, False)
    replay = run_path(str(directory/fixed["ENDPOINT_REPLAY"]))
    proof = replay["Certificate"](directory)
    emit = replay["emit"]
    seed = run_path(str(directory/fixed["SEED_REPLAY"]))
    continuation = run_path(str(directory/"ch39-all-strength-gauge-root-continuation.py"))
    public_experiment = run_path(str(directory/"ch39-raw-mirror-zero-height-entry.py"))
    integrator = object.__new__(public_experiment["Experiment"])
    integrator.gauge, integrator.point = proof.gauge, proof.point
    ckm = run_path(str(directory/"ch39-flavour-symmetry-gap.py"))["ckm"]
    a, b, c, d = map(arb, proof.feedback["CKM"])
    integrator.mixing_ball = acb_mat(ckm(a.sin(), b.sin(), c.sin(), d))
    emit({"stage": "sources", "public_commit": PIN, "sources_sha256": hashes | FIXED_HASHES,
          "replay_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
          "arb_bits": ctx.prec, "arb_threads": ctx.threads})
    all_refs = (*FIXED_REFS, *MATCH_REFS)
    assert all(1 <= ref <= 256 for ref in all_refs)
    original = seed["spectra"]
    with (patch.dict(fixed["certify_spectra"].__globals__, REFERENCES=all_refs),
          patch.dict(seed, spectra=lambda model, height: refined_spectra(model, height, original))):
        logs = fixed["certify_spectra"](directory, proof, seed, forecast, emit)
    fixed_separation(full_curves(proof, fixed, seed, continuation, integrator, logs,
                                 FIXED_REFS, FIXED_GUESSES), emit)
    witness_records = full_curves(proof, fixed, seed, continuation, integrator, logs,
                                  MATCH_REFS, MATCH_GUESSES)
    for record in witness_records:
        emit(record)
    same_strength_separation(witness_records, emit)
    tables = []
    for n, ref in zip(TARGETS, MATCH_REFS, strict=True):
        table, thresholds = proof.raw["threshold_table"](proof.gauge, logs[ref], logs[n])
        tables.append(table)
        emit({"stage": "matched_pair_thresholds", "target": n, "reference": ref, **thresholds})
    common_point(integrator, tables, emit, proof.bounds)


if __name__ == "__main__":
    main()
