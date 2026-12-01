"""Certify common-time differences of the two public raw-mirror flows.

The forward tube and backward matrix-norm bounds adapt the pinned
all-strength-gauge-root-continuation replay. This replay integrates a signed
adjoint correction and compares the two flows along a shared-reference path.
"""

from argparse import ArgumentParser
import ast
from bisect import bisect_left, bisect_right
from operator import mul, truediv
import json
import os
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import arb, ctx


PIN = "05efcc1ac314b775c3d8934820d139cfbca8266a"
PREFIX = "experiments/ch39-omega-research/replay"
STEM = "ch39-two-zero-paired-flow-reference-residual"
TARGETS = (99596, 4194321)
FAMILIES = range(3)
SPAN = 8
STEPS, W_PARTS, L_PARTS = 256, 8, 8


def public_model(repository, scratch):
    def extract(stem):
        name = f"ch39-{stem}.py"
        content = check_output(["git", "-C", str(repository), "show", f"{PIN}:{PREFIX}/{name}"])
        (scratch / name).write_bytes(content)
        return content

    tree = ast.parse(extract("raw-mirror-enriched-4194305-forecast"))
    manifest = next(ast.literal_eval(node.value) for node in tree.body
                    if isinstance(node, ast.Assign) and any(
                        isinstance(target, ast.Name) and target.id == "PINNED_READOUT_SOURCES"
                        for target in node.targets))
    for stem in sorted(set(manifest) | {
        "two-positive-zeros-common-gauge-scale", "all-strength-gauge-root-continuation",
        "all-strength-gauge-root-neighborhood", "raw-mirror-zero-height-entry",
    }):
        extract(stem)
    seed = run_path(str(scratch / "ch39-two-positive-zeros-common-gauge-scale.py"))
    forecast, model, _, _ = seed["load_model"](scratch)
    return seed, forecast, model


def dot(row, vector):
    return sum(a*b for a, b in zip(row, vector, strict=True))


def hull(values):
    values = list(values)
    return min(v.lower() for v in values).union(max(v.upper() for v in values))


def signed_radius(value):
    return arb(0, abs(value).upper())


def endpoint_operation(operation, a, b):
    return hull(operation(x, y) for x in (a.lower(), a.upper())
                for y in (b.lower(), b.upper()))


def bands_at_energy(arcs, charge, energy):
    """Bounds on the two light principal blocks, their coupling, and the heavy Schur term."""
    diagonal = [v-energy for v in arcs.potential]
    edges = [[] for _ in diagonal]
    for i, j, chord, geometric in arcs.edges:
        z = (energy*arcs.weights[chord]).sqrt()
        off = arb(1) if energy == 0 else z/z.sin()
        on = off*z.cos()
        amplitude = abs(geometric**charge)
        if chord in arcs.coefficients:
            amplitude *= arcs.coefficients[chord][charge]
        for a, b in ((i, j), (j, i)):
            diagonal[a] += on
            edges[a].append((b, off*amplitude))

    def groupspan(nodes, columns):
        return max(sum((v for b, v in edges[a] if b in columns), arb(0)).upper() for a in nodes)

    def diagonal_band(nodes):
        low, high = [], []
        for a in nodes:
            radius = sum(v for b, v in edges[a] if b in nodes)
            low.append((diagonal[a]-radius).lower())
            high.append((diagonal[a]+radius).upper())
        return min(low), max(high)

    left, right, heavy = range(6), range(6, 9), range(9, arcs.n)
    light = range(9)
    heavy_floor = diagonal_band(heavy)[0]
    assert heavy_floor > 0
    error = (groupspan(light, heavy)*groupspan(heavy, light)/heavy_floor).upper()
    return (diagonal_band(left), diagonal_band(right),
            groupspan(left, right)*groupspan(right, left), error)


def global_reference(arcs, charges, heavy_cut):
    """Uniform rank bounds, by Schur complements of the light and heavy blocks."""
    assert 16 < heavy_cut < arcs.first_pole
    result = []
    for q in charges:
        (lo_a, _), (lo_b, _), cross2, error = bands_at_energy(arcs, q, arb(".001"))
        assert lo_a > error and lo_b > error and (lo_a-error)*(lo_b-error) > cross2
        (lo_a, _), _, _, error = bands_at_energy(arcs, q, arb("2.99"))
        assert lo_a > error
        _, (lo_b, _), _, error = bands_at_energy(arcs, q, arb("5.99"))
        assert lo_b > error
        (_, hi_a), _, _, _ = bands_at_energy(arcs, q, arb("5.01"))
        assert hi_a < 0
        for energy in (arb(16), arb(heavy_cut)):
            (_, hi_a), (_, hi_b), cross2, _ = bands_at_energy(arcs, q, energy)
            assert hi_a < 0 and hi_b < 0 and hi_a*hi_b > cross2
        energy_bands = ([arb(".001").union(arb("5.01"))]*3
                        + [arb("2.99").union(arb("5.01"))]*3
                        + [arb("5.99").union(16)]*3)
        result.append([a.log()/2-arb(32).log() for a in energy_bands])
    return result


def profile(model, table, w, length, steps):
    """Enclose the full coupled flows, allowing every strength in [0,1]."""
    flow = model.gauge
    pi = arb.pi()
    sm = flow.flow["sm"]
    strength = arb(0).union(1)
    yukawa = [[v/(32*pi**3) for v in row] for row in sm["D"]]
    grid, events, curve = flow.exposure(table, None, w, steps)
    correction = [arb(0)]*3
    logs = [2*arb(y).log() for y in model.point["YUKAWA"]]
    samples = []
    minimum = min(v.lower() for v in flow.source)
    for tail in (False, True):
        if tail:
            start = [a-b*(length-SPAN)+r
                     for a,b,r in zip(flow.source, flow.b0, correction, strict=True)]
            start_traces = [sum(log.exp() for log in logs[3*f:3*f+3]) for f in FAMILIES]
        dt = (arb(SPAN) if tail else length-SPAN)/steps
        assert dt > 0
        for k in range(steps):
            if tail:
                time = length+grid[k].union(grid[k+1])
                counts = [arb(late[k][0]).union(early[k+1][0]) for late, early in curve]
                active = [late[k][1].union(early[k+1][1]) for late, early in curve]
                durations = [(late[k+1][1]-late[k][1]).union(early[k+1][1]-early[k][1])
                             for late, early in curve]
            else:
                time = arb(k).union(k+1)*dt
                counts = active = durations = [arb(0)]*5
            gauge = [a-b0*time-dot([b[i] for b in flow.b], active)+r
                     +signed_radius(11*dt)
                     for i, (a,b0,r) in enumerate(zip(flow.source, flow.b0, correction, strict=True))]
            assert all(v > 3 for v in gauge)
            minimum = min(minimum, *(v.lower() for v in gauge))
            inv = [1/v for v in gauge]
            powers = [(y+signed_radius(dt/2)).exp() for y in logs]
            traces = [sum(powers[3*f:3*f+3]) for f in FAMILIES]
            trace = dot((3,3,1), traces)
            common = [2*(trace-4*pi*dot(row, inv)) for row in sm["C"]]
            gauge_rate = []
            for i in FAMILIES:
                rate = -dot(flow.m0[i], inv)+strength*dot(yukawa[i], traces)
                heavy = [dot(matrix[i], inv) for matrix in flow.m]
                gauge_rate.append(rate-dot(counts, heavy))
                correction[i] += dt*rate-dot(durations, heavy)
            log_rate = []
            for f in FAMILIES:
                other = arb(0).union(traces[1-f].upper()) if f < 2 else 0
                log_rate.extend((3*(v-other)+common[f])/(16*pi**2) for v in powers[3*f:3*f+3])
            assert all(abs(v) < 11 for v in gauge_rate)
            assert all(abs(v) < arb(1)/2 for v in log_rate)
            logs = [v+dt*r for v,r in zip(logs, log_rate, strict=True)]
            samples.append((tail, dt, counts, inv, traces, common))
    return grid, events, samples, yukawa, minimum, start, start_traces


def adjoint(flow, row, reference, target, profile_data):
    """Bound signed event responses after subtracting their one-loop terms."""
    grid, events, samples, yukawa, _, start, start_traces = profile_data
    ds = arb(0)
    eta, radii = [arb(0)]*3, [arb(0)]*3
    history = []
    pi = arb.pi()
    loop = 16*pi**2
    charge_rows = flow.flow["sm"]["C"]
    steps = len(samples)//2
    m0, *matrices = [list(zip(*m, strict=True)) for m in (flow.m0, *flow.m)]
    p0, *p_matrices = [[dot(row, col) for col in m] for m in (m0, *matrices)]
    d = list(zip(*yukawa, strict=True))
    pd = [dot(row, col) for col in d]
    for index, (tail, dt, counts, inv, traces, common) in enumerate(reversed(samples), 1):
        matrix = [[m0[j][i]+dot(counts, [m[j][i] for m in matrices])
                   for i in FAMILIES] for j in FAMILIES]
        projected = [p0[j]+dot(counts, [m[j] for m in p_matrices]) for j in FAMILIES]

        def speed(vector, errors):
            gauge_rate = []
            for j in FAMILIES:
                cross = sum(abs(charge_rows[f][j])*errors[f]*traces[f] for f in FAMILIES)
                gauge_rate.append((projected[j]+dot(vector, matrix[j])+signed_radius(cross/(2*pi)))*inv[j]**2)
            trace_source = dot(traces, errors)
            matrix_rate = []
            for f in FAMILIES:
                bound = (6*traces[f]+abs(common[f]))*errors[f]+2*(3 if f < 2 else 1)*trace_source
                if f < 2:
                    bound += 3*traces[1-f]*(errors[f]+errors[1-f])
                matrix_rate.append(abs(pd[f]+dot(vector, d[f]))+bound/loop)
            return gauge_rate, matrix_rate

        trial = [v+signed_radius(16*dt) for v in eta]
        trial_r = [(v+dt/8).upper() for v in radii]
        a, b = speed(trial, trial_r)
        assert all(abs(v) < 16 for v in a) and all(v < arb(1)/8 for v in b)
        tube = [v+dt*arb(0).union(r) for v,r in zip(eta, a, strict=True)]
        tube_r = [(v+dt*r).upper() for v,r in zip(radii, b, strict=True)]
        a, b = speed(tube, tube_r)
        ds += dt*sum(traces[f]*(pd[f]+dot(tube, d[f])) for f in FAMILIES)
        if tail:
            history.append((tube, inv))
        eta = [v+dt*r for v,r in zip(eta, a, strict=True)]
        radii = [(v+dt*r).upper() for v,r in zip(radii, b, strict=True)]
        if index == steps:
            assert tail
            prefix_lam = [p+r for p,r in zip(row,eta,strict=True)]
            start_inv = [1/a for a in start]
            assert all(a > 3 for a in start)
            strength = arb(0).union(1)
            velocity = [-b-dot(m,start_inv)+strength*dot(y,start_traces)
                        for b,m,y in zip(flow.b0,flow.m0,yukawa,strict=True)]
            trace = dot((3,3,1),start_traces)
            h_speed = []
            for f in FAMILIES:
                other = start_traces[1-f] if f < 2 else 0
                scalar = 2*(trace-4*pi*dot(charge_rows[f], start_inv))
                h_speed.append(start_traces[f]*(3*(start_traces[f]+other)+abs(scalar))/loop)
            dl = dot(prefix_lam, velocity)+signed_radius(dot(radii, h_speed))
    history.reverse()

    def correction(q, event):
        a = bisect_left(grid, event.lower())-1
        b = bisect_right(grid, event.upper())-1
        assert 0 <= a <= b < len(history)
        return hull(dot(vector, flow.b[q])+dot(
            [p+dot(vector, col) for p,col in zip(p_matrices[q],matrices[q],strict=True)], inv)
                    for vector, inv in history[a:b+1])

    changes, w_effect = [], []
    # Only 18 rank bands per charge; twelve target copies share the same event.
    for q, (refs, targets) in enumerate(zip(reference, target, strict=True)):
        change = [correction(q, event) for event, _ in events[q][:len(refs)+len(targets)]]
        changes.append(change[len(refs):])
        w_effect.append(sum(change[:len(refs)])+12*sum(changes[-1]))
    return changes, w_effect, ds, dl


def parameter_intervals(lo, hi, count):
    points = [lo+(hi-lo)*arb(k)/count for k in range(count+1)]
    return [a.union(b) for a,b in zip(points,points[1:])]


def paired_bounds(model, reference, first, second):
    flow = model.gauge
    target = [[a.union(b) for a,b in zip(x,y,strict=True)]
              for x,y in zip(first,second,strict=True)]
    table, thresholds = model.raw["threshold_table"](flow, reference, target)
    target_differences = [[12*(a-b) for a,b in zip(x,y,strict=True)]
                          for x,y in zip(first,second,strict=True)]
    p1, p2 = flow.rows
    separator = tuple(b-a/8 for a,b in zip(p1,p2,strict=True))
    rows = (*flow.rows, separator)
    beta = [[dot(row,b) for b in flow.b] for row in rows]
    kappa = [sum(b*sum(d) for b,d in zip(row,target_differences,strict=True)) for row in beta]
    wl, ll = model.true_faces
    reports = []
    for i,w in enumerate(parameter_intervals(*wl, W_PARTS)):
        shift_gradient = (0,5/(1+5*w),-5/(1-5*w),-1/(1-w)-4/(1+4*w),0)
        for j,length in enumerate(parameter_intervals(*ll, L_PARTS)):
            data = profile(model,table,w,length,STEPS)
            record = {"w_L_parts": [i,j], "inverse_alpha_lower": data[4]}
            residuals, w_slopes, l_slopes, deltas, feedbacks = [], [], [], [], []
            same_strength = []
            for row, b, k in zip(rows,beta,kappa,strict=True):
                response, w_effect, feedback, dl = adjoint(flow,row,reference,target,data)
                perturbation = sum(dot(r,d) for r,d in zip(response,target_differences,strict=True))
                deltas.append(perturbation)
                feedbacks.append(feedback)
                same_strength.append(k+perturbation)
                residuals.append(same_strength[-1]+signed_radius(feedback))
                w_slopes.append(dot(shift_gradient,[117*v+r for v,r in zip(b,w_effect,strict=True)]))
                l_slopes.append(dl)
            record.update(threshold_correction=deltas, strength_derivative=feedbacks,
                          same_strength_difference=same_strength, difference=residuals,
                          w_derivative=w_slopes, L_derivative=l_slopes)
            reports.append(record)
    return kappa, thresholds, reports


def evidence(seed, model, reference, first, second):
    kappa, thresholds, rows = paired_bounds(model,reference,first,second)
    bounds = seed["bounds"]
    fields = ("threshold_correction", "strength_derivative", "same_strength_difference",
              "difference", "w_derivative", "L_derivative")
    summary = {key: [hull(r[key][i] for r in rows) for i in range(len(kappa))]
               for key in fields}
    first_w, _, separator_w = summary["w_derivative"]
    first_difference, _, separator_difference = summary["difference"]
    assert first_w < 0 < separator_w
    assert first_difference < 0 and separator_difference < 0
    first_length, _, separator_length = summary["L_derivative"]

    def multiply(a, b):
        return endpoint_operation(mul, a, b)

    def divide(a, b):
        assert not b.contains(0)
        return endpoint_operation(truediv, a, b)

    determinant = multiply(first_w, separator_length)-multiply(separator_w, first_length)
    assert determinant < 0
    # If both roots exist, the secant matrix maps (w_a-w_b,L_a-L_b)
    # to minus the residual difference at the second root's parameters.
    length_gap = divide(multiply(separator_w, first_difference)
                        -multiply(first_w, separator_difference), determinant)
    w_gap = divide(multiply(first_difference, separator_length)
                   -multiply(separator_difference, first_length), determinant)
    assert length_gap > 0 and w_gap > 0
    return {
        "K_e12": [bounds(k) for k in kappa], "thresholds": thresholds,
        "minimum_inverse_alpha_lower_e12": bounds(min(r["inverse_alpha_lower"] for r in rows))[0],
        "maximum_root_count_per_target_per_reference_per_strength": 1,
        "reference_area": {"excluded": "1", "uncovered": "0"},
        "strictly_separated_at_equal_Q": True,
        "mean_jacobian_determinant_e12": bounds(determinant),
        "root_L_first_minus_second_e12": bounds(length_gap),
        "root_Q_first_over_second_e12": bounds(length_gap.exp()),
        "root_w_second_minus_first_e12": bounds(w_gap),
        "flow_parts_e12": [
            {key: (value if key == "w_L_parts" else bounds(value)[0] if key == "inverse_alpha_lower"
                   else [bounds(v) for v in value]) for key,value in record.items()} for record in rows
        ],
        **{key+"_e12": [bounds(v) for v in axes] for key, axes in summary.items()},
    }


def replay(args, scratch):
    seed, forecast, model = public_model(args.repository, scratch)
    targets = []
    zeros = {}
    for n in TARGETS:
        height, zeros[n] = seed["certify_zero"](n, forecast["theta"])
        energies = seed["spectra"](model,height)
        targets.append([[v.log()/2-arb(32).log() for v in levels] for levels in energies])
        zeros[n]["target_energies_e12"] = [[seed["bounds"](v) for v in rr] for rr in energies]
    reference = global_reference(model.arcs, model.raw["CHARGES"], model.raw["HEAVY_TEST"])
    p1, p2 = model.gauge.rows
    bare_beta = (arb(41)/10, -arb(19)/6, arb(-7))
    assert all(a.overlaps(b) for a,b in zip(bare_beta, model.gauge.flow["sm"]["BETA"], strict=True))
    assert 115*41*3+333*19*5-218*7*30 == 0
    assert dot(p1, model.gauge.b0).contains(0)
    separator = [b-a/8 for a,b in zip(p1,p2,strict=True)]
    return {
        "format": STEM+"/v1", "public_sources_commit": PIN, "targets": zeros,
        "partitions": {"w": W_PARTS, "L": L_PARTS, "steps_per_segment": STEPS},
        "rows_e12": [[seed["bounds"](v) for v in row] for row in (p1,p2,separator)],
        "strength_domain": [[0,1],[0,1]],
        "reference_log_bands_e12": [[seed["bounds"](v) for v in row] for row in reference],
        **evidence(seed,model,reference,*targets),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[3])
    parser.add_argument("--scratch", type=Path, default=Path(".cache"))
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    with TemporaryDirectory(prefix=STEM+"-", dir=args.scratch) as directory:
        report = replay(args,Path(directory))
    print(json.dumps(report,sort_keys=True,separators=(",",":"),allow_nan=False))


if __name__ == "__main__":
    main()
