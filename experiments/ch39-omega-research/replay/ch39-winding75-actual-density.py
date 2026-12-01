"""Replay closed source rectangles for magnetic windings 75 and 344."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from io import StringIO
import json
import os
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb_mat, arb, ctx


PIN = "fcb5c88f840f89138ca3ed7ab9a12858fc331fbd"
MAGNETIC_POINT = "b54bd8af"
SINGLE_ZERO_SOURCE = "a229c3f2c281e1435a81acc6551833306f36ae2bdb5c916259ebed800824f977"
GAUGE_CONTINUATION_SOURCE = "c62f320033114cf22f5e206c8549b021f40a841f90b170919b1f9b9f4a21dfc7"
GAUGE_CONTINUATION_OUTPUT = "eda4ed46849bf92b58a37bec26e17bcaa5b1e22780c47ed94ec1d51c33027fec"
GAUGE_NEIGHBORHOOD_OUTPUT = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
FREQUENCY_SOURCE = "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84"

DENOMINATOR = 10**9
SCALE = 10**12
INVERSE_ERROR = Fraction(1, 10**9)
DEGREE = 18
BOXES = {
    75: ((498146100, 498152100), (511166600, 511171000)),
    344: ((498150300, 498152000), (511166600, 511168600)),
}
INDICES = {75: (3, 3, 0, 1), 344: (3, 3, 0, 0)}
GAPS_75 = (900000000, 90000000, 90000000000, 900000000)


def emit(row):
    print(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def rational_box(endpoints, denominator):
    return tuple(tuple(Fraction(v, denominator) for v in axis) for axis in endpoints)


def contains(outer, inner):
    return all(a <= c < d <= b for (a, b), (c, d) in zip(outer, inner, strict=True))


def area(box):
    (a, b), (c, d) = box
    return (b-a)*(d-c)


def ticks(value):
    return int((SCALE*value).lower().floor().unique_fmpz())


def wilson_bound(schur):
    return 1/(10+100*(20+400/schur))


def gauge_bounds(sources, scratch, target, reference):
    raw = StringIO()
    with redirect_stdout(raw):
        runpy.run_path(str(sources/"ch39-all-strength-gauge-root-neighborhood.py"),
                       run_name="__main__")
    content = raw.getvalue().encode()
    assert sha256(content).hexdigest() == GAUGE_NEIGHBORHOOD_OUTPUT
    gauge = json.loads(content)
    assert gauge["root_count_lower"] == 1 and gauge["strength"] == [0, 1]
    for key, turns, number in (("target", target, 36), ("reference", reference, 35)):
        tile = gauge[key]
        assert tile["zero"] == number
        d = tile["denominator"]
        assert all(arb(a)/d < u < arb(b)/d
                   for (a, b), u in zip(tile["endpoints"], turns, strict=True))
    witness = scratch/"neighborhood.json"
    witness.write_bytes(content)
    continuation = runpy.run_path(str(sources/"ch39-all-strength-gauge-root-continuation.py"))
    raw = StringIO()
    argv = sys.argv
    try:
        sys.argv = [continuation["__file__"], str(witness)]
        with redirect_stdout(raw):
            continuation["main"]()
    finally:
        sys.argv = argv
    check = json.loads(raw.getvalue())
    output_sha = sha256(raw.getvalue().encode()).hexdigest()
    assert output_sha == GAUGE_CONTINUATION_OUTPUT
    assert check["target"] == gauge["target"] and check["reference"] == gauge["reference"]
    assert 0 < check["contraction_upper_e12"] < SCALE
    assert all(v > 0 for row in check["strict_inward_margins_e12"] for v in row)
    emit({"kind": "gauge", "baseline": PIN, "count_in_parameter_box": 1,
          "strength": gauge["strength"], "parameter_box": [["-0.435", "-0.427"], ["28.51", "28.76"]],
          "neighborhood_sha256": GAUGE_NEIGHBORHOOD_OUTPUT, "continuation_sha256": output_sha, **check})
    return rational_box(gauge["target"]["endpoints"], gauge["target"]["denominator"])


def actual_points(kernel, point, certifier, target, as_arb):
    data = kernel.base, as_arb(INVERSE_ERROR), kernel.hops, kernel.links
    for h, indices in INDICES.items():
        for k, expected in enumerate(indices, 1):
            received = point["wrapped"](tuple(h*k*u for u in target))
            record = point["arb_contract"](certifier, data, received)
            assert record["I"] == expected
            if h == 75:
                assert record["schur_ticks"] == GAPS_75[k-1]
            emit({"kind": "actual_point", "h": h, "k": k, **record})


def uniform_gap(kernel, prior, box, multiple):
    center = tuple(prior.GRID*multiple*(a+b)/2 % prior.GRID for a, b in box)
    radii = tuple(prior.GRID*multiple*(b-a)/2 for a, b in box)
    variation = kernel.variation(*radii)
    coarse = Fraction(710, 113)*DEGREE*max(radii)/prior.GRID
    assert variation < prior.as_arb(coarse)
    # Reuse the published checked residual, including the complete inverse error.
    # NumPy proposes the basis and its real diagonal. Arb encloses their errors.
    spectrum, vectors, metric, error = kernel.eigh_certificate(
        kernel.matrix(*center), kernel.numeric_matrix(*center))
    metric_upper = 1+metric
    absolute = np.abs(spectrum)
    index = int(np.count_nonzero(spectrum < 0))-518
    gap = (arb(float(absolute.min()))-error)/metric_upper-variation
    if ticks(gap) > 0:
        return index, ticks(gap), "norm"

    # Split off the cluster near zero. Signed inequalities at all four vertices
    # apply to the whole affine low block by convexity in the two source angles.
    low = absolute < max(0.09, 3.5*float(variation))
    if not 0 < np.count_nonzero(low) <= 32:
        return None
    high_gap = arb(float(absolute[~low].min()))-error-metric_upper*variation
    if not high_gap > 0:
        return None
    columns = acb_mat(vectors[:, low].tolist())
    adjoint = columns.conjugate().transpose()
    diagonal = acb_mat(np.diag(spectrum[low]).tolist())
    identity = np.eye(columns.ncols())
    negative = int(np.count_nonzero(spectrum[low] < 0))
    u, v = radii
    projected, action_norms, remainders = [], [], []
    for delta in ((u, v), (u, -v)):
        action, remainder = kernel.changes(*center, *delta, columns)
        linear = adjoint*action
        projected.extend(prior.hermitian_gap(diagonal+sign*linear, identity, negative)
                         for sign in (-1, 1))
        action_norms.append(prior.norm_thin(action))
        remainders.append(remainder)
    remainder = metric_upper*max(remainders)
    cross = error+metric_upper.sqrt()*max(action_norms)+remainder
    low_gap = min(projected)-error-remainder-cross**2/high_gap
    if not low_gap > 0:
        return None
    # Undo the high-block elimination and then the trial-basis congruence.
    gap = min(high_gap.lower(), low_gap.lower())/(metric_upper*(1+cross/high_gap)**2)
    gap_ticks = ticks(gap)
    if gap_ticks > 0:
        return index, gap_ticks, "projection"
    return None


def certify_rectangle(kernel, prior, box, h, k, expected, cuts=()):
    result = uniform_gap(kernel, prior, box, h*k)
    if result is not None:
        index, gap_ticks, method = result
        assert index == expected, (h, k, box, index)
        gap = Fraction(gap_ticks, SCALE)
        row = {"kind": "leaf", "h": h, "k": k, "cuts": list(cuts), "I": index,
               "closed_source_box": [[str(v) for v in axis] for axis in box],
               "method": method, "schur_gap_lower": str(gap),
               "wilson_gap_lower": str(wilson_bound(gap))}
        emit(row)
        return 1, gap_ticks
    assert len(cuts) < 3, (h, k, box)
    axis = max(range(2), key=lambda i: box[i][1]-box[i][0])
    a, b = box[axis]
    pivot = (a+b)/2
    halves = [list(box), list(box)]
    halves[0][axis] = (a, pivot)
    halves[1][axis] = (pivot, b)
    left, right = (certify_rectangle(kernel, prior, tuple(half), h, k, expected, (*cuts, side))
                   for side, half in enumerate(halves))
    return left[0]+right[0], min(left[1], right[1])


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="directory extracted from the pinned public ZIP")
    parser.add_argument("--scratch", type=Path, default=Path("."),
                        help="parent directory for transient gauge JSON")
    args = parser.parse_args()
    sources = args.baseline.resolve()
    source = Path(__file__).resolve().with_name("ch39-zero36-small-magnetic-winding.py")
    assert sha256(source.read_bytes()).hexdigest() == SINGLE_ZERO_SOURCE
    point = runpy.run_path(str(source))
    assert point["BASELINE"] == PIN
    for name, expected in point["SOURCES"].items():
        assert sha256((sources/f"{name}.py").read_bytes()).hexdigest() == expected, name
    assert sha256((sources/"ch39-all-strength-gauge-root-continuation.py").read_bytes()
                  ).hexdigest() == GAUGE_CONTINUATION_SOURCE
    frequency = Path(__file__).resolve().with_name("ch39-six-magnetic-box-frequency.md")
    assert sha256(frequency.read_bytes()).hexdigest() == FREQUENCY_SOURCE
    sys.path.insert(0, str(sources))
    ctx.prec, ctx.threads = 160, 1
    slopes = import_module("ch39-free-reference-real-zero-candidates").arb_slopes()
    target, target_record = point["indexed_turns"](36, slopes)
    reference, reference_record = point["indexed_turns"](35, slopes)
    emit({"kind": "zeros", "target": target_record, "reference": reference_record,
          "magnetic_point_commit": MAGNETIC_POINT, "frequency_source_sha256": FREQUENCY_SOURCE})
    with TemporaryDirectory(prefix="ch39-winding75-", dir=args.scratch) as folder:
        gauge_box = gauge_bounds(sources, Path(folder), target, reference)
    boxes = {h: rational_box(endpoints, DENOMINATOR) for h, endpoints in BOXES.items()}
    assert contains(gauge_box, boxes[75]) and contains(boxes[75], boxes[344])
    ctx.prec = 128
    prior = import_module("ch39-newton-remainder-magnetic")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    assert prior.ERROR == INVERSE_ERROR
    kernel = prior.Kernel(prior.prepare())
    degree = Counter()
    for x, y, _, p, q in kernel.links:
        degree[x] += abs(p)+abs(q)
        degree[y] += abs(p)+abs(q)
    assert kernel.n == 1036 and len(degree) == 259 and len(kernel.links) == 425
    assert max(degree.values()) == DEGREE
    actual_points(kernel, point, certifier, target, prior.as_arb)
    # A square about a dyadic approximation to the actual input uses only Weyl.
    dyadic_grid = 2**48
    center = tuple(Fraction(int((u.mid()*dyadic_grid+arb(1)/2).floor().unique_fmpz()),
                            dyadic_grid) for u in target)
    endpoint_error = Fraction(1, dyadic_grid)
    assert all(abs(u-prior.as_arb(c)) < prior.as_arb(endpoint_error)
               for u, c in zip(target, center, strict=True))
    radius = Fraction(1, 200000000)
    baseline = tuple((c-radius, c+radius) for c in center)
    assert contains(gauge_box, baseline)
    baseline_gaps = [Fraction(gap, SCALE)-Fraction(710, 113)*DEGREE*k*75*(radius+endpoint_error)
                     for k, gap in enumerate(GAPS_75, 1)]
    assert min(baseline_gaps) > 0
    emit({"kind": "point_gap_square", "center": list(map(str, center)), "radius": str(radius),
          "area": str(area(baseline)), "center_error": str(endpoint_error),
          "schur_gap_lower": list(map(str, baseline_gaps))})
    for h, box in boxes.items():
        groups = [certify_rectangle(kernel, prior, box, h, k, expected)
                  for k, expected in enumerate(INDICES[h], 1)]
        emit({"kind": "rectangle", "h": h, "source_box": BOXES[h], "denominator": DENOMINATOR,
              "indices": INDICES[h], "area": str(area(box)), "leaves_by_k": [n for n, _ in groups],
              "schur_gap_lower_e12_by_k": [g for _, g in groups]})
    for box in boxes.values():
        assert box[0][1] < Fraction(1, 2) or box[0][0] > Fraction(1, 2)
    in_joint = all(prior.as_arb(a) < u < prior.as_arb(b)
                   for (a, b), u in zip(boxes[344], target, strict=True))
    assert in_joint
    emit({"kind": "summary", "reference_zero": 35, "actual_joint_witness": 36,
          "direct_area": {str(h): str(area(box)) for h, box in boxes.items()},
          "direct_joint_area": str(area(boxes[344])),
          "with_simultaneous_sign_reversal": {str(h): str(2*area(box)) for h, box in boxes.items()},
          "joint_with_simultaneous_sign_reversal": str(2*area(boxes[344]))})


if __name__ == "__main__":
    main()
