"""Exact Fourier support of the native 19-site charge-one cubic spectral trace."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
GEOMETRY_SHA = "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"
WINDING_SHA = "a229c3f2c281e1435a81acc6551833306f36ae2bdb5c916259ebed800824f977"
FREQUENCIES = ((1, 0), (0, 1), (1, -1))
EXPECTED = {
    (1, 0): ((52, 504, 724), (68, 544, 724), (152, 292, 724),
             (172, 216, 724), (200, 244, 724), (296, 372, 724), (372, 632, 724)),
    (0, 1): ((52, 632, 804), (68, 544, 804), (152, 292, 804),
             (172, 296, 804), (200, 244, 804), (216, 372, 804), (372, 504, 804)),
    (1, -1): ((32, 724, 804), (200, 724, 804)),
}


def emit(kind, **fields):
    print(json.dumps({"kind": kind, **fields}, sort_keys=True, allow_nan=False), flush=True)


def negative(u):
    return tuple(-a for a in u)


def address(chord):
    return int(chord == 724), int(chord == 804)


def rational_potential(site):
    s = sum(site)
    return Fraction(20000*(s-35)*(s-49)**2-6) - Fraction(2*(s-35), 7)


def ball(q):
    return arb(q.numerator)/q.denominator


def triangle_real(chords):
    # Real part of the oriented loop transport, via normalized spin projectors.
    r = 867
    return ((-1)**chords.count(200) * arb(r).sqrt() * (8*r-sum(chords))
            / arb((4*r-chords[0])*(4*r-chords[1])*(4*r-chords[2])).sqrt())


def reflection(model, edges):
    sites = model["sites"]
    swap = [sites.index((y, x, z)) for x, y, z in sites]
    assert all(swap[swap[i]] == i for i in range(19))
    assert all((i < 9) == (swap[i] < 9) for i in range(19))
    for i, j in edges:
        d, u = edges[i, j]
        a, b = swap[i], swap[j]
        other_d, v = edges[min(a, b), max(a, b)]
        if a > b:
            v = v.conjugate()
        assert d == other_d and v.overlaps(u.conjugate())
        # On moving edges the reflection preserves the outer -> inner orientation.
        if d in (724, 804):
            assert i < 6 <= j < 9 and a < 6 <= b < 9
    return swap


def cubic_coefficients(model):
    sites = model["sites"]
    edges = {(i, j): (d, u) for i, j, d, u in model["edges"]}
    assert len(sites) == 19 and len(edges) == 135
    assert set(sites) == {s for s in product(range(30), repeat=3)
                          if sum(v*v for v in s) == 867}
    assert set(edges) == {(i, j) for i, j in combinations(range(19), 2)
                          if sum((a-b)**2 for a, b in zip(sites[i], sites[j])) <= 804}
    assert all(d == sum((a-b)**2 for a, b in zip(sites[i], sites[j]))
               for (i, j), (d, _) in edges.items())
    swap = reflection(model, edges)

    counts = defaultdict(Counter)
    direct = defaultdict(acb)
    for i, j, k in combinations(range(19), 3):
        if not all(e in edges for e in ((i, j), (j, k), (i, k))):
            continue
        d, u = edges[i, j]
        e, v = edges[j, k]
        f, w = edges[i, k]
        frequency = tuple(a+b-c for a, b, c in zip(address(d), address(e), address(f)))
        chords = tuple(sorted((d, e, f)))
        phase = u*v*w.conjugate()
        assert phase.real.overlaps(triangle_real(chords))
        direct[frequency] -= 3*phase
        direct[negative(frequency)] -= 3*phase.conjugate()
        representative = frequency if frequency in (*FREQUENCIES, (0, 0)) else negative(frequency)
        assert representative in (*FREQUENCIES, (0, 0))
        counts[representative][chords] += 1

    assert sum(sum(group.values()) for group in counts.values()) == 529
    assert sum(counts[0, 0].values()) == 433 and len(counts[0, 0]) == 77
    for frequency, triples in EXPECTED.items():
        assert counts[frequency] == Counter({triple: 6 for triple in triples})

    degree = [sum(i in edge for edge in edges) for i in range(19)]
    diagonal = [rational_potential(s)+d for s, d in zip(sites, degree)]
    assert all(ball(x).overlaps(v+d) for x, v, d in zip(diagonal, model["V"], degree))
    constant = sum(x**3 for x in diagonal) + 3*sum(diagonal[i]+diagonal[j] for i, j in edges)
    direct[0, 0] += ball(constant)

    coefficients = {}
    for frequency, group in counts.items():
        factor = 6 if frequency == (0, 0) else 3
        value = -factor*sum(n*triangle_real(triple) for triple, n in group.items())
        if frequency == (0, 0):
            value += ball(constant)
        coefficients[frequency] = value
        coefficients[negative(frequency)] = value
    assert set(coefficients) == set(direct)
    for frequency, value in coefficients.items():
        assert direct[frequency].real.overlaps(value)
        assert direct[frequency].imag.contains(0)
        assert not value.contains(0)
    for frequency, low, high in (((1, 0), "-89.641", "-89.639"),
                                 ((0, 1), "-89.702", "-89.700"),
                                 ((1, -1), "-.120", "-.119")):
        assert arb(low) < coefficients[frequency] < arb(high)

    emit("fourier", reflection=swap, diagonal_contribution=str(constant),
         coefficients=[{"frequency": list(f), "coefficient": v.str(24)}
                       for f, v in sorted(coefficients.items())],
         triangle_groups=[{"frequency": list(f), "triples_and_counts":
                           [[*triple, n] for triple, n in sorted(group.items())]}
                          for f, group in sorted(counts.items())])
    return coefficients


def integer_symmetries(coefficients):
    support = set(coefficients)-{(0, 0)}
    assert support == set(FREQUENCIES) | {negative(f) for f in FREQUENCIES}
    # M^T is determined by the images a,b of the two coordinate vectors.
    # Full rank and support permutation are necessary by Fourier uniqueness.
    support_maps, affine_maps, linear_maps = [], [], []
    for a, b in permutations(sorted(support), 2):
        determinant = a[0]*b[1]-a[1]*b[0]
        if determinant == 0:
            continue
        image = {tuple(u*a[j]+v*b[j] for j in range(2)) for u, v in support}
        if image != support:
            continue
        assert abs(determinant) == 1
        # a,b as rows of M (columns of M^T).
        matrix = (a, b)
        support_maps.append(matrix)
        pairs = [(f, tuple(f[0]*a[j]+f[1]*b[j] for j in range(2))) for f in support]
        if all(abs(coefficients[f]).overlaps(abs(coefficients[g])) for f, g in pairs):
            affine_maps.append(matrix)
        if all(coefficients[f].overlaps(coefficients[g]) for f, g in pairs):
            linear_maps.append(matrix)
    expected = [((-1, 0), (0, -1)), ((1, 0), (0, 1))]
    assert len(support_maps) == 12
    assert sorted(affine_maps) == sorted(linear_maps) == expected
    # Both survivors preserve the real coefficients, so e^{2pi i b_j}=1.
    emit("maps", support_maps=support_maps, linear_maps=linear_maps,
         affine_maps=[{"M": m, "translation_mod_1": [0, 0]} for m in affine_maps])


def actual_angle_counterexample(model, coefficients):
    height = acb.zeta_zero(36).imag
    assert acb.zeta_zero(36).real == arb(1)/2
    scale = 2**24
    cell = int((height*scale).floor().unique_fmpz())
    cuts = (arb(cell)/scale, arb(cell+1)/scale)
    assert cuts[0] < height < cuts[1]
    assert [int(t.zeta_nzeros().unique_fmpz()) for t in cuts] == [35, 36]
    phases = model["phases"](height)
    path = ROOT/"ch39-continuum-arc-two-loop.py"
    assert sha256(path.read_bytes()).hexdigest() == (
        "931d4a0879c53f5591f036128d8e381e5160edd90b23bb0a664d04ca3d49acb3")
    light_levels = run_path(str(path))["light_levels"]
    ctx.prec, ctx.threads = 192, 1
    traces, determinants, light_spectra = [], [], []
    for h in (1, 75):
        moved = {d: phase**h for d, phase in phases.items()}
        matrix = model["matrix"](0, moved)
        trace = (matrix*matrix*matrix).trace()
        determinant = matrix.det()
        polynomial = sum(c*moved[724]**u*moved[804]**v
                         for (u, v), c in coefficients.items())
        assert trace.overlaps(polynomial) and trace.imag.contains(0)
        assert determinant.imag.contains(0) and determinant.real > 0
        traces.append(trace.real)
        determinants.append(determinant.real)
        levels = light_levels(model, moved, charge=1, scan=(0, 16),
                              heavy_bound=arb(20000), radius_text="1e-10")
        light_spectra.append(levels)
        emit("actual_spectrum", zero=36, winding=h, height=height.str(25),
             height_cell=[cell, cell+1, scale], cubic_trace=trace.real.str(46),
             determinant=determinant.real.str(25), light_squared_levels=[v.str(12) for v in levels])
    difference = traces[0]-traces[1]
    ratio = determinants[1]/determinants[0]
    assert arb("149.003") < difference < arb("149.005")
    assert arb("1.123") < ratio < arb("1.124")
    first, wound = light_spectra[0][0], light_spectra[1][0]
    assert arb("1.42317") < first < arb("1.42318")
    assert arb("1.68661") < wound < arb("1.68662")
    assert first < wound
    emit("actual_difference", cubic_trace_1_minus_75=difference.str(25),
         determinant_75_over_1=ratio.str(25),
         lowest_light_level_75_minus_1=(wound-first).str(12))


def magnetic_witness():
    # Reuse exactly the public winding proof's fixed source set and helpers.
    path = ROOT/"ch39-zero36-small-magnetic-winding.py"
    assert sha256(path.read_bytes()).hexdigest() == WINDING_SHA
    winding = run_path(str(path))
    for name, expected in winding["SOURCES"].items():
        assert sha256((ROOT/f"{name}.py").read_bytes()).hexdigest() == expected
    ctx.prec, ctx.threads = 160, 1
    clock = import_module("ch39-free-reference-real-zero-candidates")
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    numerical = import_module("ch39-newton-remainder-magnetic")
    slopes = clock.arb_slopes()
    target, target_record = winding["indexed_turns"](36, slopes)
    reference, _ = winding["indexed_turns"](35, slopes)
    gauge = winding["gauge_certificate"](ROOT, target, reference)
    cover = magnetic.old_zero_cover()
    assert len(cover) == 14400
    assert magnetic.digest(sorted(cover)) == "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    cell = winding["containing_cell"](target, cover)
    assert cell == (255, 261) and gauge["target_index"] == 0
    emit("magnetic_fixed", zero=36, winding=1, closed_zero_cell=cell,
         I=0, phase=target_record["turns_approx"])

    with ctx.workprec(128):
        kernel = numerical.Kernel(numerical.prepare())
        error = magnetic.INVERSE_ERROR
        data = kernel.base, ball(error), kernel.hops, kernel.links
        indices = []
        for k in range(1, 5):
            turns = winding["wrapped"](tuple(75*k*t for t in target))
            result = winding["arb_contract"](certifier, data, turns)
            indices.append(result["I"])
            emit("magnetic_witness", zero=36, winding=75, power=k, **result)
        assert indices == [3, 3, 0, 1]
    emit("magnetic_comparison", zero=36, fixed_first_index=0, new_indices=indices)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    ctx.prec, ctx.threads = 192, 1
    geometry_path = ROOT/"ch39-arc-relative-determinant.py"
    assert sha256(geometry_path.read_bytes()).hexdigest() == GEOMETRY_SHA
    model = run_path(str(geometry_path))
    coefficients = cubic_coefficients(model)
    integer_symmetries(coefficients)
    actual_angle_counterexample(model, coefficients)
    magnetic_witness()


if __name__ == "__main__":
    main()
