"""Verify affine clock symmetries and a two-winding threshold control."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
CLOCKS = (724, 804)
CHARGES = (1, -4, 6, 2, -3)
MONITOR = (115, -333, 218)
TARGET = 89706
BASELINE_INPUT = "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee"
BASELINE_RUN = "ba9957e3aecb5c0045e7e1290124067d3addd87b9562b767592e70f876750df0"


def load(name):
    return run_path(str(ROOT / f"ch39-{name}.py"))


def trace_coefficients(model):
    """Nonzero-frequency coefficients of Tr(M_1(0)^3)."""
    addresses = {724: (1, 0), 804: (0, 1)}
    edges = {(i, j): (u, addresses.get(d, (0, 0))) for i, j, d, u in model["edges"]}
    assert len(edges) == 135
    coeff = defaultdict(acb)
    triangles = 0
    for i, j, k in combinations(range(len(model["sites"])), 3):
        if not all(edge in edges for edge in ((i, j), (j, k), (i, k))):
            continue
        triangles += 1
        (a, p), (b, q), (c, r) = (edges[edge] for edge in ((i, j), (j, k), (i, k)))
        word = tuple(x + y - z for x, y, z in zip(p, q, r, strict=True))
        value = -3 * a * b * c.conjugate()
        coeff[word] += value
        coeff[tuple(-x for x in word)] += value.conjugate()
    assert triangles == 529
    del coeff[0, 0]
    representatives = ((1, 0), (0, 1), (1, -1))
    assert set(coeff) == {(s * i, s * j) for i, j in representatives for s in (-1, 1)}
    values = [coeff[word] for word in representatives]
    assert all(v.imag.contains(0) and v.real < 0 for v in values)
    assert all(not abs(a).overlaps(abs(b)) for a, b in combinations(values, 2))

    # An odd coordinate reflection at all sites conjugates the fixed links.
    # Its spatial pullback preserves both oriented clock addresses exactly.
    sites = model["sites"]
    reflection = tuple(sites.index((x, z, y)) for x, y, z in sites)
    for site, i in zip(sites, reflection, strict=True):
        coordinate_sum = sum(site)
        assert sum(sites[i]) == coordinate_sum
        expected = 20000 * (coordinate_sum - 35) * (coordinate_sum - 49)**2
        expected -= 6 + 2 * arb(coordinate_sum - 35) / 7
        assert (model["V"][i] - expected).contains(0)
    lengths = {(i, j): d for i, j, d, _ in model["edges"]}
    for (i, j), (unit, word) in edges.items():
        a, b = reflection[i], reflection[j]
        edge = tuple(sorted((a, b)))
        other, address = edges[edge]
        if a > b:
            other = other.conjugate()
            address = tuple(-x for x in address)
        assert lengths[edge] == lengths[i, j] and address == word
        assert (other - unit.conjugate()).contains(0)
    return triangles, {str(word): abs(coeff[word]).str(14) for word in representatives}


def projection_weights(flow, row):
    pi = arb.pi()
    probe = tuple(arb(n) / 1000 for n in (36, 28, 33))
    beta = [sum(a * b for a, b in zip(row, bvec, strict=True))
            for bvec, _ in flow["species"]]
    two_loop = [sum(a * b * g for a, matrix_row in zip(row, matrix, strict=True)
                    for b, g in zip(matrix_row, probe, strict=True))
                for _, matrix in flow["species"]]
    return [b / (2 * pi) + c / (8 * pi**2) for b, c in zip(beta, two_loop, strict=True)]


def spectrum(tower, model, phases):
    spectra = [tower["light_levels"](model, phases, charge=q, scan=(0, 16),
                                   heavy_bound=arb(20000), radius_text="1e-11")
               for q in CHARGES]
    assert all(len(row) == 9 and all(0 < e < 13 for e in row) for row in spectra)
    return spectra


def verify(cover_path):
    high = load("four-high-magnetic-targets")
    cover_data = high["checked_bytes"](cover_path, high["COVER_SHA"])
    cover = json.loads(cover_data.splitlines()[-1])["cover"]
    assert cover["fine_size"] == 32768
    magnetic = high["checked_module"]("ch39-free-torus-magnetic-cover.py", high["MAGNETIC_SHA"])
    tower = load("continuum-arc-two-loop")
    equal = tower["equal"]
    model, _, _ = equal["shell"]()
    ctx.prec, ctx.threads = 160, 1

    triangles, coefficients = trace_coefficients(model)
    height, record = high["certify_height"](TARGET, model["theta"])
    assert record["fine_cell"] == [23713, 7903]
    box = high["cover_box"](magnetic, cover, record)
    assert box == (23712, 7904, 3, 3, 13000)
    with ctx.workprec(128):
        magnetic_data = magnetic["prepare"](magnetic["load_magnetic"]())
        index_certificate = magnetic["certify_box"](magnetic_data, box)
    assert index_certificate["I"] == 3

    primal = model["phases"](height)
    phases = {
        "primitive": primal,
        "both_inverted": {d: z.conjugate() for d, z in primal.items()},
        "both_shifted_pi": {d: -z for d, z in primal.items()},
        "double": {d: z**2 for d, z in primal.items()},
    }
    weights = projection_weights(equal["flow"], MONITOR)
    levels = {name: spectrum(tower, model, phase) for name, phase in phases.items()}
    original = levels["primitive"]
    assert all(a.overlaps(b) for ar, br in zip(original, levels["both_inverted"], strict=True)
               for a, b in zip(ar, br, strict=True))
    projector_ranks = {}
    for name, rows in levels.items():
        assert all(e < 2 or e > 2 for e in rows[0])
        projector_ranks[name] = sum(e < 2 for e in rows[0])
    assert projector_ranks["primitive"] == 0 and projector_ranks["double"] == 2

    def projected(rows):
        return sum(weight * sum(energy.log() for energy in row) / 2
                   for weight, row in zip(weights, rows, strict=True))

    projections = {name: projected(rows) for name, rows in levels.items()}
    assert projections["primitive"].overlaps(projections["both_inverted"])
    deltas = {name: value - projections["primitive"] for name, value in projections.items()}
    for name in ("both_shifted_pi", "double"):
        assert not deltas[name].contains(0)
        assert any(not a.overlaps(b) for ar, br in zip(original, levels[name], strict=True)
                   for a, b in zip(ar, br, strict=True))

    # Same reference, multiplicities and running parameters. Replace one target
    # spectrum by the fixed double-winding spectrum only in the control.
    reference = spectrum(tower, model, model["phases"](acb.zeta_zero(35).imag))
    log32 = arb(32).log()
    high_mass = arb(20000).log() / 2 - log32
    w, length = -arb(17) / 40, 25 * arb(10).log() / 2

    def end(last):
        positive_tables = [r + 11 * a + b for r, a, b in zip(reference, original, last, strict=True)]
        tables = [[e.log() / 2 - log32 for e in row] for row in positive_tables]
        assert all(len(row) == 117 for row in tables)
        for row, shift in zip(tables, equal["flow"]["mass_shifts"](w), strict=True):
            assert all(-8 < value + shift < 0 for value in row)
            assert high_mass + shift > 0
        return equal["taylor"]["end"]((tables[0], high_mass), w, length,
                                      species_light=tables, split_down=True)

    first, second = end(original), end(levels["double"])
    end_deltas = [(second[i] - second[1]) - (first[i] - first[1]) for i in (0, 2)]
    assert all(not d.contains(0) for d in end_deltas)
    return {
        "target": record,
        "magnetic_certificate": index_certificate,
        "triangles": triangles,
        "trace_coefficient_magnitudes": coefficients,
        "charge_order": CHARGES,
        "projection_row": MONITOR,
        "spectrum_projection_delta": {name: value.str(12) for name, value in deltas.items()},
        "charge_one_projector_rank_below_energy_two": projector_ranks,
        "energy_rank_one_charge_one": {name: rows[0][0].str(12) for name, rows in levels.items()},
        "two_loop_difference_delta": [value.str(12) for value in end_deltas],
    }


def verify_baseline(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == BASELINE_RUN
    result = json.loads(data.splitlines()[-1])
    assert result["candidate_sha256"] == BASELINE_INPUT
    assert len(result["excluded_representatives"]) == 359
    assert result["remaining_full_fine_cells"] == 0 and result["residual"] == []
    return {"excluded_representatives": 359, "excluded_with_reflection": 718, "residual": []}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_cover", type=Path, help="Pinned magnetic cover JSONL")
    parser.add_argument("--baseline-output", type=Path, help="Pinned final-stage global replay stdout")
    args = parser.parse_args()
    report = verify(args.magnetic_cover)
    if args.baseline_output is not None:
        report["baseline"] = verify_baseline(args.baseline_output)
    print(json.dumps(report, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
