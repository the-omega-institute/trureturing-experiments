"""Replay the closed gauge window for seven fixed index +3 magnetic survivors."""

import os

for variable in (
    "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "FLINT_NUM_THREADS",
):
    os.environ[variable] = "1"

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
INDICES = (94, 125, 318, 442, 614, 663, 707)
PRIOR = "ch39-real34-free-reference-gauge.py"
PRIOR_SHA = "236e222533a997a954ec4ffdabf1ed065eba45a43b8a650e0c6395e88d6d8e84"
TICKS = 10**12
REFERENCE_SIZE = 32


def emit(record):
    print(json.dumps(record, sort_keys=True), flush=True)


def load_prior():
    assert sha256((ROOT / PRIOR).read_bytes()).hexdigest() == PRIOR_SHA
    return run_path(str(ROOT / PRIOR))


def indexed_heights(prior):
    data = (ROOT / prior["HEIGHT_FILE"]).read_bytes()
    assert len(data) == 72152 * 12
    assert sha256(data).hexdigest() == prior["HEIGHTS_SHA256"]
    hardy = run_path(str(ROOT / "ch39-prime-hardy-gram-gauge.py"))
    result = {}
    for index in INDICES:
        word = int.from_bytes(data[12 * (index - 1):12 * index], "big")
        left, right = (arb(2 * word + sign) / 2**81 for sign in (-1, 1))
        counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
        signs = [hardy["sign"](t) for t in (left, right)]
        assert counts == [index - 1, index] and signs[0] * signs[1] == -1
        emit({"index": index, "height_word": word, "counts": counts, "hardy_signs": signs})
        result[index] = left.union(right)
    return result


def rational_bounds(box, scale):
    return [
        int((box.lower() * scale).lower().floor().unique_fmpz()),
        int((box.upper() * scale).upper().ceil().unique_fmpz()),
    ]


def mass_table(reference, target):
    return [ref + 12 * row for ref, row in zip(reference, target, strict=True)]


def reference_cells(tower, model, bands, size):
    """Bound the 45 reference logs on each common closed phase cell."""
    roots = [acb(0, arb.pi() * k / size).exp() for k in range(2 * size)]
    charge_grids = []
    for charge in tower["source"]["charged"]["charges"]:
        fixed, moving = tower["fixed_and_moving"](model, charge)
        for outer, inner, _, _ in moving:
            fixed[outer, outer] += 1
            fixed[inner, inner] += 1
        motion = arb(8).sqrt() * abs(charge) * arb.pi() / size
        spectra = {}
        grid = []
        for i in range(size):
            for j in range(size):
                codes = tuple((charge * (2 * k + 1)) % (2 * size) for k in (i, j))
                if codes not in spectra:
                    matrix = acb_mat(fixed)
                    for outer, inner, clock, value in moving:
                        matrix[outer, inner] = value * roots[codes[clock]]
                        matrix[inner, outer] = matrix[outer, inner].conjugate()
                    levels = tower["ordered_eigenvalues"](matrix)
                    row = []
                    for energy, (lo, hi) in zip(levels, bands[charge], strict=True):
                        a = max(lo, ((energy - motion - arb(".00007")) / arb("1.001")).lower())
                        b = min(hi, (energy + motion).upper())
                        assert 0 < a <= b
                        row.append(a.union(b).log() / 2 - arb(32).log())
                    spectra[codes] = row
                grid.append(spectra[codes])
        charge_grids.append(grid)
    return list(zip(*charge_grids, strict=True))


def projected_center(charged, tables, w, length, rows, cells):
    """Bound r*A at fixed (w,L) by using a signed derivative of each threshold."""
    equal, high = charged["equal"], charged["high"]
    flow = equal["flow"]
    dot, pi = flow["dot"], flow["pi"]
    nominal = [[mass.mid() for mass in row] for row in tables]
    values = equal["taylor"]["end"](
        (nominal[0], high), w, length, species_light=nominal, split_down=True,
    )
    samples = []
    steps = 256
    flow["evolve"](
        (tables[0], high), w, length, False, steps, heavy_span=6,
        species_light=tables, split_down=True,
        observe_heavy=lambda counts, gauge: samples.append((counts, gauge)),
    )
    assert len(samples) == steps
    dt = arb(6) / steps
    species = flow["species"]
    two_loop_factor = 8 * pi**2
    jacobians = []
    for counts, gauge in samples:
        jacobians.append([
            [
                (flow["sm"]["B"][i][j] + sum(n * B[i][j] for n, (_, B) in
                 zip(counts, species, strict=True))) * gauge[j]**2 / two_loop_factor
                for i in range(3)
            ]
            for j in range(3)
        ])
    jumps = [
        [[b / (2 * pi) + dot(row, gauge) / two_loop_factor
          for b, row in zip(beta, B, strict=True)] for _, gauge in samples]
        for beta, B in species
    ]
    shifts = flow["mass_shifts"](w)
    changes = []
    for tag, row in enumerate(tables):
        for rank, (mass, midpoint) in enumerate(zip(row, nominal[tag], strict=True)):
            if midpoint == mass:
                continue
            time = (6 + mass + shifts[tag]) / dt
            lo = int(time.lower().floor().unique_fmpz())
            hi = int(time.upper().floor().unique_fmpz())
            assert 0 <= lo <= hi < steps
            changes.append((tag, rank, lo, hi, midpoint, mass - midpoint))

    results = []
    for row in rows:
        state = list(row)
        tubes = []
        for jacobian in reversed(jacobians):
            norm_bound = max(sum(abs(v).upper() for v in col).upper() for col in jacobian)
            assert norm_bound * dt < arb(1) / 2
            speed = 2 * norm_bound * max(abs(v).upper() for v in state) + arb("1e-20")
            tube = [v + arb(0, (speed * dt).upper()) for v in state]
            rates = [dot(column, tube) for column in jacobian]
            assert all(abs(rate) < speed for rate in rates)
            state = [v + dt * rate for v, rate in zip(state, rates, strict=True)]
            tubes.append(tube)
        tubes.reverse()  # Match the forward-time gauge samples at each possible threshold.
        derivatives = [[dot(p, h) for p, h in zip(tubes, jump, strict=True)]
                       for jump in jumps]
        result = dot(row, values)
        reference_terms = []
        for tag, rank, lo, hi, midpoint, delta in changes:
            piece = derivatives[tag][lo:hi + 1]
            derivative = min(v.lower() for v in piece).union(max(v.upper() for v in piece))
            if rank < 9:
                reference_terms.append((tag, rank, midpoint, derivative, delta))
            else:
                result += derivative * delta
        # Each cell uses a single physical reference angle for all charges and ranks.
        variations = [
            sum(derivative * (cell[tag][rank] - midpoint).intersection(delta)
                for tag, rank, midpoint, derivative, delta in reference_terms)
            for cell in cells
        ]
        result += min(v.lower() for v in variations).union(max(v.upper() for v in variations))
        results.append(result)
    return results


def refined_image(charged, tables, w, length, cells):
    """Use the same Krawczyk enclosure with signed, correlated center residuals."""
    equal, high = charged["equal"], charged["high"]
    center = w.mid(), length.mid()
    (a, c), (b, d) = equal["transverse"]["sensitivity"](
        (tables[0], high), w, length, 1024, species_light=tables, split_down=True,
    )
    det = a.mid() * d.mid() - b.mid() * c.mid()
    assert not det.contains(0)
    rows = ((d.mid() / det, -b.mid() / det), (-c.mid() / det, a.mid() / det))
    # Fix a real dyadic preconditioner before projecting the endpoint.
    rows = tuple(tuple(v.mid() for v in row) for row in rows)
    assert not (rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]).contains(0)
    f = projected_center(charged, tables, *center, [(u, -u - v, v) for u, v in rows], cells)
    return tuple(
        center[i] - residual + (int(i == 0) - u*a - v*c) * (w - center[0])
        + (int(i == 1) - u*b - v*d) * (length - center[1])
        for i, ((u, v), residual) in enumerate(zip(rows, f, strict=True))
    )


def certify_window(prior, charged, tables, window, *, cells=None):
    equal, high = charged["equal"], charged["high"]
    shifts = equal["flow"]["mass_shifts"](window[0])
    for row, shift in zip(tables, shifts, strict=True):
        assert len(row) == 117 and high + shift > 0
        assert all(-6 < mass + shift < 0 for mass in row)

    box = window
    trace = []
    for _ in range(12):
        if cells is not None:
            image = refined_image(charged, tables, *box, cells)
        else:
            image = prior["endpoint_map"](equal, tables, high, *box)
        trace.append({
            "box": [rational_bounds(coordinate, TICKS) for coordinate in box],
            "image": [rational_bounds(coordinate, TICKS) for coordinate in image],
        })
        for axis, (current, mapped) in enumerate(zip(box, image, strict=True)):
            if not current.overlaps(mapped):
                gap = max(current.lower() - mapped.upper(), mapped.lower() - current.upper())
                lower = rational_bounds(gap, TICKS)[0]
                assert lower > 0 and gap > arb(lower) / TICKS
                return {"status": "excluded", "axis": ("w", "L")[axis],
                        "gap_ticks": lower, "trace": trace}
        narrowed = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
        if all(new.rad() > old.rad() * arb("0.99")
               for old, new in zip(box, narrowed, strict=True)):
            break
        box = narrowed
    return {"status": "unresolved", "trace": trace}


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads = 1
    ctx.prec = 384
    prior = load_prior()
    heights = indexed_heights(prior)
    tower = run_path(str(ROOT / "ch39-all-phase-light-tower-floor.py"))
    charged = tower["source"]["charged"]
    native = charged["equal"]["native"]
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    phases = {index: model["phases"](height) for index, height in heights.items()}

    ctx.prec = 160
    bands = tower["rank_bounds"](model)
    reference = [
        [lo.union(hi).log() / 2 - arb(32).log() for lo, hi in bands[q]]
        for q in charged["charges"]
    ]
    assert len(reference) == 5 and all(len(row) == 9 for row in reference)
    emit({"charges": list(charged["charges"]), "reference_scale": TICKS,
          "global_reference_log_mass": [[rational_bounds(mass, TICKS) for mass in row]
                                        for row in reference]})
    ln10 = arb(10).log()
    window = (-arb(9) / 20).union(-arb(2) / 5), (12 * ln10).union(13 * ln10)
    results = {}
    for index in INDICES:
        target = charged["phase_spectra"](model, phases[index], radius_text="1e-12")
        assert len(target) == 5 and all(len(row) == 9 for row in target)
        for ref_row, row in zip(reference, target, strict=True):
            for ref, mass in zip(ref_row, row, strict=True):
                assert mass.rad() < arb("1e-10") and ref.contains(mass)
        emit({"index": index, "target_scale": TICKS,
              "target_log_mass": [[rational_bounds(mass, TICKS) for mass in row] for row in target]})
        tables = mass_table(reference, target)
        result = certify_window(prior, charged, tables, window)
        if result["status"] == "unresolved":
            emit({"index": index, "initial_global_trace": result["trace"]})
            cells = reference_cells(tower, model, bands, REFERENCE_SIZE)
            assert len(cells) == REFERENCE_SIZE**2
            result = certify_window(prior, charged, tables, window, cells=cells)
            result["phase_cells"] = REFERENCE_SIZE**2
        emit({"index": index, **result})
        results[index] = result
    assert all(record["status"] == "excluded" and record["axis"] == "w"
               for record in results.values())
    weakest = min(results, key=lambda index: results[index]["gap_ticks"])
    emit({"excluded": list(results), "gap_scale": TICKS, "weakest_index": weakest,
          "weakest_gap_ticks": results[weakest]["gap_ticks"]})


if __name__ == "__main__":
    main()
