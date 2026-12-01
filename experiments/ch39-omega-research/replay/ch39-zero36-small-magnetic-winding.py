"""Replay the minimum magnetic-only winding at actual zero 36 with gauge reference 35."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import json
import os
from pathlib import Path
import runpy
import sys
from time import perf_counter

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, arb, ctx


SOURCES = {
    "ch39-all-strength-gauge-root-neighborhood": "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e",
    "ch39-free-torus-magnetic-cover": "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-newton-remainder-magnetic": "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
    "ch39-free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
    "ch39-free-reference-real-zero-candidates": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
}
BASELINE = "fcb5c88f840f89138ca3ed7ab9a12858fc331fbd"
TARGET, REFERENCE = 36, 35
SEARCH_LIMIT = 4096
ATLAS_GRID = 512
GAP_SCALE = 10**12
CENTERS = ((47/128, 649/768), (3/16, 5/32), (81/256, 43/128),
           (161/512, 215/256), (45/128, 171/512), (177/512, 427/512))


def emit(row):
    print(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def ticks(value):
    return int((GAP_SCALE*value).lower().floor().unique_fmpz())


def dyadic(point):
    assert point.is_exact()
    return list(map(int, point.man_exp()))


def endpoints(ball):
    return [dyadic(ball.lower()), dyadic(ball.upper())]


def indexed_turns(number, slopes):
    zero = acb.zeta_zero(number)
    assert zero.real == arb(1)/2
    height = zero.imag
    assert height.rad() < arb(2)**-120
    scale = 2**24
    cell = int((height*scale).floor().unique_fmpz())
    lo, hi = arb(cell)/scale, arb(cell+1)/scale
    assert 0 < lo < height < hi
    counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in (lo, hi)]
    assert counts == [number-1, number]
    turns = wrapped(tuple(height*slope for slope in slopes))
    return turns, {
        "zero": number, "height_dyadic": endpoints(height),
        "count_cuts_dyadic": [dyadic(lo), dyadic(hi)], "counts": counts,
        "turns_dyadic": [endpoints(turn) for turn in turns],
        "turns_approx": [float(turn.mid()) for turn in turns],
    }


def wrapped(turns):
    result = tuple(t-int(t.floor().unique_fmpz()) for t in turns)
    assert all(0 < t < 1 for t in result)
    return result


def containing_cell(turns, cover):
    indices = [(t*ATLAS_GRID).floor().unique_fmpz() for t in turns]
    if any(value is None for value in indices):
        return None
    cell = tuple(map(int, indices))
    if cell in cover and all(arb(i)/ATLAS_GRID < t < arb(i+1)/ATLAS_GRID
                             for t, i in zip(turns, cell, strict=True)):
        return cell
    return None


def numerical_screen(kernel, orbit, cover):
    spectra = {}

    def index(multiple):
        if multiple not in spectra:
            phase = [1024*float(t.mid()) for t in orbit[multiple]]
            values = np.linalg.eigvalsh(kernel.numeric_matrix(*phase))
            spectra[multiple] = int(np.count_nonzero(values < 0))-518
        return spectra[multiple]

    centers = np.array(CENTERS)
    centers = np.vstack((centers, 1-centers))
    near = []
    for h in range(1, SEARCH_LIMIT+1):
        phase = np.array([float(t.mid()) for t in orbit[h]])
        distances = np.abs((phase-centers+0.5)%1-0.5).max(axis=1)
        if distances.min() <= 1/128:
            near.append(h)
    local = next((h for h in near if index(h) == index(2*h) == 3), None)
    for h in range(1, (local or SEARCH_LIMIT)+1):
        if any(containing_cell(orbit[k*h], cover) for k in (1, 2)):
            continue
        if index(h) == index(2*h) == 3:
            return h, local, len(near), len(spectra)
    raise ValueError("No double-index candidate in the numerical search window")


def arb_contract(certifier, data, turns):
    angles = tuple((2*arb.pi())*turn for turn in turns)
    result = certifier.certify(data, angles)
    assert result["status"] == "invertible", result
    assert result["negative"]+result["positive"] == data[0].nrows()
    return {"method": "arb_congruence", **result}


def bounded_spectrum(kernel, turns):
    # The dyadic center and certified phase radius let us reuse the published
    # binary64 dot-product residual bound on the magnetic kernel at a point.
    lattice = 2**44
    radius = Fraction(1, lattice)
    center = tuple(Fraction(int((t.mid()*lattice+arb(1)/2).floor().unique_fmpz()),
                            lattice) for t in turns)
    assert all(abs(t-arb(c.numerator)/c.denominator) < arb(1)/lattice
               for t, c in zip(turns, center, strict=True))
    coordinates = tuple(1024*c for c in center)
    rigorous = kernel.matrix(*coordinates)
    approximate = kernel.numeric_matrix(*coordinates)
    values, _, metric_error, congruence_error = kernel.eigh_certificate(rigorous, approximate)
    minimum = arb(float(np.min(abs(values))))
    margin = (minimum-congruence_error)/(1+metric_error)
    margin -= kernel.variation(1024*radius, 1024*radius)
    gap_ticks = ticks(margin)
    if gap_ticks <= 0:
        return None
    negative = int(np.count_nonzero(values < 0))
    return {"method": "bounded_binary64_residual", "I": negative-518,
            "negative": negative, "positive": kernel.n-negative, "schur_ticks": gap_ticks}


def exclude_prefix(h, orbit, cover, kernel, certifier, data, use_arb):
    cached = {}
    for winding in range(1, h):
        for power in (1, 2):
            multiple = power*winding
            if multiple not in cached:
                turns = orbit[multiple]
                cell = containing_cell(turns, cover)
                if cell is not None:
                    record = {"method": "closed_zero_cell_512", "cell": cell, "I": 0}
                else:
                    record = None if use_arb else bounded_spectrum(kernel, turns)
                    if record is None:
                        record = arb_contract(certifier, data, turns)
                cached[multiple] = record
            evidence = cached[multiple]
            if evidence["I"] != 3:
                emit({"kind": "exclusion", "h": winding, "k": power, **evidence})
                break
        else:
            raise AssertionError(f"Smaller double-index winding: {winding}")


def gauge_certificate(baseline, target, reference):
    # The pinned entry verifies its own transitive source digests and proves
    # the closed-box inclusion uniformly over the original feedback strength.
    from contextlib import redirect_stdout
    from io import StringIO

    capture = StringIO()
    with redirect_stdout(capture):
        runpy.run_path(str(baseline/"ch39-all-strength-gauge-root-neighborhood.py"),
                       run_name="__main__")
    raw = capture.getvalue().encode()
    result = json.loads(raw)
    assert result["root_count_lower"] == 1 and result["strength"] == [0, 1]
    assert result["target_index"] == 0
    for turns, key, number in ((target, "target", TARGET), (reference, "reference", REFERENCE)):
        tile = result[key]
        assert tile["zero"] == number
        denominator = tile["denominator"]
        assert all(arb(a)/denominator < t < arb(b)/denominator
                   for t, (a, b) in zip(turns, tile["endpoints"], strict=True))
    emit({"kind": "gauge", "published_replay_output_sha256": sha256(raw).hexdigest(), **result})
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Directory extracted from the pinned public ZIP")
    parser.add_argument("--arb-prefix", action="store_true", help="Use Arb signed congruences for all prefix points outside old closed cells")
    args = parser.parse_args()
    baseline = args.baseline.resolve()
    for name, expected in SOURCES.items():
        assert digest(baseline/f"{name}.py") == expected, name
    sys.path.insert(0, str(baseline))
    started = perf_counter()
    ctx.prec, ctx.threads = 160, 1
    clock = import_module("ch39-free-reference-real-zero-candidates")
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    numerical = import_module("ch39-newton-remainder-magnetic")
    slopes = clock.arb_slopes()
    target, target_record = indexed_turns(TARGET, slopes)
    reference, reference_record = indexed_turns(REFERENCE, slopes)
    emit({"kind": "inputs", "baseline": BASELINE, "sources_sha256": SOURCES,
          "target": target_record, "reference": reference_record,
          "magnetic_model": {"period": 13, "mass": "139/40", "color": "identity"}})
    gauge = gauge_certificate(baseline, target, reference)
    emit({"kind": "runtime", "stage": "gauge", "seconds": round(perf_counter()-started, 3)})

    orbit = {m: wrapped(tuple(m*t for t in target)) for m in range(1, 2*SEARCH_LIMIT+1)}
    cover = magnetic.old_zero_cover()
    assert len(cover) == 14400
    assert magnetic.digest(sorted(cover)) == "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3"
    fixed_cell = containing_cell(target, cover)
    assert list(fixed_cell) == gauge["target_magnetic_cell_512"]
    with ctx.workprec(128):
        kernel = numerical.Kernel(numerical.prepare())
        error = magnetic.INVERSE_ERROR
        data = kernel.base, arb(error.numerator)/error.denominator, kernel.hops, kernel.links
        h, local, near_count, eigensystems = numerical_screen(kernel, orbit, cover)
        emit({"kind": "screen", "h": h, "local_candidate": local, "near_count": near_count,
              "eigensystems": eigensystems, "local_search_limit": SEARCH_LIMIT})
        indices = []
        for k in range(1, 5):
            turns = wrapped(tuple(k*h*t for t in target))
            record = arb_contract(certifier, data, turns)
            indices.append(record["I"])
            emit({"kind": "witness", "h": h, "k": k, **record,
                  "turns_dyadic": [endpoints(t) for t in turns]})
        assert (h, indices) == (75, [3, 3, 0, 1])
        emit({"kind": "runtime", "stage": "through_witness",
              "seconds": round(perf_counter()-started, 3)})
        exclude_prefix(h, orbit, cover, kernel, certifier, data, args.arb_prefix)
    emit({"kind": "summary", "minimum_abs_winding": h, "indices": indices,
          "excluded_positive_windings": h-1, "fixed_model_first_index": gauge["target_index"],
          "gap_scale": GAP_SCALE, "seconds": round(perf_counter()-started, 3)})


if __name__ == "__main__":
    main()
