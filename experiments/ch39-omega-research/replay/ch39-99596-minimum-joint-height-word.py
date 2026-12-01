"""Certify the minimum joint raw-gauge and unit-charge height word at #99596."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq

ROOT = Path(__file__).resolve().parent
CENTER, REFERENCE = 99596, 35
BITS = 7
SCALE = 10**12
STRENGTH = (Fraction(0), Fraction(1))
SOURCES = {
    # a6c5484f970809307ba3237bd31033412c7e2b86
    "99596-finite-height-word-gauge-separation": "1294c3c0b2468df66c6e319d81bc259047849aba5c387dc3d26fa2b09af01c06",
    # 17049bc2a0d97ebcc202c7b2ea67ef561e5e7336
    "raw-mirror-finite-integer-secant": "d49973f0d145c965bca1d31e63f53b88339f2bb6ea4e54535354643e4660fe40",
    "fifth-root-index-torus": "78c5376530238712db750bb159a6d01de3422c4ad34ac2d91778df73b185f5e5",
    "closed-five-link-three-clock38": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "rh-driven-local-index-certificate": "524caca70a954c863af95b3c0fe6ca70a48469f346463f933fa7df7b0442ea80",
    "closed-five-link-three-patches": "f536462b52ae922d4081c44b227eade6eeeb2c360874742aac9b28bba686dc12",
    "free-reference-real-zero-candidates": "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
}


def checked_source(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return path


def rational(value):
    return fmpq(value.numerator, value.denominator)


def interval(ends):
    lo, hi = ends
    assert lo <= hi
    return arb(rational((lo+hi)/2), rational((hi-lo)/2))


def exact_ends(ends):
    return list(map(str, ends))


def check_cover(tiles, ends):
    assert tiles[0][0] == ends[0] and tiles[-1][1] == ends[1]
    assert all(a[1] == b[0] for a, b in zip(tiles, tiles[1:]))


def dyadic_proximity(ball, ends):
    lo, hi = map(lambda x: arb(rational(x)), ends)
    distances = ball-lo, hi-ball
    assert all(value > 0 for value in distances), (ball, ends)
    return distances


def adjoint(matrix):
    return matrix.conjugate().transpose()


def norm_column(column):
    return sum(abs(column[i,0]).upper()**2 for i in range(column.nrows())).sqrt().upper()


def gershgorin(matrix):
    """Lower and upper eigenvalue bounds for a Hermitian matrix."""
    extrema = []
    for i in range(matrix.nrows()):
        diagonal = matrix[i,i].real
        radius = sum(abs(matrix[i,j]).upper() for j in range(matrix.ncols()) if j != i)
        extrema.append(((diagonal-radius).lower(), (diagonal+radius).upper()))
    return min(lo for lo,_ in extrema), max(hi for _,hi in extrema)


class Magnetic:
    def __init__(self, raw, slopes):
        self.bounds = raw["bounds"]
        self.scanner = raw["load"]("squared-tower-five-representations")[
            "load"]("free-reference-candidate-magnetic-index")
        self.base, self.inverse_error, self.coeff, links = self.scanner["prepare"]()
        self.links = [(i, j, k, p*slopes[724]+q*slopes[804]) for i,j,k,p,q in links]
        assert len(self.links) == 425 and self.base.nrows() == 1036
        rows = defaultdict(lambda: [arb(0), arb(0)])
        for i,j,k,rate in self.links:
            for a,b in product(range(4), repeat=2):
                amplitude = abs(self.coeff[k][a,b]).upper()
                for r in (i+a,j+b):
                    rows[r][0] += amplitude*abs(rate).upper()
                    rows[r][1] += amplitude*rate.abs_upper()**2/2
        self.linear_norm = max(row[0].upper() for row in rows.values())
        self.quadratic_norm = max(row[1].upper() for row in rows.values())

    def pencil(self, midpoint):
        size = self.base.nrows()
        center = self.base*1
        slope = acb_mat(size,size)
        for i,j,k,rate in self.links:
            phase = acb(0, rate*midpoint).exp()
            change = self.coeff[k]*(phase-1)
            derivative = self.coeff[k]*(acb(0, rate)*phase)
            for a,b in product(range(4), repeat=2):
                center[i+a,j+b] += change[a,b]
                center[j+b,i+a] += change[a,b].conjugate()
                slope[i+a,j+b] += derivative[a,b]
                slope[j+b,i+a] += derivative[a,b].conjugate()
        return center, slope

    def certify(self, ends, expected):
        midpoint = (ends[0]+ends[1])/2
        delta = interval((ends[0]-midpoint, ends[1]-midpoint))
        radius = delta.abs_upper()
        center, derivative = self.pencil(arb(rational(midpoint)))
        eigenvalues, vectors = np.linalg.eigh(np.array(center.tolist(), dtype=complex))
        near = int(np.argmin(np.abs(eigenvalues)))
        vector = acb_mat(vectors[:,near:near+1].tolist())
        vector_star = adjoint(vector)
        vector_norm_sq = (vector_star*vector)[0,0].real
        center_vector, slope_vector = center*vector, derivative*vector
        near_value = (vector_star*center_vector)[0,0].real
        near_slope = (vector_star*slope_vector)[0,0].real
        remainder = (self.inverse_error+self.quadratic_norm*radius**2).upper()
        variation = (self.linear_norm*radius+remainder).upper()
        # Require definiteness even after shifting by the requested uniform gap.
        gap = arb(1)/10**6
        near_sign = -1 if eigenvalues[near] < 0 else 1
        assert int(np.count_nonzero(eigenvalues < 0))-518 == expected
        certificates = []
        for sign in (-1,1):
            columns = [j for j,v in enumerate(eigenvalues) if j != near and sign*v > 0]
            assert columns
            far = acb_mat(vectors[:,columns].tolist())
            far_star = adjoint(far)
            gram_lo, gram_hi = gershgorin(far_star*far)
            assert gram_lo > 0
            # Gershgorin certifies sign*A(midpoint) > anchor*I on the far span.
            # The floating eigenvalues only choose the test shift and span.
            anchor = arb(float(min(sign*eigenvalues[j] for j in columns)*0.95))
            shifted = center*sign
            for i in range(shifted.nrows()):
                shifted[i,i] -= anchor
            margin, _ = gershgorin(far_star*(shifted*far))
            assert margin > 0, (ends, sign, margin)
            far_floor = (anchor-variation-gap)*gram_lo
            assert far_floor > 0, (ends, sign, far_floor)
            proof = {"sign": sign, "far_dimension": len(columns),
                     "gram_spectrum_e12": [self.bounds([gram_lo])[0][0],
                                           self.bounds([gram_hi])[0][1]],
                     "far_anchor_e12": self.bounds([anchor])[0],
                     "far_anchor_form_lower_e12": self.bounds([margin])[0][0],
                     "far_shifted_form_lower_e12": self.bounds([far_floor])[0][0]}
            if sign == near_sign:
                # Project first so the height offset remains common to all hops.
                cross_center, cross_slope = far_star*center_vector, far_star*slope_vector
                coupling = (norm_column(cross_center+delta*cross_slope)
                            + gram_hi.sqrt()*vector_norm_sq.sqrt()*(remainder+gap))
                near_floor = sign*(near_value+delta*near_slope)-(remainder+gap)*vector_norm_sq
                schur = near_floor-coupling**2/far_floor
                assert schur > 0, (ends, sign, schur)
                proof |= {"cross_norm_upper_e12": self.bounds([coupling])[0][1],
                          "near_shifted_form_lower_e12": self.bounds([near_floor])[0][0],
                          "schur_complement_lower_e12": self.bounds([schur])[0][0]}
            certificates.append(proof)
        counts = [row["far_dimension"]+int(row["sign"] == near_sign) for row in certificates]
        assert counts == [518+expected,518-expected]
        full_gap = 1/(10+100*(20+400/gap))
        return {"height": exact_ends(ends), "F1": counts[0]-518,
                "wilson_inertia_zero_negative_positive": [0,2*13**4+expected,2*13**4-expected],
                "schur_gap_strict_lower": "1/1000000",
                "wilson_gap_strict_lower_e15": int((full_gap*10**15).lower().floor().unique_fmpz()),
                "center_rayleigh_form_e12": self.bounds([near_value])[0],
                "physical_height_derivative_form_e12": self.bounds([near_slope])[0],
                "inverse_error_upper_e12": self.bounds([self.inverse_error])[0][1],
                "linear_norm_upper_e12": self.bounds([self.linear_norm])[0][1],
                "quadratic_norm_upper_e12": self.bounds([self.quadratic_norm])[0][1],
                "remainder_norm_upper_e12": self.bounds([remainder])[0][1],
                "variation_norm_upper_e12": self.bounds([variation])[0][1],
                "signed_subspaces": certificates}


def gauge_check(experiment, ends, reference, positive, ref_parts):
    proof = experiment.prove(ends, reference, positive, STRENGTH, ref_parts)
    if positive:
        image = proof["parameter_proof"]["image"]["all_strengths_image_e12"]
        energy = interval(tuple(Fraction(v,SCALE) for v in image[1])).exp()/SCALE
        proof["Q_in_1e15_GeV_e12"] = experiment.raw["bounds"]([energy])[0]
    return proof


def gauge_cover(experiment, subdivide, cells, reference, ref_parts, emit, label):
    result = {}
    for mode in ("actual","smooth","prime"):
        positive = mode == "actual"
        tiles = subdivide(cells[mode], 4)
        check_cover(tiles, cells[mode])
        proofs = [gauge_check(experiment, tile, reference, positive, ref_parts) for tile in tiles]
        margins = []
        energies = []
        for proof in proofs:
            emit({"stage": "gauge_cell_tile", "reference_mode": label, "mode": mode, **proof})
            detail = proof["parameter_proof"]
            if positive:
                margins.extend(v for pair in detail["inward_margins_e12"] for v in pair)
                energies.append(proof["Q_in_1e15_GeV_e12"])
            else:
                margins.append(detail["separation_lower_e12"])
        result[mode] = {"root_label": "exists" if positive else "absent", "tiles": len(tiles),
                        "minimum_strict_margin_e12": min(margins)}
        assert min(margins) > 0
        if positive:
            result[mode]["Q_in_1e15_GeV_e12"] = [min(lo for lo,_ in energies),
                                                  max(hi for _,hi in energies)]
    return result


def main():
    gauge_source = run_path(str(checked_source("99596-finite-height-word-gauge-separation")))
    secant_source = run_path(str(checked_source("raw-mirror-finite-integer-secant")))
    for name in SOURCES.keys()-{"99596-finite-height-word-gauge-separation",
                               "raw-mirror-finite-integer-secant"}:
        checked_source(name)
    e = gauge_source["Experiment"]()
    word, cell, subdivide = (gauge_source[key] for key in ("word","cell","subdivide"))
    emit, bounds = e.raw["emit"], e.raw["bounds"]
    estimates, records, _ = secant_source["estimate_heights"](bounds)
    heights = dict(e.heights, secant=estimates[CENTER]["secant"])
    assert all(heights[key].overlaps(estimates[CENTER][key]) for key in ("smooth","prime"))
    assert heights["actual"] < heights["secant"]
    # Tight rational containers for the non-rational endpoint inputs.
    height_intervals = {key: tuple(Fraction(t,SCALE) for t in bounds([h])[0])
                        for key,h in heights.items()}
    for key, ends in height_intervals.items():
        dyadic_proximity(heights[key], ends)

    fixed = tuple(Fraction(k,2**24) for k in e.zeros[REFERENCE]["cut_ticks"])
    word_table = []
    for b in range(BITS+1):
        words = {key: word(h,b) for key,h in heights.items()}
        cells = {key: cell(q,b) for key,q in words.items()}
        margins = {key: [v[0] for v in bounds(dyadic_proximity(heights[key], ends))]
                   for key,ends in cells.items()}
        assert all(min(pair) > 0 for pair in margins.values())
        ref_margins = [v[0] for v in bounds(dyadic_proximity(interval(fixed), cells["reference"]))]
        assert min(ref_margins) > 0
        word_table.append((words,cells))
        emit({"stage": "words", "b": b, "words": words,
              "closed_cells": {key: exact_ends(ends) for key,ends in cells.items()},
              "height_to_cut_margins_lower_e12": margins, "guard_to_ref_cuts_lower_e12": ref_margins})

    emit({"stage": "inputs", "height_e12": {key: bounds([h])[0] for key,h in heights.items()},
          "secant_minus_actual_e12": bounds([heights["secant"]-heights["actual"]])[0],
          "secant_stencil": records[CENTER], "zero_certificates": e.zeros,
          "reference_guard": exact_ends(fixed), "feedback": exact_ends(STRENGTH),
          "window": ["[-9/20,-2/5]","[12 log 10,13 log 10]"],
          "clock_height_slopes_rad_e12": {d: bounds([s])[0] for d,s in e.slopes.items()},
          "charges": e.raw["CHARGES"], "target_copies": 12, "reference_copies": 1,
          "wilson_winding": 1, "wilson_mass": "139/40", "source_sha256": SOURCES})

    no_root = Fraction("74650.438")
    open_witness = (Fraction("74650.50774"),Fraction("74650.50776"))
    witnesses = {b: (no_root,no_root) for b in range(4)}
    witnesses |= {4: height_intervals["secant"], 5: open_witness, 6: open_witness}
    for b, ends in witnesses.items():
        words, cells = word_table[b]
        lo, hi = cells["actual"]
        assert lo < ends[0] <= ends[1] < hi
        assert all(word(interval((v,v)),b) == words["actual"] for v in ends)
        emit({"stage": "strict_interior_witness", "b": b, "actual_word": words["actual"],
              "height": exact_ends(ends), "cut_margins": exact_ends((ends[0]-lo,hi-ends[1])),
              "failure": "no_gauge_root" if b < 4 else "F1=2"})
    assert word_table[4][0]["actual"] == word_table[4][0]["secant"]
    assert word_table[5][1]["actual"][1] < height_intervals["secant"][0]
    assert word_table[7][1]["actual"][0] < word_table[6][1]["actual"][0]

    _, cells = word_table[BITS]
    magnetic_tiles = subdivide(cells["actual"], 4)
    check_cover(magnetic_tiles, cells["actual"])
    with ctx.workprec(128):
        m = Magnetic(e.raw, e.slopes)
        for label, ends, expected in [
            ("actual", height_intervals["actual"], 3),
            ("secant", height_intervals["secant"], 2),
            ("b5_b6_closed_witness", open_witness, 2),
            *(("b7_actual_tile", tile, 3) for tile in magnetic_tiles),
        ]:
            emit({"stage": "magnetic", "mode": label, **m.certify(ends,expected)})

    emit({"stage": "gauge_coarse_witness", "mode": "b0_to_b3",
          **gauge_check(e, (no_root,no_root), fixed, False, 1)})
    for label, ends in [("actual",height_intervals["actual"]),
                        ("secant",height_intervals["secant"]),
                        ("b5_b6_closed_witness",open_witness)]:
        emit({"stage": "gauge_coarse_witness", "mode": label,
              **gauge_check(e, ends, fixed, True, 1)})
    ref_tiles = subdivide(cells["reference"],4)
    check_cover(ref_tiles,cells["reference"])
    for ref in [fixed,*ref_tiles]:
        emit({"stage": "reference_spectra", "height": exact_ends(ref), "spectra": e.spectra(ref)[1]})
    summary = {"true_reference": gauge_cover(e, subdivide, cells, fixed, 1, emit, "true_reference"),
               "word_reference": gauge_cover(e, subdivide, cells, cells["reference"], 4,
                                             emit, "word_reference")}
    emit({"stage": "summary", "minimum_joint_bits": BITS,
          "minimum_joint_bits_with_word_reference": BITS,
          "validated_smaller_bits": list(witnesses), "F1_actual_cell": 3,
          "magnetic_cover_tiles": len(magnetic_tiles), "gauge": summary,
          "strength": [0,1], "unit_charge_only": True})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    main()
