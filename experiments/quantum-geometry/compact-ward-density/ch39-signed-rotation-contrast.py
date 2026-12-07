"""Couple a calibrated local preparation to a prescribed retarded stress."""

from fractions import Fraction as Q
from itertools import product
from math import isclose
from pathlib import Path
from runpy import run_path

CELLS = tuple(product((1, -1), repeat=2))


def contrast(table):
    return sum(p*r * table[p, r] for p, r in CELLS)


def scaled_tide(pulse, radius, u, count, orientation, step):
    """Estimate R times R0203 in units c=1 before the common 4G normalization."""
    before, center, after = (
        pulse(radius, u + offset * step, count, quarter_turn=(orientation == -1))
        for offset in (-1, 0, 1)
    )
    return -(after - 2*center + before) / (2*step**2)


def witness(measured, template, bounds, gain):
    budget = sum(bounds.values())
    defect = contrast(measured) - gain * contrast(template)
    if abs(defect) > budget:
        return None
    errors = {cell: (cell[0]*cell[1] * bounds[cell] * defect / budget if budget else Q(0))
              for cell in CELLS}
    remainder = {cell: measured[cell] - gain * template[cell] - errors[cell] for cell in CELLS}
    row = {p: remainder[p, 1] for p in (1, -1)}
    column = {r: remainder[1, r] - remainder[1, 1] for r in (1, -1)}
    assert all(abs(errors[p, r]) <= bounds[p, r] for p, r in CELLS)
    assert all(measured[p, r] == row[p] + column[r] + gain*template[p, r] + errors[p, r]
               for p, r in CELLS)
    return row, column, errors


def main():
    probe = run_path(str(Path(__file__).with_name("ch39-tracefree-retarded.py")))
    pulse = probe["scaled_retarded_cross"]
    radius, count = 40, 24
    mean = Q(1455, 2704)
    half_gap = Q(18, 169)
    preparation = {p: mean + p*half_gap for p in (1, -1)}
    assert preparation[1] - preparation[-1] == Q(36, 169)

    for u in (-9/8, 0, 1/8):
        response = {r: pulse(radius, u, count, quarter_turn=(r == -1)) for r in (1, -1)}
        assert isclose(response[1], -response[-1], rel_tol=1e-12, abs_tol=1e-12)
        prepared = {(p, r): float(preparation[p] - mean) * response[r] for p, r in CELLS}
        assert isclose(contrast(prepared), float(2*(preparation[1] - preparation[-1]))
                       * response[1], rel_tol=1e-12, abs_tol=1e-12)
        if u == -9/8:
            assert all(value == 0 for value in prepared.values())
        else:
            assert abs(contrast(prepared)) > 0

    for u in (-9/8, 0, 1/8):
        steps = (0.001, 0.0005, 0.00025)
        tide = [scaled_tide(pulse, radius, u, count, 1, step) for step in steps]
        reverse = scaled_tide(pulse, radius, u, count, -1, steps[-1])
        assert isclose(reverse, -tide[-1], rel_tol=1e-10, abs_tol=1e-10)
        signal = {(p, r): float(preparation[p] - mean) * (tide[-1] if r == 1 else reverse)
                  for p, r in CELLS}
        if u == -9/8:
            assert tide == [0, 0, 0]
            assert all(value == 0 for value in signal.values())
        else:
            assert abs(contrast(signal)) > 0
            assert abs(tide[2] - tide[1]) < 0.26 * abs(tide[1] - tide[0])
        print(f"u={u:g}: scaled orientation pair of tides {tide[-1]:.8f}, {reverse:.8f}")

    # Check exact inference for a readout rescaled to unit signed response.
    template = {(p, r): r*(preparation[p] - mean) for p, r in CELLS}
    rows = {1: Q(2, 3), -1: Q(-1, 2)}
    cols = {1: Q(-4, 5), -1: Q(1, 7)}
    gain = Q(3, 5)
    table = {(p, r): rows[p] + cols[r] + gain*template[p, r] for p, r in CELLS}
    bounds = dict(zip(CELLS, (Q(0), Q(1, 100), Q(2, 100), Q(3, 100))))
    budget = sum(bounds.values())
    half_width = budget / contrast(template)
    for endpoint in (gain - half_width, gain + half_width):
        assert witness(table, template, bounds, endpoint) is not None
    margin = Q(1, 1000)
    for outside in (gain - half_width - margin, gain + half_width + margin):
        assert witness(table, template, bounds, outside) is None
    for signs in product((1, -1), repeat=4):
        corner = {cell: table[cell] + sign*bounds[cell] for cell, sign in zip(CELLS, signs)}
        assert witness(corner, template, bounds, gain) is not None
    zero_bounds = dict.fromkeys(CELLS, Q(0))
    assert witness(table, template, zero_bounds, gain) is not None
    assert witness(table, template, zero_bounds, Q(0)) is None

    # A common unreceived ensemble label has the same scalar mean in both rows.
    ensemble_template = {(p, r): r*mean for p, r in CELLS}
    offsets = {(p, r): rows[p] + cols[r] for p, r in CELLS}
    assert contrast(ensemble_template) == 0
    assert witness(offsets, ensemble_template, zero_bounds, gain) is not None
    assert witness(offsets, ensemble_template, zero_bounds, -gain) is not None
    assert witness(table, ensemble_template, bounds, gain) is None

    # A joint nuisance of identical parity reproduces the data with zero physical gain.
    assert all(table[p, r] == offsets[p, r] + p*r*gain*half_gap for p, r in CELLS)
    print("finite-radius signed reversal and causal zero pass")
    print(f"exact gain interval [{gain - half_width}, {gain + half_width}]")
    print("zero-template and joint-parity nuisance controls pass")


if __name__ == "__main__":
    main()
