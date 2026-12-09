"""Distinguish shared and independent flat phases, with a retarded source fixture."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def partial_transpose(operator, pairs, index):
    result = {}
    for (row, column), value in operator.items():
        i, j = pairs[row]
        k, l = pairs[column]
        result[index[i, l], index[k, j]] = value
    return result


def tensor_marginal(state, size, index, second):
    def entry(i, j):
        indices = [(index[k, i], index[k, j]) if second else (index[i, k], index[j, k])
                   for k in range(size)]
        return tuple(sum(state[row][column][part] for row, column in indices) for part in range(2))
    return tuple(tuple(entry(i, j) for j in range(size)) for i in range(size))


def check_readouts(folder):
    copy = run_path(str(folder / "ch39-two-copy-purity.py"))
    roof = run_path(str(folder / "ch39-curvature-ensemble-roof.py"))
    size = 8
    pairs = tuple(product(range(size), repeat=2))
    index = {pair: i for i, pair in enumerate(pairs)}
    same, symmetric, antisymmetric, _ = copy["copy_operators"](pairs)
    shared = copy["twirled_flat_state"](size, pairs)
    mixed = tuple(tuple((Q(int(i == j), size), 0) for j in range(size))
                  for i in range(size))
    independent = copy["tensor_square"](mixed, pairs)
    entries = tuple(product(range(size**2), repeat=2))
    difference = {}
    for row, column in entries:
        key = row, column
        value = shared[row][column][0]-independent[row][column][0]
        assert value == Q(symmetric.get(key, 0)-antisymmetric.get(key, 0), size**2)
        assert shared[row][column][1] == independent[row][column][1] == 0
        if value:
            difference[key] = value
    assert all(shared[i][i] == independent[i][i] for i in range(size**2))
    assert all(tensor_marginal(state, size, index, second) == mixed
               for state, second in product((shared, independent), (False, True)))

    # Partial transpose sends the swap to the outer product of sum_i |ii>.
    omega = {(index[i, i], index[j, j]): Q(1) for i, j in product(range(size), repeat=2)}
    transposed = partial_transpose(difference, pairs, index)
    for key in entries:
        assert transposed.get(key, 0) == Q(omega.get(key, 0)-same.get(key, 0), size**2)
    global_bound = sum(value for (row, column), value in symmetric.items() if row == column)/size**2
    ppt_bound = Q(size-1, size**2)

    walsh_rows = tuple(tuple((-1)**bin(i & row).count("1") for i in range(size))
                       for row in range(size))
    assert all(sum(a*b for a, b in zip(left, right)) == size*int(left == right)
               for left, right in product(walsh_rows, repeat=2))
    walsh = tuple(roof["projector"](row) for row in walsh_rows)
    equal_dense = roof["average"](tuple((Q(1), copy["tensor_square"](state, pairs))
                                        for state in walsh))
    assert all(equal_dense[row][column][1] == 0 for row, column in entries)
    equal_walsh = {(row, column): equal_dense[row][column][0] for row, column in entries
                   if equal_dense[row][column][0]}
    assert partial_transpose(equal_walsh, pairs, index) == equal_walsh
    assert sum(equal_walsh.get(key, 0) for key in omega) == size
    assert sum(equal_walsh.get(key, 0) for key in same) == 1

    def replies(effect):
        return tuple(copy["expectation"](effect, state) for state in (shared, independent))

    global_clicks = replies(symmetric)
    local_clicks = replies(equal_walsh)
    coordinate_clicks = replies(same)
    single_effect = {(i, j): walsh[0][i][j][0] for i, j in product(range(size), repeat=2)}
    single_clicks = tuple(copy["expectation"](single_effect, tensor_marginal(state, size, index, False))
                          for state in (shared, independent))
    assert global_clicks == (Q(7, 8), Q(7, 16))
    assert local_clicks == (Q(15, 64), Q(1, 8))
    assert coordinate_clicks == single_clicks == (Q(1, 8), Q(1, 8))
    gaps = tuple(high-low for high, low in
                 (global_clicks, local_clicks, coordinate_clicks, single_clicks))
    assert gaps == (global_bound, ppt_bound, 0, 0) == (Q(7, 16), Q(7, 64), 0, 0)
    print(f"joint and local click gaps {gaps[:2]}, coordinate and single-copy nulls")
    return gaps


def check_retarded(folder, gaps):
    stress = run_path(str(folder / "ch39-tracefree-retarded.py"))
    phase = run_path(str(folder / "ch39-retarded-shear-phase.py"))
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    for command in (0, 1):
        stress["check_stress_symbol"](Q(command))
    trigger_delay = 4
    # The delayed potential has t >= trigger_delay-2 and |x| <= sqrt(3).
    assert (trigger_delay-2)**2 > 3
    radius = 40
    phase_time = Q(-5, 16)
    reading, = phase["reading_polynomials"](radius, (phase_time,), continuum)
    lower, upper = phase["readout_interval"](reading, Q(0), Q(0))
    assert 265 < lower <= upper < 273
    contrasts = tuple((gap*lower, gap*upper) for gap in gaps)
    assert 117 < contrasts[0][0] <= contrasts[0][1] < 119
    assert 29 < contrasts[1][0] <= contrasts[1][1] < 30
    assert contrasts[2:] == ((0, 0), (0, 0))
    print("same unit-gain retarded stress calibration gives normalized mean contrasts")
    print(tuple(tuple(float(x) for x in interval) for interval in contrasts))


def main():
    folder = Path(__file__).resolve().parent
    gaps = check_readouts(folder)
    check_retarded(folder.parent / "compact-ward-density", gaps)


if __name__ == "__main__":
    main()
