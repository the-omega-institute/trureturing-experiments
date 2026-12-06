"""Exact complementary rotation in every two-path round heap-orbit class."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

model = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, bar, det, dot, mul = (model[name] for name in ("apply", "bar", "det", "dot", "mul"))
initial = model["probe"]
norm_squared = dot(initial, initial)
half_norm_squared = norm_squared // 2
branch_counts = Counter()
endpoint_counts = Counter()
blind_counts = [0, 0, 0]
separating_axis = (7, -8, 0)
contact_scale_squared = norm_squared**2 * dot(separating_axis, separating_axis)
minimum_pair_gap = Fraction(1)
minimum_kernel_gain_squared = Fraction(1)

for terminal in model["gates"]:
    final = apply(terminal, initial)
    overlap = dot(initial, final)
    endpoint_axis = (0,) + mul(bar(initial), final)[1:]
    groups = defaultdict(list)
    for first, second, clock in model["acute_edges"](terminal):
        left, right = apply(first, initial), apply(second, initial)
        orbit = (clock, dot(initial, right), dot(left, final),
                 det((initial, left, right, final)))
        groups[orbit].append((left, right))

    paired_paths = [path for paths in groups.values() if len(paths) == 2 for path in paths]
    if paired_paths:
        marginals = [list(map(int, (path[slot] == state for path in paired_paths)))
                     for slot in (0, 1) for state in sorted({path[slot] for path in paired_paths})]
        pair_rows = [[int(j in (2*i, 2*i+1)) for j in range(len(paired_paths))]
                     for i in range(len(paired_paths)//2)]
        kernel = model["primitive_kernel_basis"](marginals + pair_rows, len(paired_paths))
        assert len(kernel) == len(paired_paths)//6
        assert all(sum(x*x for x in column.values()) == 6 for column in kernel)
        if len(kernel) == 2:
            assert not (set(kernel[0]) & set(kernel[1]))
        squares = [Fraction(dot(mul(bar(u), v)[1:], separating_axis)**2, contact_scale_squared)
                   for u, v in paired_paths]
        moment = [[sum(x*squares[j]**power for j,x in column.items()) for column in kernel]
                  for power in (1, 2)]
        trace = sum(x*x for row in moment for x in row)
        if len(kernel) == 1:
            gain_squared = trace / 6
        else:
            determinant = moment[0][0]*moment[1][1] - moment[0][1]*moment[1][0]
            gain_squared = determinant**2 / (6*trace)
        minimum_kernel_gain_squared = min(minimum_kernel_gain_squared, gain_squared)

    for orbit, paths in groups.items():
        assert len(paths) <= 2
        if len(paths) == 1:
            continue
        assert 0 < overlap < norm_squared and orbit[-1] == 0
        (first_left, first_right), (second_left, second_right) = paths
        assert any(endpoint_axis)
        assert dot(mul(first_left, endpoint_axis), first_right) == dot(
            mul(second_left, endpoint_axis), second_right)
        first_contact = mul(bar(first_left), first_right)[1:]
        second_contact = mul(bar(second_left), second_right)[1:]
        assert dot(first_contact, first_contact) == dot(second_contact, second_contact)
        assert first_contact != second_contact
        assert first_contact != tuple(-x for x in second_contact)
        pair_gap = Fraction(abs(dot(first_contact, separating_axis)**2 -
                                dot(second_contact, separating_axis)**2), contact_scale_squared)
        minimum_pair_gap = min(minimum_pair_gap, pair_gap)
        for k, (first, second) in enumerate(zip(first_contact, second_contact)):
            blind_counts[k] += int(first**2 == second**2)
        moving_signs = []
        for x, y, pole, other in (
            (first_left, second_left, final, initial),
            (first_right, second_right, initial, final),
        ):
            if x == y:
                assert x == pole
                continue
            pole_dot, other_dot = dot(x, pole), dot(x, other)
            assert (dot(y, pole), dot(y, other)) == (pole_dot, other_dot)
            assert abs(pole_dot) == half_norm_squared and dot(x, y) == other_dot
            sign = pole_dot // half_norm_squared
            if sign == -1:
                assert other_dot == half_norm_squared - overlap
            else:
                assert (other_dot-half_norm_squared)**2 == overlap*(norm_squared-overlap)
            # Project onto the fixed endpoint plane. Compare the Gram
            # numerator of the projection with the exact simplified value.
            projection = norm_squared*(pole_dot**2+other_dot**2) - 2*overlap*pole_dot*other_dot
            assert projection == (norm_squared-overlap)*norm_squared*(other_dot+overlap)
            assert projection < norm_squared*(norm_squared**2-overlap**2)
            moving_signs.append(sign)

        # A full orbit pair has a common branch, even when both states move.
        assert moving_signs and len(set(moving_signs)) == 1
        branch_counts[moving_signs[0]] += 1
        endpoint_counts[overlap] += 1

assert branch_counts == {-1: 72, 1: 24}
assert blind_counts == [12, 12, 12]
assert minimum_pair_gap > Fraction(1, 41)
assert minimum_kernel_gain_squared > Fraction(1, 63)**2
assert endpoint_counts == {
    27: 6, 31: 12, 44: 6, 51: 6, 62: 12, 69: 6, 86: 6,
    93: 6, 104: 6, 111: 6, 124: 6, 128: 6, 248: 6, 279: 6,
}
print("All 96 paired orbit classes have a unique endpoint stabilizer rotation")
print("with principal angle pi - arccos(endpoint dot / 310).")
print("Negative and positive half-overlap branches:", dict(sorted(branch_counts.items())))
print("The Hopf axis determined by the relative endpoints is blind on every pair.")
print("Each coordinate axis has 12 pairs with the same unsigned contact value.")
print("Axis (7,-8,0)/sqrt(113) uniformly separates pairs by >1/41")
print("and has exact two-moment kernel gain >1/63.")
