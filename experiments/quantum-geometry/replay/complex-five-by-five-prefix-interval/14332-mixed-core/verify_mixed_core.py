"""Replay the mixed fourth-minor exclusion for a closed core of the 14.332 trial."""

import json
import runpy
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from math import prod
from pathlib import Path

TRIAL, A, S, B = F(3583, 250), F(167, 1250), F(5427, 20000), F(27889, 93750)
M = TRIAL/5
ZERO, ONE = F(0), F(1)


def check_polarization():
    """Compare the mixed extraction with the independent minor expansion."""
    d = [ONE, F(7, 8), F(1, 2), F(3, 5)]
    axis = [[F((3*i+5*j+i*j+1)%13-6, 17) for j in range(5)] for i in range(5)]
    kernel = [[F((5*i-j+2*i*j+4)%11-5, 19) for j in range(5)] for i in range(5)]
    axis[4][4], kernel[4][4] = F(7, 10), ZERO
    trace_axis = sum(axis[i][i]/d[i] for i in range(4))
    trace_kernel = sum(kernel[i][i]/d[i] for i in range(4))

    def mixed_minor(i, j, diagonal):
        # adj[i,j] deletes row j and column i.
        rows = [r for r in range(5) if r != j]
        cols = [c for c in range(5) if c != i]
        value = ZERO
        for perm in permutations(cols):
            parity = sum(c > later for idx, c in enumerate(perm) for later in perm[idx+1:])
            pairs = list(zip(rows, perm))
            for r, c in pairs:
                for rr, cc in pairs:
                    if r != rr:
                        constant = prod(diagonal[l] if l == m else ZERO
                                        for l, m in pairs if l not in (r, rr))
                        value += (-1)**(i+j+parity)*axis[r][c]*kernel[rr][cc]*constant
        return value

    for k in (ZERO, F(1, 100)):
        diagonal = d+[k]
        adj = [[mixed_minor(i, j, diagonal) for j in range(5)] for i in range(5)]
        scalar = (sum(d[i]*adj[i][i] for i in range(4))+k*adj[4][4])/3
        for i in range(4):
            for j in range(4):
                signal = axis[i][4]*kernel[4][j]+kernel[i][4]*axis[4][j]-axis[4][4]*kernel[i][j]
                remainder = sum((axis[i][l]*kernel[l][j]+kernel[i][l]*axis[l][j])/d[l]
                                for l in range(4))
                remainder -= trace_axis*kernel[i][j]+trace_kernel*axis[i][j]
                assert d[i]*d[j]*adj[i][j]-(d[i]*scalar if i == j else ZERO) == (
                    prod(d)*(signal+k*remainder))


def mixed(core, box, cap, *, delta=None, z=None, spread=None, exact_a=None):
    yl, yu, _, fu, ql, _ = box
    tile = core['tile'](box, cap, delta, z, spread)
    lo, hi = core['lo'], core['hi']
    zl, zu = tile['z']
    # d = z-(A-a). In the closed box a can vary, so d can be any value in [0,z].
    dl = ZERO if exact_a is None else zl-(A-exact_a)
    du = zu if exact_a is None else zu-(A-exact_a)
    m_lo = M if exact_a is None else 3-exact_a
    assert 0 <= dl <= du <= zu < yl
    variance = 2*yu*du-du**2
    perp_center_lo = m_lo+(yl-du)/4
    perp_deviation_hi = hi(F(15, 16)*variance)
    kernel_mean_lo = perp_center_lo-perp_deviation_hi/3
    assert kernel_mean_lo > 2 and m_lo-yu > 2
    trace_kernel_hi = tile['trace_cap']
    trace_axis_hi = trace_kernel_hi+tile['shift']
    remainder_hi = 4*tile['inv']+2*(trace_kernel_hi+trace_axis_hi)
    amplitude_lo = max(ZERO, lo(ql*(kernel_mean_lo-2))-tile['ku']*remainder_hi)
    assert amplitude_lo > 0
    # 5 times the weight of the three orthogonal e*v_j monomials is 3/4.
    gain = F(3, 4)*tile['weight']*amplitude_lo**2
    return dict(perp_trace_center_lower=perp_center_lo,
                perp_trace_deviation_upper=perp_deviation_hi,
                kernel_mean_trace_lower=kernel_mean_lo,
                inverse_D_upper=tile['inv'],
                kernel_retained_trace_upper=trace_kernel_hi,
                axis_retained_trace_upper=trace_axis_hi,
                mixed_remainder_upper=remainder_hi, mixed_amplitude_lower=amplitude_lo,
                mixed_latitude_gain_lower=gain)


def test_point(core, row):
    y, f, q = map(F, row['y_f_q'])
    delta, z, spread = map(F, row['delta_z_Delta'])
    a = F(row['a'])
    a_U, a_V = map(F, row['a_U_a_V'])
    slack = delta+z/2+4*spread/5
    deficit_cap = 1-q/(1-f)
    assert slack == F(row['L']) and 1-f-q == F(row['entry_cap_slack']) > 0
    assert deficit_cap == F(row['deficit_cap']) > 0
    assert [deficit_cap-a_U, deficit_cap-a_V] == list(map(F, row['shifted_deficit_slacks']))
    assert 0 <= a_U <= a_V <= deficit_cap and 0 <= a <= A
    alpha = (a_U/deficit_cap, a_V/deficit_cap)
    assert alpha == tuple(map(F, row['normalized_deficits']))
    r1, r2, r3, bottom = map(F, row['r_unmarked'])
    assert 1 >= r1 >= r2 > S > r3 > bottom == f > 0
    marked_trace = r1+r2+S+r3+f
    assert r1+r2 == 2-delta and marked_trace == M-y+z
    F4 = 2+(marked_trace-S-2)**2-(r1*r1+r2*r2+r3*r3+f*f)
    preliminary = B-F(25, 24)*y*y-F(1262, 621)*S*(marked_trace-S-2)-F4-5*spread/6
    assert F4 == F(row['F4']) and preliminary == F(row['preliminary_budget_margin']) > 0
    box = core['singleton'](y, f, q)
    alphas = tuple((x, x) for x in alpha)
    slacks = dict(delta=(delta, delta), z=(z, z), spread=(spread, spread))
    base = core['floor'](box, alphas, slack, **slacks)
    assert core['bracket'](base) == row['R266_fixed_slack_floor_1e12']
    credit = mixed(core, box, slack, exact_a=a, **slacks)
    total = base+credit['mixed_latitude_gain_lower']
    assert core['bracket'](total)[0] > 0
    h_i = 5*y*y/4
    mean_trace_X_minus_X_squared = a-(10*a*a+2*h_i+spread)/30
    mean_F_times_25 = 50*a*a/3-F(25, 24)*y*y-5*spread/6
    u = (1-A-y)/2
    levels = (F(2097, 10000), F(3727, 10000), u, S)
    crossing_counts = [[level, 1-A-A/level, 1-A*(1/level-1), 1-A-level-y]
                       for level in levels]
    assert all(0 < level < F(1, 2) and min(gaps) > 0 for level, *gaps in crossing_counts)
    return dict(y_f_q=(y, f, q), a=a, delta_z_Delta=(delta, z, spread), L=slack,
                shifted_deficits=(a_U, a_V), deficit_cap=deficit_cap,
                shifted_deficit_slacks=(deficit_cap-a_U, deficit_cap-a_V),
                axis_signal_squares=(deficit_cap-a_U, deficit_cap-a_V),
                entry_cap_slack=1-f-q, marked_trace=marked_trace,
                total_perpendicular_trace=5*(3-a)-marked_trace,
                preliminary_budget_margin=preliminary, F4=F4,
                rank_three_gap_margins=crossing_counts,
                exact_Haar_mean_trace_X_minus_X_squared=mean_trace_X_minus_X_squared,
                exact_25_Haar_mean_F=mean_F_times_25,
                R266_fixed_slack_floor_1e12=core['bracket'](base),
                mixed=credit, combined_floor_1e12=core['bracket'](total))


def cover(core, box, bands):
    results = []
    deficits = ((ZERO, ONE), (ZERO, ONE))
    for lower, upper in bands:
        credit = mixed(core, box, upper)
        gain = credit['mixed_latitude_gain_lower']
        base = core['floor'](box, deficits, upper, slack_lower=lower)
        total = core['bracket'](base+gain)
        assert total[0] > 0
        results.append(dict(L_closed=(lower, upper), normalized_deficit_intervals=deficits,
                            R266_floor_1e12=core['bracket'](base), mixed=credit,
                            combined_floor_1e12=total))
    return results


def main():
    assert __debug__ and A == 3-M and B == F(50, 3)*A*A
    directory = Path(__file__).resolve().parent
    provenance = json.loads((directory / 'inputs.json').read_bytes())
    for name, expected in provenance['sha256'].items():
        if sha256((directory / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'Input digest mismatch for {name}')
    check_polarization()
    core = runpy.run_path(str(directory / 'core_floor.py'))
    assert (core['A'], core['B'], core['S']) == (A, B, S)
    archive = json.loads((directory / 'case.json').read_bytes())
    points = [test_point(core, row) for row in archive['diagnostics']]
    box = tuple(map(F, archive['y_f_q_closed']))
    yl, yu, fl, fu, ql, qu = box
    cap = F(archive['L_closed'][1])
    assert 0 < fl <= fu and ql < F(49, 100) < qu == core['QU'] and M-yu > 2
    levels = ((F(2097, 10000),)*2, (F(3727, 10000),)*2,
              ((1-A-yu)/2, (1-A-yl)/2), (S, S))
    for left, right in levels:
        assert 0 < left <= right < F(1, 2)
        assert min(1-A-A/left, 1-A*(1/left-1), 1-A-yu-right) > 0
    assert 1-fu-qu == F(archive['minimum_entry_cap_slack']) > 0
    assert 1-qu/(1-fu) == F(archive['minimum_shifted_deficit_cap']) > 0
    bands = [(ZERO, F(1, 1000)), (F(1, 1000), F(1, 200)), (F(1, 200), cap)]
    assert tuple(map(F, archive['L_closed'])) == (bands[0][0], bands[-1][1])
    assert all(a[1] == b[0] for a, b in zip(bands, bands[1:]))
    panels = cover(core, box, bands)
    output = dict(trial=TRIAL, mark=S, y_f_q_closed=box, L_closed=(ZERO, cap),
                  minimum_entry_cap_slack=1-fu-qu, minimum_shifted_deficit_cap=1-qu/(1-fu),
                  exact_mixed_minor_identity_cases=2, exact_points=points, panels=panels,
                  minimum_combined_floor_1e12=min(p['combined_floor_1e12'][0] for p in panels))
    print(json.dumps(output, default=str, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
