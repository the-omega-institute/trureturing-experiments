"""Full-scale interval check of the pinned equal-heat two-mass model at part 825."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PIN = HERE / 'pinned'
SOURCE = 'fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8'
FIXED_TOP = '0.8616'
TOP_BAND = ('0.8573', '0.8659')
PRESET_TIME = F('26.90320645')
CENTER_12 = F('25.4839')
CENTER_13 = F('26.7125')
ROOT_RADIUS = F('0.0005')
TOLERANCE = F('0.001')


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(x):
    q = F(x)
    return arb(q.numerator) / q.denominator


def ticks(x, den=10**12):
    return [int((x * den).lower().floor().unique_fmpz()),
            int((x * den).upper().ceil().unique_fmpz())]


def sym(x):
    return arb(0, x.abs_upper())


def spread(state):
    return abs(state[3]).max(abs(state[4])).max(abs(state[3] + state[4]))


def report_state(state):
    return dict(A_ticks=[ticks(x) for x in state[:3]],
                D12_D23_D13_ticks=[ticks(x) for x in (*state[3:5], state[3] + state[4])],
                delta_ticks=ticks(spread(state)))


def clocks(record):
    p, q, exponent = record['height']
    require(record['ordinal'] == 766838725799 and record['part'] == 825
            and record['counts'] == [766838725798, 766838725799]
            and record['hardy_Z_signs'] == [-1, 1], 'use replayed part-825 hit')
    height = (arb(p) * arb(2)**exponent).union(arb(q) * arb(2)**exponent)
    theta = {j: (1 - arb(j)/1734).acos() for j in (244, 724, 804)}
    first = height * (theta[724] - theta[244]) / (2 * arb.pi())
    difference = height * (theta[724] - theta[804]) / (2 * arb.pi())
    first_winding = int(first.floor().unique_fmpz())
    difference_winding = int((difference + arb(1)/2).floor().unique_fmpz())
    u = first - first_winding
    d = difference - difference_winding
    stability = u.min(abs(u - arb(1)/2)).min(1-u)
    require(stability > ball('0.005'), 'original stable first-clock window')
    return u, d, stability, first_winding, difference_winding


def root_at(flow, masses, value, center, difference):
    """Finite time-width D12 or D13 residual bounds from average velocities."""
    c = ball(center)
    radius = ball(ROOT_RADIUS)
    span = c + sym(radius)
    eps = sym(flow.eps)
    tube = tuple(x + sym(flow.pad) for x in value)
    speed, = flow.derivatives(span, tube, masses, 0)
    rates = tuple(v + eps for v in speed)
    require(all(radius * abs(v) < flow.pad for v in rates), 'local two-sided first-exit check')
    tube = tuple(x + sym(radius * abs(v)) for x, v in zip(value, rates, strict=True))
    speed, = flow.derivatives(span, tube, masses, 0)
    rates = tuple(v + eps for v in speed)
    at_center = sum(value[i] for i in difference)
    rate = sum(rates[i] for i in difference)
    left, right = at_center - radius*rate, at_center + radius*rate
    require(rate < 0 and left > 0 > right, f'projected root bracket at {center}: {left}, {right}')
    offset = -at_center / rate
    state = [x + offset * v for x, v in zip(value, rates, strict=True)]
    if difference == (3,):
        state[3] = arb(0)
        common = state[0].intersection(state[1])
        state[0] = state[1] = common
    else:
        residual = state[4].intersection(-state[3])
        state[3], state[4] = -residual, residual
        common = state[0].intersection(state[2])
        state[0] = state[2] = common
    root = c + offset
    return dict(time_ticks=ticks(root), scale_gev=ticks(flow.mu0 * root.exp(), 1),
                time_face_D_ticks=[ticks(left), ticks(right)], **report_state(state)), state


def integrate(flow, masses, top, step):
    value = (*flow.initial[:-1], 2 * top.log())
    physical_start = (arb(10**13) / flow.mu0).log()
    require(physical_start < ball(CENTER_12 - ROOT_RADIUS)
            < ball(CENTER_13 - ROOT_RADIUS) < ball(PRESET_TIME) < flow.end, 'physical scale ordering')
    eps = sym(flow.eps)
    slope_upper = [None, None]
    floor = None
    readings = {}
    start = F(0)
    for stop in (CENTER_12, CENTER_13, PRESET_TIME, flow.end):
        end = stop if isinstance(stop, arb) else ball(stop)
        count = int(((end - ball(start))/ball(step)).floor().unique_fmpz())
        for index in range(count + 1):
            t = ball(start + index * step)
            h = ball(step) if index < count else end - t
            require(h >= 0 and h <= 2*ball(step), 'positive admissible time step')
            if h.is_zero():
                continue
            span = t.union(t + h)
            tube = tuple(x + sym(flow.pad) for x in value)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, 'physical time tube')
            speed, _, third = flow.derivatives(span, tube, masses, 2)
            require(all(h*(abs(v) + flow.eps) < flow.pad for v in speed), 'whole-step first exit check')
            if not span < physical_start:
                lower = min(a.lower() for a in tube[:3])
                floor = lower if floor is None else min(floor, lower)
                for j, v in enumerate(speed[3:5]):
                    rate = v + eps
                    require(rate < 0, 'strict difference monotonicity in the full physical window')
                    upper = rate.upper()
                    slope_upper[j] = upper if slope_upper[j] is None else max(slope_upper[j], upper)
            first, second = flow.derivatives(t, value, masses, 1)
            perturb = sym(flow.eps*h*(h/4).exp())
            value = tuple(x+h*(v+h*(a/2+h*j/6))+perturb
                          for x, v, a, j in zip(value, first, second, third, strict=True))
        if isinstance(stop, F):
            readings[stop] = value
            start = stop
    require(value[4] > 0 and floor > ball('27.65'), 'D23 positive everywhere and A floor')
    root12, state12 = root_at(flow, masses, readings[CENTER_12], CENTER_12, (3,))
    root13, state13 = root_at(flow, masses, readings[CENTER_13], CENTER_13, (3, 4))
    require(state12[4] > 0 and state13[4] > ball(TOLERANCE), 'no exact matching or tolerance hit')
    # At t13, A2>A1=A3. For every earlier time Delta >= D23(t),
    # and for every later time Delta >= -D12(t). Both bounds are strict off the root.
    return dict(preset_scale=report_state(readings[PRESET_TIME]),
                unique_D12_root=root12, minimum_spread_at_unique_D13_root=root13,
                physical_upper_scale=report_state(value),
                physical_time_D12_D23_rate_upper_ticks=[ticks(x)[1] for x in slope_upper],
                physical_A_i_floor_ticks=ticks(floor)[0])


def main(ordinate, step):
    ctx.prec, ctx.threads = 192, 1
    pin = run_path(str(PIN / 'ch39-fixed-angle-top-exact-gauge-density.py'))
    with redirect_stdout(sys.stderr):
        flow, fixed = pin['setup']()
    require(pin['TOP'] == TOP_BAND and pin['MU'] == (10**13, 10**15), 'pinned top and scale bands')
    u, d, stability, k, j = clocks(ordinate)
    shift = max(abs(q) for q, *_ in flow.fields) * arb(2).sqrt() * abs(d)
    half_gap = ball('0.12').sqrt()
    require(shift < half_gap and shift < 1, 'positive shifted gaps')
    shifted_dirac = (half_gap - shift)**2
    shifted_scalar = (1 - shift)**2
    a_min = (ball(flow.kk)/10**15)**2
    dirac_tail = ball('4.1') * (-shifted_dirac*(a_min-5)).exp()
    x = (-shifted_scalar*a_min).exp()
    scalar_tail = 8*x*(1+x*x)/(1-x)**4
    require(dirac_tail < ball('1.1e-20') and scalar_tail < ball('8.4e-172'), 'recomputed full-window heat-tail caps')
    low = run_path(str(pin['source_path'](pin['FLOW'], pin['FLOW_SHA'])))
    group = low['load'](low['GROUP'])
    dirac = [group['dirac_group']((field[:3],)) for field in flow.fields[:5]]
    pi = arb.pi()
    for row, projected in zip(fixed['ROWS'], flow.coeffs, strict=True):
        scalar_norm = sum(abs(beta)+sum(map(abs, matrix))/10 for beta, matrix in projected[1:])
        dirac_norm = sum(abs(ball(sum(a*b for a,b in zip(row, beta, strict=True))))/(2*pi)
                         + sum(abs(ball(sum(a*b for a,b in zip(row, col, strict=True))))
                               for col in zip(*matrix, strict=True))/(80*pi**2)
                         for beta, matrix in dirac)
        require(scalar_tail*scalar_norm + dirac_tail*dirac_norm < flow.eps,
                'recomputed omitted forcing per coupling and difference row')
    masses = tuple(ball(F(m*m, flow.mu0**2)) + 2*(q*(flow.kk//flow.mu0)*d)**2
                   for q, _, _, _, m in flow.fields)
    lower, upper = map(ball, TOP_BAND)
    cases = {'fixed_prior_top': ball(FIXED_TOP), 'whole_top_band': lower.union(upper),
             'lower_band_endpoint': lower, 'upper_band_endpoint': upper}
    results = {name: integrate(flow, masses, top, step) for name, top in cases.items()}
    result = dict(source_commit=SOURCE, ordinal=ordinate['ordinal'], first_clock_ticks=ticks(u, 10**18),
                  signed_difference_clock_ticks=ticks(d, 10**18), clock_tick_denominator=10**18,
                  raw_clock_windings=[k, j], distance_to_half_integer_ticks=ticks(stability, 10**18),
                  spectral_shift_upper_ticks=ticks(shift, 10**18)[1],
                  dirac_gap_lower_ticks=ticks(shifted_dirac, 10**18)[0],
                  scalar_shift_factor_lower_ticks=ticks(shifted_scalar, 10**18)[0],
                  dirac_tail_upper=str(dirac_tail.upper()), scalar_tail_upper=str(scalar_tail.upper()),
                  full_tower_forcing_cap='1e-18',
                  top_initial_condition=FIXED_TOP, top_closed_band=TOP_BAND,
                  physical_window_gev=pin['MU'], spread_tolerance=str(TOLERANCE),
                  preset_log_scale=str(PRESET_TIME), root_bracket_radius=str(ROOT_RADIUS),
                  result_tick_denominator=10**12, step=str(step),
                  pinned_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(PIN.iterdir())}, cases=results)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main(json.loads((HERE / 'ordinate.json').read_text()), F(sys.argv[1]) if len(sys.argv) > 1 else F(1, 256))
