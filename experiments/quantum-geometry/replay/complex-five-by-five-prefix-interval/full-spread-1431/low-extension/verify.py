"""Exact localized replay of the 14.31 low-spread extension."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import runpy
from collections import Counter

PORTABLE = Path(__file__).resolve().parents[1]
LOW = PORTABLE / 'low'
PORTABLE_SHA = '131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967'
ADAPT_SHA = 'f0ea252e55e9d92b0d949781e4f2dae06818639089a8c84b10144297c77b8fb3'

adapt = LOW / 'adapt.py'
assert sha256(adapt.read_bytes()).hexdigest() == ADAPT_SHA
assert sha256((PORTABLE.parent / 'verify_full_spread.py').read_bytes()).hexdigest() == PORTABLE_SHA
inherited = runpy.run_path(str(adapt))
assert sha256(inherited['scope']['phase_source']).hexdigest() == PORTABLE_SHA
source = inherited['source']

changes = [
    ('OFFSET = Q(".00030")', 'OFFSET = Q(".00010")'),
    ('    young = Q(".75")', '    young = Q(".65")'),
    ('            left += delta_credit*delta_floor-slack',
     '''            joint_credit = delta_credit*delta_floor
            Wlo = r+zl-fh
            q_hi = max(u,min(Rmax,r0(lo)+zh))
            local_base = Q(0)
            if Wlo > 0:
                local_base = (2*G/3)*Wlo*fl*(1/q_hi-1/max(u,Rmax))
                for t in (Q(1,40), Q(7,200), Q(1,20), Q(3,40), Q(1,10), Q(3,20), Q(1,4)):
                    gain = min(root_floor(f)-(1-f)*t/2-2*f/3 for f in (fl,fh))
                    if gain <= 0:
                        continue
                    gain_hi = max(Q(0),root_ceiling(fh)-(1-fh)*t/2-2*fl/3)
                    gamma_joint = root_ceiling(fh)/2+1/(4*t)
                    debit_extra = G*(gain_hi/r+(1-r)*max(Q(0),gamma_joint-gamma))
                    if debit_extra <= delta_credit:
                        joint_credit = max(joint_credit,
                            (delta_credit-debit_extra)*delta_floor
                            +G*Wlo*(1/q_hi-1)*gain)
            left += joint_credit+local_base-slack'''),
    ('    delta_credit = 2*(1-Xmax)-young-G*s(lo)/(2*r)',
     '    gamma = 1+coarse/3\n'
     '    leverage = (2*G/3)*(1/max(u,Rmax)-1)\n'
     '    assert leverage > 0\n'
     '    debit = G*((s(lo)/2+coarse/6)/r+(1-r)*gamma)\n'
     '    delta_credit = 2*(1-Xmax)-young-debit'),
    ('        pack_slope = J if rate == large else curvature',
     '        pack_slope = (J if rate == large else curvature)+leverage\n'
     '        curvature += leverage'),
    ('            mu = 3+hi\n            trace = 5+Q(13,4)*hi+2*fh',
     '            mu = 3+Q(3,4)*hi\n            trace = 5+3*hi+2*fh'),
]
def load(selected_changes):
    modified = source
    for old, new in selected_changes:
        assert modified.count(old) == 1, old
        modified = modified.replace(old, new, 1)
    ns = {'__name__': 'low_spread_extension', '__file__': str(inherited['DONOR'])}
    exec(compile(modified, '<extended R355 verifier>', 'exec'), ns)
    return ns

START = Q(6183, 25000)
END = Q(13, 50)
SCHEDULE = tuple(tuple(map(Q, row.split())) for row in (
    '.24732 .250 .3065',
    '.250 .252 .307',
    '.252 .254 .3075',
    '.254 .256 .308',
    '.256 .258 .3085',
    '.258 .259 .3081',
    '.259 .260 .3081',
))


def moments_and_dual():
    inherited_verifier = LOW / 'verify.py'
    assert sha256(inherited_verifier.read_bytes()).hexdigest() == (
        '2d015be9ad995642176b4940614937dc298c501a280c34fb9f466bd1cdc24115')
    runpy.run_path(str(inherited_verifier))['verify_moments']()

    def multiply(a, b):
        coefficients = [Q(0)]*(len(a)+len(b)-1)
        for i, c in enumerate(a):
            for j, d in enumerate(b):
                coefficients[i+j] += c*d
        return coefficients

    # Coefficients are ordered from constant to quartic.
    alpha, beta, gamma, eta = Q('.018'), -Q('.098'), Q('.1425'), Q('.4375')
    assert multiply(multiply([1,-1], [Q('.16'),-Q('.8'),1]), [Q('1.8'),1]) == [
        16*alpha,16*beta,16*gamma,0,-1]
    assert multiply([1,-1], [Q('.018'),-Q('.08'),Q('.5'),Q('.5')]) == [
        alpha,beta,gamma+eta,0,-Q('.5')]
    assert Q('.08')**2 < 4*Q('.5')*Q('.018')
    assert alpha+beta/2+gamma*Q(3,10)+eta/10 == Q(111,2000)


def replay(schedule):
    ns = load(changes)
    assert ns['TRIAL'] == Q(1431,100) and ns['A'] == Q(69,500)
    ns['closed_partition']([row[:2] for row in schedule], START, END)
    panels, counts, used = [], Counter(), set()
    for params in schedule:
        row, floors = ns['band'](*params, depth_limit=24)
        assert floors == set(map(Q,row['phase_floors']))
        used.update(floors)
        counts.update(row['cells'])
        panels.append(row)
    ns['closed_partition']([tuple(map(Q, row['closed_y'])) for row in panels], START, END)
    phase_rows = []
    for rho in sorted(used):
        ratio, ceiling, tiles = ns['phase'](rho)
        assert ceiling < 0
        phase_rows.append(dict(rho=str(rho), D=str(ns['deficit'](rho)),
                               ratio=ratio, ceiling_e12=ceiling, tiles=tiles))
    affine = min(p['affine_reserve_e12'] for p in panels if p['affine_reserve_e12'] is not None)
    squared = min(p['squared_gap_e12'] for p in panels if p['squared_gap_e12'] is not None)
    assert affine > 0 and squared > 0
    return dict(closed_y=list(map(str,(START,END))), panels=panels, counts_by_comparison=dict(counts),
                terminal_cells=sum(counts.values()), phase=phase_rows, phase_floors=len(phase_rows),
                phase_tiles=sum(r['tiles'] for r in phase_rows),
                phase_ceiling_e12=max(r['ceiling_e12'] for r in phase_rows),
                max_phase_ratio=max(r['ratio'] for r in phase_rows), affine_reserve_e12=affine,
                signed_squared_reserve_e12=squared, strict_budget_excess_lower=str(ns['MARGIN']),
                minimum_top_pair_reserve_e12=min(p['top_pair_reserve_e12'] for p in panels))


def controls():
    try:
        replay(SCHEDULE[:3]+SCHEDULE[4:])
    except AssertionError:
        pass
    else:
        raise AssertionError('gapped schedule accepted')

    # Keep the tightened phase and cofactor floors while dropping the cap refinements.
    old = load([patch for patch in changes if patch[0].startswith(('OFFSET', '            mu'))])
    try:
        old['band'](*SCHEDULE[-1], depth_limit=24)
    except ValueError as failure:
        assert failure.args[0][0] == 'unresolved cell'
        return dict(omitted_panel_rejected=True, cap_ablation_unresolved=list(failure.args[0]))
    raise AssertionError('cap ablation closed the terminal panel')


if __name__ == '__main__':
    moments_and_dual()
    result = replay(SCHEDULE)
    result['controls'] = controls()
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
