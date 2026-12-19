"""Check the R562 optimizer certificate and recompute its physical score bounds."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

EVIDENCE = Path('/tmp/ch39-8453-evidence')
BATCH = EVIDENCE / 'sshx-r562-structural-and-delivery.AOheYuGZ'
PROOF = BATCH / 'residual-tail-optimizer-derivative'
ATTEMPT = BATCH / 'native-run-root/6b1fd9cfb680729bc614162d/attempt-1'
DIRECT = EVIDENCE / 'sshx-r563-real-gap-and-residual.KvAWDBmK/residual-pair-direct-audit/direct_audit.py'
PINS = {
    PROOF / 'optimizer.py': 'f501ede2ce0f60ef6dc6f66de88f1fd8e3ebd86a0c94a48a1a7cd76af3396a09',
    PROOF / 'optimizer-receipt.json': 'c7cb600616be8696e89ddf2d7d03b9fe5d6fe226642abee6384e804a7d51c3ac',
    PROOF / 'proof.md': '898ba9b6935c4e46437c5e6545a25f909e6505f08ad4e0e7afbbaff48d3fe229',
    DIRECT: 'a4ea77a1fa338a9be579a78a4e0f23d9068c29c5de9f55a052e094166f951bbb',
}
SCALE = 10**105
T = Q(196, 25)
K = Q(3, 10)


def read(path):
    return json.loads(path.read_bytes())


def transfer(word):
    return 5 * Q(5, 8)**(len(word) - word.count('3')) * Q(17, 40)**word.count('3')


def scaled(bounds):
    return tuple(Q(value, SCALE) for value in bounds)


def upper_grid(value, scale=SCALE):
    value *= scale
    return -(-value.numerator // value.denominator)


def native():
    for path, digest in PINS.items():
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    batch = read(BATCH / 'batch-report.json')
    assert batch['all_workers_waited'] and not batch['interrupted']
    worker, = (item for item in batch['workers'] if Path(item['run_dir']) == ATTEMPT)
    assert worker['runner_exit_code'] == 0 and worker['receipt_error'] is None
    status = read(ATTEMPT / 'status.json')
    assert status['status'] == 'COMPLETE' and status['carrier_exit'] == 0
    assert status['stage'] == 'thinking' and status['verdict'] == 'propose'
    assert Path(status['work_target']) == PROOF
    assert (ATTEMPT / 'carrier.exit').read_bytes().strip() == b'0'
    assert (ATTEMPT / 'completion.sentinel').read_bytes().strip() == b'complete'
    envelope = read(ATTEMPT / 'result.json')
    assert envelope.keys() == {'conclusion', 'log_ref'}
    for name, info in envelope['conclusion']['verification']['artifacts'].items():
        assert info == {'path': str(PROOF / name), 'sha256': PINS[PROOF / name]}
    return read(PROOF / 'optimizer-receipt.json')


def main():
    assert __debug__
    archive = native()
    for path, digest in archive['source_sha256'].items():
        assert sha256(Path(path).read_bytes()).hexdigest() == digest, path
    direct = run_path(str(DIRECT))
    raw, prior, frontier = direct['data']()
    closure = archive['closure']
    eta = tuple(map(Q, closure['strength']))
    window = tuple(map(Q, closure['terminal_ratio_window']))
    assert T == Q(closure['threshold'])
    assert eta == tuple(map(Q, frontier['strength_bracket']))
    assert window == tuple(Q(x, frontier['original_terminal_window_denominator'])
                           for x in frontier['original_terminal_window_numerators'])
    first, second = (archive[key]['even_suffix'] for key in ('1322', '2322'))
    suffixes = list(frontier['physical_even_suffixes'])
    assert [s for s in suffixes if frontier['physical_even_suffixes'][s]['score_minus_tail_e100'][1] >= 0] == [first, second]
    comparator = archive['comparator']
    original = json.loads(raw[direct['PHASE'] / 'tie-124/receipt.json'])['guide']
    ending = '132231132231' + first
    assert ending == comparator['ending']
    assert comparator['finite_periods'] == 300
    tags = direct['admission'](raw, original, ending, suffixes)
    direct['admission'](raw, original, prior['witness']['ending'], suffixes)
    guide = '31' * 300 + ending
    old_guide = '31' * 300 + original['ending']
    previous_guide = '31' * 300 + prior['witness']['ending']
    error = transfer(guide)
    assert error == Q(comparator['transfer_error'])
    assert max(error, transfer(old_guide), transfer(previous_guide)) < Q('1e-190')
    shift = Q('1e-96')
    # Strong curvature gives |x_admitted - x_finite|² <= 200 E / (7 - 2 E).
    for finite in (guide, old_guide):
        tail_error = transfer(finite)
        assert 200 * tail_error / (7 - 2 * tail_error) < shift**2

    I, grid = direct['Interval'], direct['GRID']
    Score = direct['score']

    class Chart(direct['Chart']):
        def matched_box(self, word, *, pure=False):
            start = self.window
            for row in reversed(word):
                start /= self.c if row == '3' else self.side_gain
            transverse = (I.box(0),) * 3 if pure else self.transverse
            path = self.trace(word, (start, *transverse), bounded=True)
            for _ in range(10):
                path[-1] = (path[-1][0].meet(self.window), *path[-1][1:])
                for j in reversed(range(len(word))):
                    r, k, t, h = path[j]
                    path[j] = (r.meet(path[j+1][0] / self.ratio_gain(word[j], h)), k, t, h)
                for j, row in enumerate(word):
                    output = self.bounded(path[j], row)
                    path[j+1] = tuple(x.meet(y) for x, y in zip(path[j+1], output, strict=True))
            return path

    chart = Chart(eta, window)
    guide_path = chart.matched_box(guide, pure=True)
    reference_score = Score(guide_path[-1])
    assert 7 * grid < reference_score.lo <= reference_score.hi < 8 * grid
    assert Score(chart.matched_box(old_guide, pure=True)[-1]).lo > 7 * grid
    curvature_lower = -scaled(comparator['curvature_e105'])[1]
    third = max(map(abs, scaled(comparator['third_e105'])))
    assert third < Q(1, 10)
    old_slopes = scaled(comparator['old_guide_minus_new']['right_minus_left_e105']['log_slope'])
    assert 0 < old_slopes[0] <= old_slopes[1]
    # For the old guide's maximizer, use its curvature after subtracting the Hessian gap.
    old_hess = max(map(abs, scaled(comparator['old_guide_minus_new']['right_minus_left_e105']['log_curvature'])))
    old_displacement = old_slopes[1] / (curvature_lower - old_hess)
    assert old_displacement < Q('7e-88')
    assert (old_hess * old_displacement + third * old_displacement**2 / 2) / curvature_lower < Q('8e-172')
    upgrade = comparator['upgrade_over_previous']['right_minus_left_e105']['score']
    assert upgrade == [3626584872, 3626584873] and scaled(upgrade)[0] > error + transfer(previous_guide)
    assert Q(1, 2) < window[0] < window[1] < 2

    slopes = [abs(old_slopes[1])]

    def check(word, bound):
        values = bound['right_minus_left_e105']
        slope = max(map(abs, scaled(values['log_slope'])))
        hessian = max(map(abs, scaled(values['log_curvature'])))
        slopes.append(slope)
        assert curvature_lower - hessian > K
        delta = scaled(values['score'])[1]
        base = delta / (7 if delta >= 0 else 8) + error / T
        optimized = base + slope**2 / (2 * K)
        independent, divisor = chart.contrast(word, guide, guide_path, Q(0))
        assert divisor > 0
        return {
            'r562_score_upper_e105': values['score'][1],
            'independent_matched_score_e100': independent,
            'independent_divisor_lower_e12': divisor,
            'slope_abs_upper_e105': upper_grid(slope),
            'hessian_abs_upper_e105': upper_grid(hessian),
            'conservative_optimized_log_upper_e105': upper_grid(optimized),
        }, (base, slope, optimized)

    second_proof = archive['2322']
    bare = chart.rooted(second, T)
    second_rows = {}
    for row in '123':
        record, (_, slope, optimized) = check(row + second, second_proof['contexts'][row])
        direct_upper = Q(record['independent_matched_score_e100'][1], 10**100)
        assert direct_upper < 0
        assert direct_upper / 8 + error / T + slope**2 / (2 * K) < 0
        assert optimized < Q('-1.46e-88')
        second_rows[row] = record

    contexts = sorted(prior['layers'][first][-1]['survivors_at_this_or_greater_depth'])
    assert contexts == sorted(a + b + c + '132231' for a in '123' for b in '123' for c in '12')
    for suffix in (first, second):
        check(suffix, archive[suffix[:4]]['bare_comparison'])
    layers = {}
    radius_checks = {}
    for layer in archive['1322']['layers']:
        depth = layer['depth']
        assert contexts == sorted(layer['contexts'])
        assert all(len(ctx + first) == depth for ctx in contexts)
        rows, survivors = {}, []
        for ctx in contexts:
            record, (base, slope, optimized) = check(ctx + first, layer['contexts'][ctx])
            if optimized >= 0:
                survivors.append(ctx)
                rooted = chart.rooted(ctx + first, T)
                record['rooted'] = rooted
                if depth == 87:
                    rho = Q('2e-50')
                    margin = K * rho**2 / 2 - slope * rho - base
                    assert margin > 0 and K * rho > slope
                    radius_checks[ctx] = {
                        'negative_margin_at_2e-50_lower_e105': -upper_grid(-margin),
                        'derivative_margin_at_2e-50_lower_e105': -upper_grid(slope - K * rho),
                    }
            else:
                direct_upper = Q(record['independent_matched_score_e100'][1], 10**100)
                assert direct_upper < 0
                assert direct_upper / 8 + error / T + slope**2 / (2 * K) < 0
            rows[ctx] = record
        assert survivors == layer['survivors']
        layers[depth] = {'rows': rows, 'survivors_for_longer_depths': survivors}
        contexts = sorted(row + ctx for ctx in survivors for row in '123')
    assert list(layers) == list(range(83, 88))
    assert list(radius_checks) == ['1132231132231', '2132231132231']
    low_edge, high_edge = map(scaled, comparator['J_edge_log_slopes_e105'])
    assert low_edge[0] > max(slopes) and high_edge[1] < -max(slopes)
    phase = Q('2.1e-50')
    assert Q(archive['1322']['strict_log_radius_about_finite_guide']) == Q('2e-50')
    assert Q(archive['1322']['strict_log_radius_about_either_admitted_optimizer']) == phase
    assert archive['1322']['minimum_depth'] == 88
    assert Q('2e-50') + shift + old_displacement < phase
    lo, hi = (Q(n, 10**100) for n in prior['optimizer']['tail_optimizer_ratio_e100'])
    archived_lo, archived_hi = scaled(archive['1322']['closed_phase_window_e105'])
    assert archived_lo <= lo * (1 - phase) < hi / (1 - phase) <= archived_hi
    result = {
        'source_stage': str(ATTEMPT / 'result.json'),
        'source_sha256': {str(path): digest for path, digest in PINS.items()},
        'closure': closure,
        'admission': tags,
        'new_guide_score_e105': reference_score.grid_pair(SCALE),
        '2322': {'rooted_depth_74': bare, 'one_row_extensions': second_rows},
        '1322': {'layers': layers, 'strict_radius_direct_checks': radius_checks,
                 'minimum_depth': 88, 'closed_phase_window_e105': archive['1322']['closed_phase_window_e105'],
                 'strict_log_radius_about_either_admitted_optimizer': str(phase)},
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
