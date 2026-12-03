"""All-prime ranking at the pinned shell alias in the residue-reflection model.

Run via ../replay.py with the four immutable input files. The actual-zero and geometric-alias certificates
are inputs; this script recomputes the prime scores with directed balls.
"""
import hashlib
import json
from math import isqrt
from pathlib import Path

from flint import acb, arb, ctx, __version__, __FLINT_VERSION__

ctx.prec, ctx.threads = 192, 1
REPLAY = 'experiments/ch39-omega-research/replay/'
PINS = {
    'census': ('ff96ff0f69548b4e759fb0ce6e395c471e931b14', 'ch39-shell-zero-alias-height-300b.json'),
    'residues': ('487dc7002cad1fda5997de75b3b87a7556da3f4c', 'ch39-finite-residue-prime-vacuum.json'),
    'reflection': ('99c8d8d13fcff0e56e690eac71027fa5a7281b52', 'ch39-clock-reflected-sign-vacuum.json'),
    'fixed_action': ('1a0d471afb998e76471822706e48643404d6bf94', 'ch39-reflected-shared-radius.json'),
}


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


source_digests = {}


def source(name):
    commit, filename = PINS[name]
    data = (Path(__file__).resolve().parent / 'pinned' / filename).read_bytes()
    source_digests[name] = dict(commit=commit, path=REPLAY + filename,
                                sha256=hashlib.sha256(data).hexdigest())
    return json.loads(data)


def circ(value):
    lift = (value + arb(1)/2).floor().unique_fmpz()
    require(lift is not None, 'unique circular representative')
    return value - int(lift)


def height(row):
    lo, hi, exponent = row['dyadic_height']
    require(row['height_endpoint_counts'] == [row['ordinal']-1, row['ordinal']],
            'pinned exact ordinal certificate')
    return (arb(lo)*arb(2)**exponent).union(arb(hi)*arb(2)**exponent)


TURN = 2*arb.pi()
T = arb(29)/21
LAM = arb(1)/20000000
TAU = T*LAM**2
OMEGA = acb(-arb(1)/2, arb(3).sqrt()/2)
MULTIPLICITIES = (7, 6, 6)


def signed_angle(gamma):
    theta724, theta804 = ((1-arb(chord)/1734).acos() for chord in (724,804))
    return circ(gamma*(theta724-theta804)/TURN)


def arm(angle):
    return (acb(0,TURN*angle).exp()-1)/(T*LAM)


def partition(gamma, amplitude, p):
    v = amplitude*acb(0,gamma*arb(p).log()).exp()
    k = [(w*v).real for w in (1,OMEGA,OMEGA.conjugate())]
    weights = [m*v.exp() for m,v in zip(MULTIPLICITIES,k)]
    z = sum(weights)/19
    log_score = (z/p).log()
    mean = sum(w*v for w,v in zip(weights,k))/sum(weights)
    variance = sum(w*(v-mean)**2 for w,v in zip(weights,k))/sum(weights)
    return log_score, k, -TAU*(10*log_score+mean), TAU*(12*log_score-5*mean-variance)


def primes_through(limit):
    return [p for p in range(2,limit+1)
            if all(p % divisor for divisor in range(2,isqrt(p)+1))]


def enclosure(obj):
    return obj.str(22)


def rank(gamma, angle, expected):
    amplitude = arm(angle)
    s = abs(amplitude)
    log_peak = ((7*s.exp()+12*(-s/2).exp())/19).log()
    # Every omitted prime is >= 79. Enumerate the entire finite remainder.
    scores = {p: partition(gamma, amplitude, p) for p in primes_through(73)}
    winner, runner_up = expected
    tail = log_peak-arb(79).log()
    best, second = scores[winner][0], scores[runner_up][0]
    require(best > second > tail, 'top two strictly dominate omitted primes')
    require(all(second > value[0] for p,value in scores.items()
                if p not in expected), 'top two dominate every enumerated competitor')
    log_two = scores[2][0]
    preselection = log_two-(log_peak-arb(3).log())
    require((preselection > 0) if winner == 2 else (preselection < 0),
            'strict preselection predicate')
    summary = dict(signed_angle_turns=enclosure(angle), arm_magnitude=enclosure(s),
                   log_peak=enclosure(log_peak), log_tail_cap=enclosure(tail),
                   omitted_primes_at_least=79,
                   ranking_top_two=list(expected),
                   winner_margin_log=enclosure(best-second),
                   winner_margin_energy_over_M0_fourth=enclosure(TAU*(best-second)),
                   pure_two_vs_peak_over_three_log_margin=enclosure(preselection),
                   pure_two_partition_over_peak_over_three=enclosure(preselection.exp()),
                   energy_advantage_winner_over_two=enclosure(arb(0) if winner == 2 else TAU*(best-log_two)),
                   log_scores={str(p):enclosure(data[0]) for p,data in scores.items()},
                   thermal_radial_force_at_x0={str(p):enclosure(scores[p][2]) for p in set([2,winner,runner_up])},
                   thermal_P_at_x0={str(p):enclosure(scores[p][3]) for p in set([2,winner,runner_up])})
    return summary,scores


def main():
    census = source('census')
    reference, alias = census['reference_self_match'], census['independently_replayed_hit_witnesses'][0]
    ref_gamma, alias_gamma = height(reference), height(alias)
    ref_angle, alias_angle = signed_angle(ref_gamma), signed_angle(alias_gamma)
    require(reference['ordinal'] == 2852211511 and alias['ordinal'] == 766838725799,
            'assigned reference and alias')
    require(arb(alias['direct_19x19']['sup_distance']) < arb('2e-5'), 'pinned raw alias')
    ref_phase, alias_phase = (circ(g*arb(2).log()/TURN) for g in (ref_gamma,alias_gamma))
    separation = abs(circ(alias_phase-ref_phase))
    require(arb('0.3730795090') < separation < arb('0.3730795091'), 'prime phase holdout')
    fixed = source('fixed_action')
    reflected = source('reflection')
    residue = source('residues')
    require(fixed['ordinal'] == reflected['ordinal'] == residue['ordinal'] == reference['ordinal'],
            'same reference action')
    require(fixed['fixed_eight_power_coefficient'] == '0' and fixed['reference_energy'] == '5e-16'
            and reflected['mixed_block_at_reflection_center'] == 0 and residue['registers'] == 2,
            'fixed source terms')
    ref_result, ref_scores = rank(ref_gamma, ref_angle, (2,5))
    alias_result, alias_scores = rank(alias_gamma, alias_angle, (31,59))
    phase_result, phase_scores = rank(alias_gamma, ref_angle, (2,5))
    require(ref_scores[2][0].exp().overlaps(arb(residue['pure_two_unrescaled'])), 'original residue trace')
    # At the actual alias center for x=log(M/M0), k_j scales as exp(x).
    # A single term with weight >=6 puts a lower bound on p=3; all p=2
    # terms put an upper bound on p=2. Prove strict failure for exp(x)>=.01.
    k2, k3 = alias_scores[2][1], alias_scores[3][1]
    def maximum(values):
        result = values[0]
        for value in values[1:]:
            result = result.max(value)
        return result
    delta = maximum(k3)-maximum(k2)
    reject_margin = delta/100 + (arb(6)/19).log() - (arb(3)/2).log()
    require(delta>0 and reject_margin>0, 'all scales M/M0 >= .01 exclude pure two at alias center')
    return dict(schema='ch39-residue-reflection-prime-selection-heldout/v1',
                toolchain=dict(python_flint=__version__, flint=__FLINT_VERSION__, precision_bits=ctx.prec),
                source_digests=source_digests,
                reference_ordinal=reference['ordinal'], alias_ordinal=alias['ordinal'],
                reference_height=enclosure(ref_gamma), alias_height=enclosure(alias_gamma),
                reference_prime_two_turns=enclosure(ref_phase), alias_prime_two_turns=enclosure(alias_phase),
                circular_prime_two_separation=enclosure(separation),
                reference=ref_result, actual_alias=alias_result,
                phase_only_control_at_reference_angle=phase_result,
                scale_exclusion=dict(delta_max_k3_minus_k2=enclosure(delta),
                    log_score_three_minus_two_lower_at_M_over_M0_eq_0_01=enclosure(reject_margin),
                    applies_to='all M/M0 >= 0.01 at actual alias reflection center'),
                radial_thermal_force_difference_alias_p31_minus_reference_p2=enclosure(alias_scores[31][2]-ref_scores[2][2]),
                reference_radial_lower=reflected['radial_lower'],
                scope='Fixed reference action, finite arbitrary prime weights, symmetric reflection center. Interval ranking uses pinned actual-zero certificates. Rank alone supplies no radial root or full vacuum certificate.')


if __name__ == '__main__':
    print(json.dumps(main(), indent=2, sort_keys=True))
