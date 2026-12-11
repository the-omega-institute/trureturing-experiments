"""Compare independently saved acquisition and independently consume owner bytes.

Independent serialization widths are measured, not asserted identical.
Finite agreement does not establish infinite physical realization.
"""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
ROOT = ROUND.parent
COUNT = Counter()


def ck(v,label):
    assert v,label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def st(x): return x.str(180,more=True)


def main():
    ctx.prec = 60000
    independent = read(HERE/'independent_mixed.json')
    ck(independent['derived_and_written_before_reading_owner'] and
       not independent['source']['owner_r654_artifacts_read'], 'saved_blind_independent_acquisition')
    owner, level = read(ROUND/'refined_source.json'), read(ROUND/'fixed_parent_level.json')
    source = independent['source']
    own = {(x['stage'],x['j']):x for x in owner['added_nodes']}
    ind = {(x['stage'],x['j']):x for x in source['selected_nodes']}
    ck(len(own) == 384 and own.keys() == ind.keys(), 'all_prescribed_actual_node_keys_agree')
    for key,x in own.items():
        y = ind[key]
        ck((x['coordinate'],x['weight']) == (y['coordinate'],y['weight']), 'every_actual_coordinate_and_weight_agrees')
        a,b = arb(x['weighted_value']),arb(y['weighted_value'])
        ck(a.overlaps(b) and abs(a-b) < arb('1e-450'), 'all_384_independent_signed_node_enclosures_agree')
    ck(owner['parts'].keys() == source['parts'].keys(), 'six_changed_debits_agree')
    for key,value in owner['parts'].items():
        a,b = arb(value),arb(source['parts'][key])
        ck(a.overlaps(b) and abs(a-b) < arb('1e-450'), 'six_independent_signed_subtotals_agree')
    ck(arb(owner['signed_added_block']).overlaps(arb(source['correction'])), 'complete_signed_increment_agrees')
    for key,value in owner['error_components'].items():
        ck(arb(value).overlaps(arb(source['error_components'][key])), 'all_twenty_analytic_debits_agree')
        if key not in source['parts']:
            ck(value == source['error_components'][key], 'other_fourteen_analytic_strings_identical')
    ck(owner['reverse_conversion_explicit_radius'] == source['reverse_conversion_explicit_radius'], 'reverse_conversion_allowance_identical')
    consumer_path = ROOT/'r653/review/independent_historical.py'
    spec = spec_from_file_location('ind654_same_owner_consumer',consumer_path)
    consumer = module_from_spec(spec)
    spec.loader.exec_module(consumer)
    consumer.COUNT = Counter()
    literal_consumer = consumer.consume(owner)
    for a,b in zip(literal_consumer['level_bounds'],level['level_bounds']):
        ck(abs(arb(a)-arb(b)) < arb('1e-460'), 'same_literal_owner_source_parent_endpoints_agree')
    for a,b in zip(literal_consumer['actual_V11_band'],level['actual_V11_band']):
        ck(abs(arb(a)-arb(b)) < arb('1e-160'), 'same_literal_owner_source_same_root_band_agrees')
    ck(literal_consumer['sign'] == level['sign'], 'same_literal_owner_source_sign_agrees')
    ck(literal_consumer['parent_endpoint_and_straddle_conditionally_excluded'] ==
       level['parent_strict_straddles_conditionally_excluded'], 'same_literal_owner_source_conditional_exclusion_agrees')
    il,iu = map(arb,independent['consumer']['level_bounds'])
    ol,ou = map(arb,level['level_bounds'])
    extra = ((iu-il)-(ou-ol))/2
    ck(abs((ol-il)-extra) < arb('1e-460') and abs((iu-ou)-extra) < arb('1e-460'),
       'independent_serialization_endpoint_differences_equal_extra_radius')
    ck(independent['consumer']['sign'] == level['sign'], 'independent_complete_source_same_sign')
    ck(independent['consumer']['parent_endpoint_and_straddle_conditionally_excluded'] ==
       level['parent_strict_straddles_conditionally_excluded'], 'independent_complete_source_same_conditional_exclusion')
    out = {'scope':'finite directed comparison; infinite physical realization unproved',
        'program_sha256':sha(Path(__file__)),
        'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HERE/'independent_mixed.json',ROUND/'refined_source.json',ROUND/'fixed_parent_level.json',consumer_path)},
        'all_384_nodes_agree':True, 'independent_serialization_extra_radius':st(extra),
        'owner_literal_source_consumer':literal_consumer,
        'comparison_assertions':dict(COUNT), 'comparison_assertions_total':sum(COUNT.values()),
        'fresh_same_owner_source_consumer_assertions':dict(consumer.COUNT),
        'fresh_same_owner_source_consumer_assertions_total':sum(consumer.COUNT.values()),
        'total_assertions':sum(COUNT.values())+sum(consumer.COUNT.values()),
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    (HERE/'compare_mixed.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'comparison_assertions':sum(COUNT.values()),
        'same_owner_source_assertions':sum(consumer.COUNT.values()),
        'extra_radius':st(extra), 'owner_consumer':literal_consumer},indent=2),flush=True)


if __name__ == '__main__':
    main()
