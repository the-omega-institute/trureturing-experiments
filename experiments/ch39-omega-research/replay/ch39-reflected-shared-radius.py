"""Recheck the strict margins needed for an open family with one fixed radial action."""
import argparse
import json
from pathlib import Path
from flint import arb

HERE=Path(__file__).resolve().parent


def margins(source):
    def load(root, name):
        return json.loads((root/(name+'.json')).read_bytes())
    shape=load(HERE,'ch39-clock-reflected-sign-vacuum')
    label=load(HERE,'ch39-finite-residue-prime-vacuum')
    gauge=load(source,'ch39-outer-actual-zero-exact-gauge')
    zero=shape['ordinal']
    assert zero==label['ordinal']==2852211511
    node=gauge['actual_zeros'][str(zero)]
    left=node['isolating_top_endpoints']['0.86198']
    right=node['isolating_top_endpoints']['0.86213']
    tube=node['isolating_top_box']
    assert node['arithmetic']['strip_counts']==[zero-1,zero]
    assert left['D23_at_D12_root_ticks'][0]>0>right['D23_at_D12_root_ticks'][1]
    assert tube['left_D12_ticks'][0]>0>tube['right_D12_ticks'][1]
    assert tube['physical_D12_rate_upper_ticks']<0
    assert arb(shape['single_cell_angular_block_lower'])>2
    assert arb(shape['radial_lower'])>arb('4.7248e-14')
    z_margin=arb(label['pure_two_unrescaled'])-arb(label['every_other_pure_prime_cap'])
    assert z_margin>arb('1.87')
    gaps=gauge['gap_tick_denominator']
    return dict(ordinal=zero,reference_energy='5e-16',fixed_eight_power_coefficient='0',
                angular_lower='2',radial_lower='4.7248e-14',prime_partition_gap_lower='1.87',
                D23_endpoint_strict_ticks=[left['D23_at_D12_root_ticks'][0],right['D23_at_D12_root_ticks'][1]],
                gap_tick_denominator=gaps,top_bracket=['0.86198','0.86213'],
                common_radial_coefficients_after_reference_fit=2,
                varying_outputs=['stationary radius','vacuum energy','top input','crossing scale'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE)
    print(json.dumps(margins(cli.parse_args().source),indent=2))
