"""Use Schoenfeld's RH error and signed convex margins to cover all harmonic prime cutoffs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
FINITE = run_path(str(HERE / 'ch39-monotone-prime-weights.py'))
SOURCE = FINITE['SOURCE']
require = FINITE['require']


def analytic_bounds():
    low = arb(FINITE['LIMIT'])
    high = arb(10)**27
    L, H = low.log(), high.log()
    require(low>=2657 and L>2, 'Schoenfeld floor or error monotonicity failed')
    # Reciprocal prime mass in the unknown interval, endpoints plus the error integral.
    reciprocal_mass = (H/L).log() + (4*L+4)/(8*arb.pi()*low.sqrt())
    y = high.sqrt()
    # Compare pi(high)-pi(y) with li(high)-li(y) over [y,high]; pi(y)<=y.
    count_ratio = 1/y + 2/H + (y*H+y.sqrt()*H/2)/(8*arb.pi()*high)
    anchor_loss = (1+arb('0.095284'))*count_ratio
    require(reciprocal_mass < arb('1.51') and anchor_loss < arb('0.04'),
            'insufficient uniform middle or large-cutoff margins')
    return reciprocal_mass, anchor_loss


def scan(part):
    ctx.prec,ctx.threads=160,1
    middle_loss, anchor_loss = analytic_bounds()
    raw=SOURCE['EVIDENCE'].read_bytes()
    require(sha256(raw).hexdigest()==SOURCE['EXPECTED_SHA'],'changed zero records')
    cases=[case for seg in json.loads(raw)['segments'] for case in seg['cases']]
    lo,hi=(part-1)*len(cases)//30,part*len(cases)//30
    primes=FINITE['primes_through'](FINITE['LIMIT'])
    require(len(primes)==78498,'changed finite prime count')
    records=[]
    for k,n,_,windows in cases[lo:hi]:
        g=acb.zeta_zero(n).imag
        require(g>14 and g<2_000_000_000,'outside RH phase estimate')
        sides=FINITE['polygon'](g)
        total=acb(0)
        mass=arb(0)
        for p in primes:
            total+=acb(0,g*arb(p).log()).exp()/p
            mass+=arb(1)/p
        margins=[(b*mass-(v.conjugate()*total).real-(1-b)*middle_loss-anchor_loss).lower()
                 for v,b in sides]
        margin=min(margins)
        require(margin>arb('0.9'),f'unresolved full cutoff range for {n}')
        records.append({'ordinal':n,'winding':k,'post_tail_margin':margin.str(20),
                        'windows':[ix for ix,_ in windows]})
    return {'part':part,'case_indices':[lo,hi],'middle_mass_ceiling':middle_loss.str(18),
            'large_cutoff_anchor_ceiling':anchor_loss.str(18),'records':records}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part',type=int,choices=range(1,31))
    print(json.dumps(scan(parser.parse_args().part),separators=(',',':')))
