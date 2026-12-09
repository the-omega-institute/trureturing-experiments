"""Independent aggregation and scope checks after all producer nodes finish.

Reuses the independently acquired scalar nodes and exact Euler correction.
The result concerns one chosen rational fixture, never physical root pairs.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb,ctx

sys.set_int_max_str_digits(50000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
checks=0


def ck(v):
    global checks
    assert v
    checks+=1


def aa(f):
    f=F(f)
    return arb(f.numerator)/f.denominator


def main():
    ctx.prec=40000
    source=ROOT/'r529/review/scale_review.json'
    source_hash=hashlib.sha256(source.read_bytes()).hexdigest()
    data=json.loads(source.read_text())
    a,q=map(int,data['minimum_fraction'])
    delta=F(*map(int,data['physical_phase_width']))
    N=(delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
    h2=(q*delta)**2
    previous=ROOT/'r535/review/physical_euler_review.json'
    J=F(*map(int,json.loads(previous.read_text())['center_exact']))
    producer_path=HERE.parent/'complete_period.json'
    producer=json.loads(producer_path.read_text())
    own_path=HERE/'scalar_jet_review.json'
    own=json.loads(own_path.read_text())['physical_scale_review']
    ck(producer['input_sha256']==own['input_sha256']==source_hash)
    ck(int(producer['a'])==a and int(producer['q'])==q)
    ck(F(producer['delta'])==delta and int(producer['N'])==N)
    ck(producer['complete_periodic_source'] and producer['source_cutoff'] is None)
    rows=producer['node_values']
    ck([v['index'] for v in rows]==list(range(-42,13)))
    ck((producer['M'],producer['R'],producer['nodes'],producer['spacing'])==(42,12,55,'1/3'))
    for row in rows:
        value=arb(row['normalized_value'])
        ck(value.is_finite() and value.rad()<arb(2)**(-38))
        rho=(arb(row['index'])/3).exp()
        envelope=(-rho).exp()*(rho/8+5*rho*rho/4+rho**3/4)
        ck(abs(value)<envelope)
    values={v['index']:arb(v['normalized_value']) for v in rows}
    comparisons=[]
    for row in own['rows']:
        index=row['j'];rho=(arb(index)/3).exp()
        expected=(arb(row['literal_over_delta'])/aa(q*q*delta)
                  -rho*rho*(-rho).exp()*aa(J/h2))
        ck(expected.overlaps(values[index]))
        comparisons.append({'index':index,'independent_literal_over_delta':row['literal_over_delta'],
                            'centered_normalized_agreement':True})
    s,T=arb(-14).exp(),arb(4).exp()
    Edis=27/((2*arb.pi()**2).exp()-1)
    Eleft=s/8+5*s*s/8+s*s*s/12
    Eright=(-T).exp()*(arb(1)/8+5*(T+1)/4+(T*T+2*T+2)/4)
    E=Edis+Eleft+Eright
    ck(E.overlaps(arb(producer['analytic_radius_over_H2'])))
    quadrature=sum(values.values(),arb(0))/3
    center=aa(J/h2)+quadrature
    ck(center.rad()<E/100)
    ck(center.overlaps(arb(producer['center_over_H2'])))
    enclosure=center+arb(0,E.upper())
    ck(enclosure>0)
    ck(producer['positive'] and not producer['negative'])
    ck(enclosure.overlaps(arb(producer['enclosure_over_H2'])))
    ck((E*aa(h2)).overlaps(arb(producer['analytic_radius'])))
    ck((enclosure*aa(h2)).overlaps(arb(producer['enclosure'])))
    # The analytic debit remains present regardless of how small the grid sum is.
    ck(E>0 and E*aa(h2)>0)
    result={'supporting_assertions':checks,'nodes':55,'independent_node_comparisons':comparisons,
            'source_sha256':source_hash,'producer_result_sha256':hashlib.sha256(producer_path.read_bytes()).hexdigest(),
            'independent_result_sha256':hashlib.sha256(own_path.read_bytes()).hexdigest(),
            'independent_Euler_result_sha256':hashlib.sha256(previous.read_bytes()).hexdigest(),
            'analytic_error_over_H2':E.str(50),'finite_quadrature_residual_over_H2':quadrature.str(50),
            'arithmetic_radius_over_H2':center.rad().str(35),
            'complete_tail_enclosure_over_H2':enclosure.str(50),
            'complete_tail_enclosure':(enclosure*aa(h2)).str(50),
            'fixture_positive':True,'actual_roots_verified':False,'Lean_verified':False,
            'scope':'One chosen symmetric rational fixture; every analytic and directed arithmetic debit retained; no physical root inference.'}
    result['program_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    HERE.joinpath('aggregate_review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    main()
