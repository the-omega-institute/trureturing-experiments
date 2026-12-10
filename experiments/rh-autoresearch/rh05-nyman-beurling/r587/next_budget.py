"""Prospective complete error budgets; no new source values are acquired."""
import hashlib, importlib.util, json, sys
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def main():
    sp=importlib.util.spec_from_file_location('disc',ROOT/'r563/denominator_discrepancy.py')
    m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    d=json.loads((ROOT/'r519/input.json').read_text());x=Q(int(d['A']),int(d['S']))
    ctx.prec=1280;a=abs(arb(int(d['a_num']))/int(d['a_den']))
    glob=m.budget(x,x.denominator-1);mu=arb(1)/(6*arb(x.denominator)**2);rows=[]
    old=json.loads((ROOT/'r573/incremental_source.json').read_text())
    other=sum((arb(v).upper() for k,v in old['error_components'].items() if k not in ('source','left')),arb(0))
    reverse=arb(json.loads((ROOT/'r586/precise_grid.json').read_text())['omitted_grid_difference_radius'])
    for kb,lb in [(400,25000),(408,25400),(416,26200),(424,26900)]:
        K=2**kb;B=2**(kb+16);b=m.budget(x,B);k=m.budget(x,K)
        source=mu/K+m.ball(b['C2'])/(K+1)**2+m.ball(glob['C2'])/(B+1)**2
        source+=a/3*(m.ball(b['C3'])/(K+1)**3+m.ball(glob['C3'])/(B+1)**3)
        t=(-arb(lb)/90).exp()
        left=mu*t/2+m.ball(k['C2'])*t*t/(2*arb(1).exp())+a*m.ball(k['C3'])*t**3/18
        rows.append({'K_bits':kb,'B_bits':kb+16,'left_index':lb,
            'source_bound':source.str(80,more=True),'left_bound':left.str(80,more=True),
            'all_five_analytic_plus_reverse_bound':(source+left+other+reverse).str(80,more=True),
            'new_finite_arithmetic_and_cutoff_conversion_not_acquired':True})
    out={'scope':'prospective bounds only; new finite nodes/cutoff differences NOT acquired',
        'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'same_input_sha256':hashlib.sha256((ROOT/'r519/input.json').read_bytes()).hexdigest(),
        'rows':rows}
    (HERE/'next_budget.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
