"""Unacquired fixed-frequency left-grid budget for the same source.

An allowance forecast does not acquire a correction or physical child sign.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(150,more=True)
def main():
    ctx.prec=1536;count=0
    inp=read(ROOT/'r519/input.json');old=read(HERE/'refined_source.json')
    spec=importlib.util.spec_from_file_location('r594_prospective_discrepancy',ROOT/'r563/denominator_discrepancy.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    bk=m.budget(Q(A,S),2**424);mu=arb(1)/(6*arb(S)**2)
    er={k:arb(v) for k,v in old['error_components'].items()}
    other=sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
    def left(j):
        t=(-arb(j)/90).exp()
        return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
    prev=left(26300);target=er['source']/2
    assert prev>target;count+=1
    for n in range(1,501):
        cur=left(26300+n)
        assert cur<prev;count+=1
        if cur<target:break
        prev=cur
    else:raise AssertionError('no finite envelope crossing')
    assert prev>target>cur;count+=1
    chosen=left(26400);analytic=other+chosen
    assert chosen<arb('1.522299e-254') and analytic<arb('4.344575e-254');count+=2
    assert other>er['source'] and other<arb('2.822276e-254');count+=2
    d={'scope':'unacquired same-source allowance forecast; no signs, roots or Lean verification',
       'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
       'input_sha256':sha(ROOT/'r519/input.json'),
       'parameters':{'K_bits':424,'B_bits':440,'h':'1/90','right':580},
       'proposed_nodes':{'first':-26400,'last':-26301,'count':100},
       'left_after_100':st(chosen),'complete_analytic_after_100':st(analytic),
       'all_nontarget_debits_retained':True,'nonleft_floor':st(other),
       'minimal_nodes_for_left_below_half_frequency_bound':n,
       'threshold_left':st(target),'minimal_endpoint':26300+n,
       'preceding_left':st(prev),'minimal_left':st(cur),
       'finite_correction_acquired':False,'physical_signs_predicted':False,
       'total_assertions':count}
    (HERE/'prospective_budget.json').write_text(json.dumps(d,indent=2)+'\n')
    print(json.dumps(d,indent=2))
if __name__=='__main__':main()
