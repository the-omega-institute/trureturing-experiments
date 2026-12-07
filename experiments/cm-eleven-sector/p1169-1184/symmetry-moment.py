"""Symmetry returns two moments of a nonnegative third action.

Only a sufficient supplier is tightened, using exact rational arithmetic.
Symmetry is a mathematical input established by the original Hermitian producer;
scalar consistency checks below do not independently establish it.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys,time
import importlib.util
spec=importlib.util.spec_from_file_location('tent',Path(__file__).with_name('concave-tent.py'))
tent=importlib.util.module_from_spec(spec);spec.loader.exec_module(tent)

def upper(v,b,c,t,h):
    assert len(v)==len(b)==len(c)==len(t)==len(h)>0
    assert min(v)>0 and min(b)>=0 and min(c)>=0 and min(t)>=0 and min(h)>=0
    m,q=min(v),max(v)
    mass=sum(x*y for x,y in zip(b,t))
    moment=sum(x*y for x,y in zip(c,t))
    assert m*mass<=moment<=q*mass
    values=[]
    for vi,hi in zip(v,h):
        bounds=[F(hi),F(mass)]
        if vi>m:bounds.append(F(moment-m*mass,vi-m))
        if vi<q:bounds.append(F(q*mass-moment,q-vi))
        values.append(min(bounds))
    return values,mass,moment

def prepare(block):
    v=block['weights'];b=block['fourth_rows'];c=list(map(int,block['weighted_row_numerators']))
    assert sum(c)==sum(x*y for x,y in zip(v,b))
    m,q=min(v),max(v);assert 0<m<q
    t=[2*min(x-m,q-x) for x in v]
    h=[2*min(y-m*x,q*x-y) for x,y in zip(b,c)]
    u,mass,moment=upper(v,b,c,t,h)
    return v,b,c,t,h,u,mass,moment

def rows(block,radius,prepared):
    v,b,c,t,h,u,mass,moment=prepared;m,q=min(v),max(v)
    for vi,bi,ci,ti,ui,hi in zip(v,b,c,t,u,block['residue_rows']):
        d=2*radius*radius-hi
        if d<0:
            yield (-1,-1,-1);return
        A=d*d*(vi-m)-2*tent.P*tent.P*(ci-m*bi)
        B=d*d*(q-vi)-2*tent.P*tent.P*(q*bi-ci)
        C=d*d*ti-2*tent.P*tent.P*ui
        yield A*ui.denominator,B*ui.denominator,int(C*ui.denominator)

def audit(block,radius,answer,prepared):
    a,beta,g=map(F,answer['weights']);v,b,c,t,h,u,mass,moment=prepared
    m,q=min(v),max(v);slacks=[]
    for vi,bi,ci,ti,ui,hi in zip(v,b,c,t,u,block['residue_rows']):
        w=a*(vi-m)+beta*(q-vi)+g*ti
        supplied=a*(ci-m*bi)+beta*(q*bi-ci)+g*ui
        d=2*radius*radius-hi
        slack=d*d*w-2*tent.P*tent.P*supplied
        assert w>0 and supplied>=0 and d>=0 and slack>=0
        slacks.append(slack)
    return dict(rows=len(v),minimum_rational_slack=str(min(slacks)))

def main():
    native,prior,dest=map(Path,sys.argv[1:]);source=json.loads(native.read_text());old=json.loads(prior.read_text())
    assert source['status']=='complete' and not source['unresolved'] and old['status']=='pass'
    assert len(source['receipts'])==len(old['receipts'])>0
    start=time.monotonic();receipts=[]
    for block,previous in zip(source['receipts'],old['receipts']):
        assert block['carrier']==previous['carrier']
        prepared=prepare(block);v,b,c,t,h,u,mass,moment=prepared
        tightened=sum(x<y for x,y in zip(u,h));hi=previous['tent_supplier_k']
        if tightened:
            answer=tent.feasible(rows(block,hi,prepared));assert answer['admitted']
            lo=0
            assert not tent.feasible(rows(block,lo,prepared))['admitted']
            while hi-lo>1:
                mid=(lo+hi)//2;candidate=tent.feasible(rows(block,mid,prepared))
                if candidate['admitted']:hi,answer=mid,candidate
                else:lo=mid
            preceding=tent.feasible(rows(block,hi-1,prepared));assert not preceding['admitted']
        else:
            answer=previous['accepted'];preceding=previous['preceding']
            assert not preceding['admitted']
        checked=audit(block,hi,answer,prepared)
        floor=F(block['Gamma_lower'])/2-tent.DELTA-F(hi,tent.D)-tent.LOSS
        result=dict(carrier=block['carrier'],symmetry_supplier_k=hi,old_tent_supplier_k=previous['tent_supplier_k'],
          integer_gain=previous['tent_supplier_k']-hi,tightened_rows=tightened,rows=len(v),
          mass=str(mass),moment=str(moment),maximum_bound_denominator_bits=max(x.denominator.bit_length() for x in u),
          floor=str(floor),accepted=answer,preceding=preceding,direct_witness_audit=checked,
          reused_unchanged_supplier_result=not bool(tightened))
        receipts.append(result)
        print(json.dumps({k:result[k] for k in ['carrier','symmetry_supplier_k','integer_gain','tightened_rows']}),flush=True)
    minimum,carrier=min((F(x['floor']),x['carrier']) for x in receipts)
    report=dict(status='pass',receipts=receipts,band_floor=str(minimum),minimum_carrier=carrier,
      source_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),previous_sha256=hashlib.sha256(prior.read_bytes()).hexdigest(),
      implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-start,
      rows=sum(x['rows'] for x in receipts),tightened_rows=sum(x['tightened_rows'] for x in receipts),new_matrix_actions=0,
      sufficient_supplier_only=True,unrestricted_weight_optimization=False,Lean_verified=False)
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))
if __name__=='__main__':main()
