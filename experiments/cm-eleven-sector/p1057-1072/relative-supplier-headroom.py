"""Exact dimensionless headroom for the unchanged fixed-target paired-row gate.

This is scientific postprocessing of complete native rows. It computes no new
matrix and asserts no physical error supplier, Lean acceptance or native replay.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,sys

B=Path(__file__).parent
P,D=2**28,2**20
DELTA=F(58443,524288)
TARGET=F(2057305236341,409600000000)
DEN=2**32

def first_failure(u,v,blocks):
    """Admit s=u/v using positive-denominator-cleared original guards."""
    assert u>0 and v>0
    for p,n,d,rows in blocks:
        d2=d*d
        twice_n2_v=2*n*n*v
        rhs_unit=2*P*P*u*v*d2*d2
        for i,b,h in rows:
            z=twice_n2_v-h*u*d2
            if z<0 or z*z<rhs_unit*b:
                return dict(carrier=p,row=i,B=b,H=h,
                            sign=str(z),quartic_slack=str(z*z-rhs_unit*b))
    return None

def bracket(blocks):
    assert first_failure(1,1,blocks) is None
    assert any(b or h for _,_,_,rows in blocks for _,b,h in rows)
    lo,hi=DEN,2*DEN
    while first_failure(hi,DEN,blocks) is None:
        lo,hi=hi,2*hi
    while hi-lo>1:
        mid=(lo+hi)//2
        if first_failure(mid,DEN,blocks) is None:lo=mid
        else:hi=mid
    assert first_failure(lo,DEN,blocks) is None
    failure=first_failure(hi,DEN,blocks)
    assert failure is not None and hi-lo==1
    return dict(admitted_factor=str(F(lo,DEN)),rejected_factor=str(F(hi,DEN)),
                admitted_relative_inflation=str(F(lo,DEN)-1),
                rejected_relative_inflation=str(F(hi,DEN)-1),
                bracket_width=str(F(1,DEN)),first_rejected_row=failure)

def independently_check(report,blocks):
    """Replay the two boundary factors directly as rational inequalities."""
    count=0
    for key,want in [('admitted_factor',True),('rejected_factor',False)]:
        s=F(report[key]);valid=True
        for p,n,d,rows in blocks:
            r=F(n,d)
            for i,b,h in rows:
                z=2*r*r-s*h
                ok=z>=0 and z*z>=2*P*P*s*b
                count+=1
                if not ok:valid=False
        assert valid is want,(key,want)
    return count

def main():
    source=B/'r276-fourth-certificates.json'
    raw=source.read_bytes();data=json.loads(raw)
    assert data['status']=='complete' and not data['unresolved']
    assert data['carriers']==list(range(1057,1073))
    paired=[];rect=[]
    for item in data['receipts']:
        r=D*(F(item['Gamma_lower'])/2-DELTA-TARGET)
        assert r>0
        bs,hs=item['fourth_rows'],item['residue_rows']
        assert len(bs)==len(hs)==5632
        assert min(bs)>=0 and min(hs)>=0
        rows=list(zip(range(5632),bs,hs))
        paired.append((item['carrier'],r.numerator,r.denominator,rows))
        rect.append((item['carrier'],r.numerator,r.denominator,
                     [(-1,max(bs),max(hs))]))
    a,c=bracket(paired),bracket(rect)
    checks=independently_check(a,paired)+independently_check(c,rect)
    # Admissible-set inclusion is exact. Both baseline gates passed above.
    assert F(a['admitted_factor'])>=F(c['admitted_factor'])
    assert first_failure(F(c['admitted_factor']).numerator,
                         F(c['admitted_factor']).denominator,paired) is None
    improvement=F(a['admitted_factor'])-F(c['rejected_factor'])
    report=dict(status='pass',round=276,
                scope='simultaneous relative inflation B_i -> s*B_i, H_i -> s*H_i',
                target=str(TARGET),paired=a,rectangle=c,
                paired_improvement_lower=str(improvement),
                strict_factor_improvement_certified=improvement>0,
                complete_paired_rows=16*5632,boundary_rational_checks=checks,
                source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                no_new_native_rows=True,physical_error_supplier_claimed=False,
                Lean_verified=False,independent_full_replay=False)
    (B/'relative-supplier-headroom.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
