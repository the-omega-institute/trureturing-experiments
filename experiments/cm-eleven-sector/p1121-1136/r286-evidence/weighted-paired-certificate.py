"""Root-free positive-weight paired certificate. Scientific postprocessing only.

The Hermitian argument and its frozen weighted-row dependency are stated in
notes-r286.md. No scalar test proves production of the native suppliers.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,sys
D,P=2**20,2**28
DELTA=F(58443,524288);TARGET=F(2057305236341,409600000000)
LOSS=F(1435648021,344064000)
def admitted(r,numerators,weights,hs,scale=P):
    assert len(numerators)==len(weights)==len(hs)>0
    assert min(numerators)>=0 and min(weights)>0 and min(hs)>=0 and scale>0
    if r<0:return False
    return all((d:=2*r*r-h)>=0 and d*d*w>=2*scale*scale*a
               for a,w,h in zip(numerators,weights,hs))
def least(ns,ws,hs,upper,scale=P):
    assert admitted(upper,ns,ws,hs,scale)
    lo,hi=0,upper
    while lo<hi:
        mid=(lo+hi)//2
        if admitted(mid,ns,ws,hs,scale):hi=mid
        else:lo=mid+1
    assert admitted(lo,ns,ws,hs,scale)
    assert lo==0 or not admitted(lo-1,ns,ws,hs,scale)
    return lo

def main():
    source=Path(sys.argv[1]);dest=Path(sys.argv[2]);raw=source.read_bytes();data=json.loads(raw)
    assert data['status']=='complete' and not data['unresolved'] and data['refined_weights_computed']
    rows=[]
    for v in data['receipts']:
        ns=list(map(int,v['weighted_row_numerators']));ws=v['weights'];hs=v['residue_rows'];bs=v['fourth_rows']
        assert len(ns)==len(ws)==len(hs)==len(bs)==5632
        original=v['unweighted_quartic_k']
        unit=least(bs,[1]*len(bs),hs,original)
        # A common safe upper root for the positive-weight witness, even if it is worse.
        upper=original
        while not admitted(upper,ns,ws,hs):upper*=2
        weighted=least(ns,ws,hs,upper)
        selected=min(unit,weighted)
        chosen_ns,chosen_ws=(ns,ws) if weighted<=unit else (bs,[1]*len(bs))
        signs=[2*selected*selected-h for h in hs]
        slacks=[d*d*w-2*P*P*a for d,w,a in zip(signs,chosen_ws,chosen_ns)]
        assert min(signs)>=0 and min(slacks)>=0
        failed=None
        if selected:
            for i,(a,w,h) in enumerate(zip(chosen_ns,chosen_ws,hs)):
                d=2*(selected-1)**2-h
                if d<0 or d*d*w<2*P*P*a:
                    failed=dict(row=i,sign=str(d),slack=str(d*d*w-2*P*P*a));break
            assert failed is not None
        L=F(v['Gamma_lower']);C=F(selected,D)+DELTA;matching=L/2-C
        assert matching>=L/2-(F(unit,D)+DELTA)>=F(v['matching_lower'])>TARGET
        rows.append(dict(carrier=v['carrier'],original_k=original,unit_paired_k=unit,
                         weighted_paired_k=weighted,selected_k=selected,
                         selected_weights='diagonal' if weighted<=unit else 'unit',
                         min_sign=str(min(signs)),min_integer_slack=str(min(slacks)),
                         previous_selected_witness_rejected=failed,
                         Gamma_lower=str(L),original_norm_upper=v['norm_upper'],
                         weighted_paired_norm_upper=str(C),matching=str(matching),floor=str(matching-LOSS),
                         improvement_over_unit=str(F(unit-selected,D)),
                         complete_rows=len(hs)))
    m,p=min((F(v['matching']),v['carrier']) for v in rows)
    um,up=min((F(v['Gamma_lower'])/2-F(v['unit_paired_k'],D)-DELTA,v['carrier']) for v in rows)
    om,op=min((F(v['matching_lower']),v['carrier']) for v in data['receipts'])
    report=dict(status='pass',receipts=rows,minimum_carrier=p,band_matching=str(m),band_floor=str(m-LOSS),
                unit_paired_minimum_carrier=up,unit_paired_band_floor=str(um-LOSS),
                original_minimum_carrier=op,original_band_floor=str(om-LOSS),
                improvement_over_unit_band=str(m-um),improvement_over_original_band=str(m-om),
                weighted_witness_strict_improvements=sum(v['weighted_paired_k']<v['unit_paired_k'] for v in rows),
                complete_rows=5632*len(rows),source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                Lean_verified=False,independent_full_native_replay=False,no_additional_full_matrix_product=True,extra_diagonal_product_pass=True)
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))
if __name__=='__main__':main()
