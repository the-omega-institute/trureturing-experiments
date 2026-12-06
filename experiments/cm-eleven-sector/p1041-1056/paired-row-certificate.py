"""Exact paired-row quartic witness; scientific computation, not Lean acceptance.

The analytic use requires the explicitly stated finite Hermitian eigenvalue argument.
Original per-carrier endpoint pairs are retained verbatim and never overwritten.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,sys

D,P=2**20,2**28
DELTA=F(58443,524288)
TARGET=F(2057305236341,409600000000)
LOSS=F(1435648021,344064000)

def admitted(k,bs,hs,scale=P):
    if k<0 or any(2*k*k<h for h in hs):return False
    return all((2*k*k-h)**2>=2*b*scale*scale for b,h in zip(bs,hs))

def least(bs,hs,upper,scale=P):
    assert len(bs)==len(hs)>0 and min(bs)>=0 and min(hs)>=0
    assert admitted(upper,bs,hs,scale)
    lo,hi=0,upper
    while lo<hi:
        mid=(lo+hi)//2
        if admitted(mid,bs,hs,scale):hi=mid
        else:lo=mid+1
    assert admitted(lo,bs,hs,scale)
    assert lo==0 or not admitted(lo-1,bs,hs,scale)
    return lo

def diagnostics():
    # Exact diagonal Hermitian realization: R=diag(2,0), U=diag(0,2),
    # Q=sqrt(2)I and D=P=1. Paired row square bound is 2; rectangle is 4.
    bs,hs=[8,0],[0,4]
    r=F(3,2)
    ds=[2*r*r-h for h in hs]
    assert all(d>=0 and d*d>=2*b for b,d in zip(bs,ds))
    d=2*r*r-max(hs)
    assert d>=0 and d*d<2*max(bs)
    # Common lambda envelope is 5/2, attained by lambda=1/2.
    lam=F(1,2)
    assert max((h+lam*b)/2 for b,h in zip(bs,hs))+1/(4*lam)==F(5,2)>r*r
    # The convex hull maximizer in B is w=1/4, not either original row.
    w=F(1,4)
    assert w*bs[0]+(1-w)*bs[1]==2
    assert (w*hs[0]+(1-w)*hs[1])/2+1==F(5,2)
    assert least([0],[0],0,1)==0
    assert least([0],[8],2,1)==2
    assert admitted(1,[2],[0],1)  # Equality is retained.
    assert least([0,2],[2,0],2,1)==1
    assert least([2],[2],2,1)==2  # Rectangle loses the pairing.
    assert not admitted(1,[0],[3],1)  # Sign must precede squaring.


def main():
    diagnostics()
    source=Path(sys.argv[1]);dest=Path(sys.argv[2])
    raw=source.read_bytes();data=json.loads(raw)
    assert data['status']=='complete' and not data['unresolved']
    assert not data['refined_weights_computed']
    receipts=[]
    for v in data['receipts']:
        bs,hs=v['fourth_rows'],v['residue_rows']
        assert len(bs)==len(hs)==5632
        assert max(bs)==int(v['twice_rounded_fourth_row_upper'])
        assert max(hs)==int(v['twice_residue_row_upper'])
        old=v['unweighted_quartic_k'];k=least(bs,hs,old)
        ds=[2*k*k-h for h in hs]
        slacks=[d*d-2*b*P*P for b,d in zip(bs,ds)]
        assert min(ds)>=0 and min(slacks)>=0
        failure=[]
        if k:
            for i,(b,h) in enumerate(zip(bs,hs)):
                d=2*(k-1)**2-h
                if d<0 or d*d<2*b*P*P:
                    failure.append(dict(row=i,B=b,H=h,sign=d,quartic_slack=str(d*d-2*b*P*P)))
                    break
            assert failure
        L=F(v['Gamma_lower']);C=F(k,D)+DELTA;matching=L/2-C
        original=F(v['norm_upper']);assert original==F(old,D)+DELTA
        assert matching>=F(v['matching_lower'])>TARGET
        rawtarget=D*(L/2-DELTA-TARGET)
        assert rawtarget>0
        rational_slacks=[(2*rawtarget**2-h)**2-2*b*P*P for b,h in zip(bs,hs)]
        assert all(2*rawtarget**2>=h for h in hs) and min(rational_slacks)>0
        receipts.append(dict(carrier=v['carrier'],original_k=old,paired_k=k,
            root_units_saved=old-k,norm_improvement=str(original-C),
            original_Gamma_lower=v['Gamma_lower'],original_norm_upper=v['norm_upper'],
            paired_norm_upper=str(C),paired_matching=str(matching),paired_floor=str(matching-LOSS),
            minimum_sign=str(min(ds)),minimum_quartic_slack=str(min(slacks)),
            rejected_previous_integer=failure[0] if failure else None,
            complete_paired_rows=len(bs),no_new_native_rows=True))
    m,p=min((F(v['paired_matching']),v['carrier']) for v in receipts)
    oldm,oldp=min((F(v['matching_lower']),v['carrier']) for v in data['receipts'])
    report=dict(status='pass',method='paired complete rows and a finite Hermitian eigenvalue contradiction',
        receipts=receipts,original_minimum_carrier=oldp,original_band_matching=str(oldm),
        original_band_floor=str(oldm-LOSS),paired_minimum_carrier=p,paired_band_matching=str(m),
        paired_band_floor=str(m-LOSS),band_improvement=str(m-oldm),
        total_root_units_saved=sum(v['root_units_saved'] for v in receipts),
        complete_paired_rows=5632*len(receipts),all_original_pairs_preserved=True,
        source_receipts_sha256=hashlib.sha256(raw).hexdigest(),
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        Lean_verified=False,independent_full_replay=False)
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))

if __name__=='__main__':main()
