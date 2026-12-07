"""Exact positive affine-weight cone from two complete retained actions.

Scientific postprocessing only. No new native matrix action, floating point,
Lean verification or full positive-weight optimization is claimed.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,sys
D,P=2**20,2**28
DELTA=F(58443,524288);LOSS=F(1435648021,344064000)

def interval(ws,bs,cs,hs,r,scale=P):
    assert len(ws)==len(bs)==len(cs)==len(hs)>0
    assert min(ws)>0 and min(bs)>=0 and min(cs)>=0 and min(hs)>=0 and scale>0 and r>=0
    m,M=min(ws),max(ws)
    ds=[2*r*r-h for h in hs]
    if min(ds)<0:return dict(admitted=False,reason='sign',row=ds.index(min(ds)))
    if m==M:
        assert all(c==m*b for b,c in zip(bs,cs))
        failed=next((i for i,(d,b) in enumerate(zip(ds,bs)) if d*d<2*scale*scale*b),None)
        return dict(admitted=failed is None,reason='constant weights',row=failed,ratio=F(1) if failed is None else None)
    lo,hi=F(0),None;lo_i=hi_i=None;lower_coefficients=upper_coefficients=None
    for i,(w,b,c,d) in enumerate(zip(ws,bs,cs,ds)):
        assert m*b<=c<=M*b
        A=d*d*(w-m)-2*scale*scale*(c-m*b)
        B=d*d*(M-w)-2*scale*scale*(M*b-c)
        if A==0:
            if B<0:return dict(admitted=False,reason='zero coefficient',row=i,A=str(A),B=str(B))
        elif A>0:
            if B<0 and (lo_i is None or -B*lo.denominator>lo.numerator*A):
                lo,lo_i=F(-B,A),i;lower_coefficients=(A,B)
        else:
            # A<0 gives s <= B/(-A). A positive s cannot satisfy B<=0.
            if B<=0:return dict(admitted=False,reason='nonpositive upper',row=i,A=str(A),B=str(B))
            if hi is None or B*hi.denominator<hi.numerator*(-A):hi,hi_i=F(B,-A),i;upper_coefficients=(A,B)
        if hi is not None and lo>hi:
            Al,Bl=lower_coefficients;Au,Bu=upper_coefficients
            eliminated=(-Au)*Bl+Al*Bu
            assert Al>0 and Au<0 and eliminated<0
            return dict(admitted=False,reason='separated bounds',lower=str(lo),upper=str(hi),lower_row=lo_i,upper_row=hi_i,
                        lower_coefficients=list(map(str,[Al,Bl])),upper_coefficients=list(map(str,[Au,Bu])),negative_elimination=str(eliminated))
    if lo>0:s=lo
    elif hi is None:s=F(1)
    else:s=hi/2
    assert s>0 and (hi is None or s<=hi)
    return dict(admitted=True,reason='positive affine witness',ratio=s,lower=str(lo),upper=str(hi) if hi is not None else None,lower_row=lo_i,upper_row=hi_i)

def least(ws,bs,cs,hs,upper,scale=P):
    assert interval(ws,bs,cs,hs,upper,scale)['admitted']
    lo,hi=0,upper
    while lo<hi:
        mid=(lo+hi)//2
        if interval(ws,bs,cs,hs,mid,scale)['admitted']:hi=mid
        else:lo=mid+1
    accepted=interval(ws,bs,cs,hs,lo,scale)
    assert accepted['admitted']
    previous=interval(ws,bs,cs,hs,lo-1,scale) if lo else None
    assert previous is None or not previous['admitted']
    return lo,accepted,previous

def witness(ws,bs,cs,hs,r,s,scale=P):
    m,M=min(ws),max(ws)
    if m==M:weights=[1]*len(ws);action=list(bs)
    else:
        a,b=s.numerator,s.denominator
        weights=[a*(w-m)+b*(M-w) for w in ws]
        action=[a*(c-m*x)+b*(M*x-c) for x,c in zip(bs,cs)]
    assert min(weights)>0 and min(action)>=0
    ds=[2*r*r-h for h in hs]
    residuals=[d*d*w-2*scale*scale*c for d,w,c in zip(ds,weights,action)]
    assert min(ds)>=0 and min(residuals)>=0
    return dict(weights=weights,action=action,minimum_sign=str(min(ds)),minimum_integer_residual=str(min(residuals)),maximum_weight_bits=max(w.bit_length() for w in weights),maximum_action_bits=max(c.bit_length() for c in action))

def main():
    source,primal,dest=map(Path,sys.argv[1:]);raw=source.read_bytes();data=json.loads(raw);paired=json.loads(primal.read_bytes())
    assert data['status']=='complete' and not data['unresolved'] and paired['status']=='pass'
    assert paired['source_receipts_sha256']==hashlib.sha256(raw).hexdigest()
    assert len(data['receipts'])==len(paired['receipts'])>0
    receipts=[]
    for v,p in zip(data['receipts'],paired['receipts']):
        assert v['carrier']==p['carrier']
        ws,bs,hs=v['weights'],v['fourth_rows'],v['residue_rows'];cs=list(map(int,v['weighted_row_numerators']))
        assert sum(cs)==sum(w*b for w,b in zip(ws,bs))
        m,M=min(ws),max(ws)
        assert all(m*b<=c<=M*b for b,c in zip(bs,cs))
        k,accepted,previous=least(ws,bs,cs,hs,p['selected_k']);s=accepted.pop('ratio')
        wit=witness(ws,bs,cs,hs,k,s)
        # Two old witnesses are contained in the positive affine cone.
        assert k<=p['selected_k']<=min(p['unit_paired_k'],p['weighted_paired_k'])
        floor=F(v['Gamma_lower'])/2-DELTA-F(k,D)-LOSS
        assert floor>=F(p['floor'])
        # Store the small exact rational ratio and extremal suppliers; the
        # complete integer witness is reproducible without matrix multiplication.
        receipts.append(dict(carrier=v['carrier'],affine_k=k,previous_selected_k=p['selected_k'],
            ratio=str(s),minimum_v=min(ws),maximum_v=max(ws),accepted_interval=accepted,
            rejected_previous_integer=previous,norm_upper=str(F(k,D)+DELTA),floor=str(floor),
            improvement=str(F(p['selected_k']-k,D)),complete_rows=len(ws),
            **{a:b for a,b in wit.items() if a not in ['weights','action']}))
    floor,p=min((F(v['floor']),v['carrier']) for v in receipts)
    report=dict(status='pass',receipts=receipts,band_floor=str(floor),minimum_carrier=p,
                previous_band_floor=paired['band_floor'],band_improvement=str(floor-F(paired['band_floor'])),
                strictly_improved_carriers=sum(v['affine_k']<v['previous_selected_k'] for v in receipts),
                complete_rows=sum(v['complete_rows'] for v in receipts),
                source_receipts_sha256=hashlib.sha256(raw).hexdigest(),source_primal_sha256=hashlib.sha256(primal.read_bytes()).hexdigest(),
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                full_positive_affine_cone=True,global_all_weight_optimization=False,
                arbitrary_precision_postprocessing=True,no_new_matrix_action=True,Lean_verified=False)
    dest.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))
if __name__=='__main__':main()
