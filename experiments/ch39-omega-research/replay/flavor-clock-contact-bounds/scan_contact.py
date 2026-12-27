"""Scan both sides of the Gaussian contact using the published cut-9 test."""
from pathlib import Path
import json,sys
from radau import model
from flint import arb, ctx

def main():
    center=int(sys.argv[1])
    m=model()
    physical=m['physical']
    original=physical['observables']
    hits={}
    def record(n):
        values=original(n)
        _,alpha,curvature=values
        if physical['inside'](alpha,arb('.117'),arb('.119')) and physical['inside'](curvature,arb('.998'),arb('1.002')):
            hits[n]=[alpha.str(18),curvature.str(18)]
        return values
    physical['observables']=record
    gap=m['check_gap_block']
    counts=[]
    left=center
    right=center+1
    stride=512
    while not any(n<=center for n in hits) or not any(n>=center+1 for n in hits):
        for side in ['left','right']:
            if side=='left':
                if any(n<=center for n in hits):continue
                start=left-stride+1; left=start-1
            else:
                if any(n>=center+1 for n in hits):continue
                start=right;right+=stride
            old=len(hits)
            values=gap((start,stride))
            assert values[3]==len(hits)-old
            counts.append([start,stride,*values])
            Path(f'scan-{center}.json').write_text(json.dumps(dict(counts=counts,hits=hits),indent=2))
            print(start,values,sorted(hits),flush=True)
    lower=max(n for n in hits if n<=center)
    upper=min(n for n in hits if n>=center+1)
    print('adjacent accepted nodes',lower,upper,flush=True)
if __name__=='__main__':main()
