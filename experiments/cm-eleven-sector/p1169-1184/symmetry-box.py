"""Exact one-coordinate maxima for a feasible nonnegative box with two moments.

This is a relaxation of symmetric matrix realizability. Prefix sums and exact
unimodal ratio searches use no third matrix action and no floating arithmetic.
"""
from fractions import Fraction as F
from bisect import bisect_left
from pathlib import Path
import hashlib,importlib.util,json,sys,time
spec=importlib.util.spec_from_file_location('symmetry',Path(__file__).with_name('symmetry-moment.py'))
sym=importlib.util.module_from_spec(spec);spec.loader.exec_module(sym)


def upper_box(v,h,mass,moment):
    assert len(v)==len(h)>0 and min(h)>=0 and mass>=0
    group={}
    for vi,hi in zip(v,h):group[vi]=group.get(vi,0)+hi
    support=sorted(group);H=[group[x] for x in support]
    assert mass<=sum(H)
    def greedy(order):
        left=mass;total=0
        for k in order:
            taken=min(left,H[k]);total+=support[k]*taken;left-=taken
        assert left==0
        return total
    assert greedy(range(len(support)))<=moment<=greedy(reversed(range(len(support))))
    total_h=sum(H);total_vh=sum(x*y for x,y in zip(support,H))
    left_h=left_vh=0;lower=[];upper=[]
    for x,hi in zip(support,H):
        lower.append(moment-x*mass+x*left_h-left_vh)
        right_h=total_h-left_h-hi;right_vh=total_vh-left_vh-x*hi
        upper.append(x*mass-moment+right_vh-x*right_h)
        left_h+=hi;left_vh+=x*hi
    assert min(lower+upper)>=0
    comparisons=0
    def ratio_min(start,stop,nums,target,left):
        nonlocal comparisons
        if start==stop:return None
        lo,hi=start,stop-1
        while lo<hi:
            mid=(lo+hi)//2
            d0=target-support[mid] if left else support[mid]-target
            d1=target-support[mid+1] if left else support[mid+1]-target
            comparisons+=1
            if nums[mid]*d1<=nums[mid+1]*d0:hi=mid
            else:lo=mid+1
        den=target-support[lo] if left else support[lo]-target
        return F(nums[lo],den)
    out=[]
    for vi,hi in zip(v,h):
        at=bisect_left(support,vi);assert support[at]==vi
        bounds=[F(hi),F(mass)]
        a=ratio_min(0,at,lower,vi,True)
        b=ratio_min(at+1,len(support),upper,vi,False)
        if a is not None:bounds.append(a)
        if b is not None:bounds.append(b)
        out.append(min(bounds))
    return out,dict(distinct_support=len(support),ratio_comparisons=comparisons,
                    minimum_moment=str(greedy(range(len(support)))),
                    maximum_moment=str(greedy(reversed(range(len(support))))))


def main():
    native,dest=map(Path,sys.argv[1:]);raw=native.read_bytes();data=json.loads(raw)
    assert data['status']=='complete' and not data['unresolved']
    start=time.monotonic();receipts=[]
    for block in data['receipts']:
        v,b,c,t,h,simple,mass,moment=sym.prepare(block)
        exact,info=upper_box(v,h,mass,moment)
        assert all(0<=x<=y<=z for x,y,z in zip(exact,simple,h))
        receipt=dict(carrier=block['carrier'],rows=len(v),
          tightened_against_rowwise=sum(x<y for x,y in zip(exact,h)),
          tightened_against_simple=sum(x<y for x,y in zip(exact,simple)),
          bound_sha256=hashlib.sha256(json.dumps(list(map(str,exact))).encode()).hexdigest(),
          **info)
        receipts.append(receipt);print(json.dumps(receipt),flush=True)
    report=dict(status='pass',receipts=receipts,rows=sum(x['rows'] for x in receipts),
      tightened_against_rowwise=sum(x['tightened_against_rowwise'] for x in receipts),
      tightened_against_simple=sum(x['tightened_against_simple'] for x in receipts),
      source_sha256=hashlib.sha256(raw).hexdigest(),
      implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      simple_implementation_sha256=hashlib.sha256(Path(__file__).with_name('symmetry-moment.py').read_bytes()).hexdigest(),
      seconds=time.monotonic()-start,new_native_actions=0,
      exact_for_box_moment_relaxation=True,symmetric_realizability=False,
      native_radius_optimization=False,Lean_verified=False)
    dest.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='receipts'},indent=2))
if __name__=='__main__':main()
