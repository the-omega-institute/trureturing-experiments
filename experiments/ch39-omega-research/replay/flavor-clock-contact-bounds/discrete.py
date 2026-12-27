from pathlib import Path
from itertools import product
from math import prod
import json
import radau
from radau import model,cache_run,REPLAY,moments,arb,acb,ctx
from flint import arb_series,arb_mat


def sign_root(function,lo,hi,steps=120):
    assert function(lo)<0<function(hi)
    for _ in range(steps):
        mid=(lo+hi)/2
        value=function(mid)
        if value>0: hi=mid
        else:
            assert value<0
            lo=mid
    return lo.union(hi)


def certify(precision,ids):
    ctx.prec,ctx.cap,ctx.threads=precision,3,1
    ev,h0=radau.inputs(precision)
    bc=sign_root(lambda b:ev(b)[0],arb(74000),arb(76000))
    score,cert,interior,_,_=ev(bc)
    assert score.contains(0) and cert>0 and 0<interior<bc
    M,T=moments(2)
    n0,n1,n2=M[::-1]
    invariants,ref,z,sl=radau.exp['shared']['flavor_data']()
    assert 0<z[0]<z[1]<z[2]<1 and min(sl[:2])>0>sl[2]
    ratios=[(h0/acb.zeta_zero(n).imag)**2 for n in ids]
    ratios[0]=arb(1)
    assert ratios[2]*bc < interior < ratios[1]*bc
    def system(b):
        xs=[b*t for t in ratios]
        weights=[]
        for i,x in enumerate(xs):
            y,w=[q for j,q in enumerate(xs) if i!=j]
            # Use the exactly factored denominator for interval derivatives.
            den=b*b*prod(ratios[i]-r for j,r in enumerate(ratios) if j!=i)
            raw=(n2-(y+w)*n1+y*w*n0)/den
            weights.append(raw*(1+x)*(1+4*x))
        gradient=sum(w*radau.exp['gradient'](x,z,sl) for w,x in zip(weights,xs))
        return xs,weights,gradient
    def residue(b):
        return sum(s*(1-l)*(4-l)/prod(1+l*b*r for r in ratios) for l,s in zip(z,sl))
    upper=bc+arb('0.00001')
    while system(upper)[2]<0:
        upper=bc+2*(upper-bc)
    b=sign_root(lambda t:system(t)[2],bc,upper,steps=65)
    whole=bc.union(b)
    assert min(system(whole)[1])>0 and residue(whole)>0
    derivative=system(arb_series([whole,arb(1)],prec=2))[2][1]
    assert derivative>0
    x,w,g=system(b)
    assert g.contains(0) and (sum(w)-1).contains(0)
    assert all((sum(p/(1+j*j*t) for t,p in zip(x,w))-T[j]).contains(0) for j in (1,2))
    phase_interval=arb(0,1)
    assert ref>-1 and ref<1
    for node in x:
        det=1+node*invariants[0]+node**2*invariants[1]+node**3*invariants[2]
        assert det(phase_interval)>0 and det.derivative().derivative()(phase_interval)<0
    direct=arb_mat([[arb(1)]*3]+[[1/(1+j*j*t) for t in x] for j in (1,2)]).solve(arb_mat([[f] for f in T]))
    assert all(a.overlaps(b) for a,b in zip(direct.entries(),w))
    A=h0*b.sqrt()
    diff=h0*(b-bc)/(b.sqrt()+bc.sqrt())
    print('precision',precision,'IDs',ids,'continuous', (h0*bc.sqrt()).str(19),'discrete',A.str(20),
          'increase',diff.str(16))
    print('positive weights',[v.str(16) for v in w],'positive interpolation residue',residue(b).str(14))
    print('held-out third tick',sum(p/(1+9*t) for t,p in zip(x,w)).str(18))
    return [A,diff,*w]


if __name__=='__main__':
    model();radau.exp=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    scan=json.loads(Path('scan.json').read_text())
    hits=list(map(int,scan['hits']))
    ids=(8359,max(n for n in hits if n<=139155821),min(n for n in hits if n>=139155822))
    blocks=sorted(scan['counts'])
    assert all(l[0]+l[1]==r[0] for l,r in zip(blocks,blocks[1:]))
    assert blocks[0][0]<=ids[1] and ids[2]<blocks[-1][0]+blocks[-1][1]
    print('scan count',sum(k[2] for k in blocks),'three-mode',sum(k[3] for k in blocks),'full solves',sum(k[4] for k in blocks))
    a,b=certify(224,ids),certify(320,ids)
    assert all(x.overlaps(y) for x,y in zip(a,b))
