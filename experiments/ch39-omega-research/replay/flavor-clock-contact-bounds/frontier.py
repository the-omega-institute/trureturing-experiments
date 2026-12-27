from pathlib import Path
import json
from itertools import combinations
import lobatto as l
from lobatto import model,cache_run,REPLAY,arb,acb,ctx,moments,prod
from discrete import sign_root
from flint import arb_series,arb_mat


def certify(prec,ids):
    ctx.prec,ctx.cap,ctx.threads=prec,3,1
    M,T=moments(3); N=M[::-1];n0,n1,n2,n3=N
    invariants,ref,poles,slopes=l.ex['shared']['flavor_data']()
    assert invariants[0].degree()<=1 and invariants[1].derivative().derivative()(arb(0,1))<0
    assert 0<poles[0]<poles[1]<poles[2]<1 and min(slopes[:2])>0>slopes[2]
    bc=sign_root(lambda b:l.evaluate(b,N,poles,slopes)[0],arb(220000),arb(230000))
    g,c,a,wc=l.evaluate(bc,N,poles,slopes)
    assert g.contains(0) and c>0 and 0<a<bc and min(wc)>0
    small=acb.zeta_zero(8359).imag
    ratios=[arb(1),*[(small/acb.zeta_zero(n).imag)**2 for n in ids[1:]]]
    assert ratios[2]*bc<a<ratios[1]*bc
    def system(b,r):
        rs=[*ratios,r]
        weights=[]
        for i,v in enumerate(rs):
            other=[t for j,t in enumerate(rs) if j!=i]
            pairs=sum(a*d for a,d in combinations(other,2))
            num=n3-b*sum(other)*n2+b*b*pairs*n1-b**3*prod(other)*n0
            den=b**3*prod(v-t for t in other)
            weights.append(num/den*prod(1+b*v*k*k for k in (1,2,3)))
        gradient=sum(w*l.ex['gradient'](b*v,poles,slopes) for w,v in zip(weights,rs))
        return weights,gradient
    def residue(b,r):
        return sum(s*prod(k*k-z for k in (1,2,3))/prod(1+b*z*u for u in [*ratios,r]) for z,s in zip(poles,slopes))
    def root(r):
        left=bc
        upper=bc+arb('0.00001')
        while system(upper,r)[1]<0:
            upper=bc+2*(upper-bc)
        assert system(left,r)[1]<0<system(upper,r)[1]
        low,high=left.mid(),upper.mid()
        assert system(low,r)[1]<0<system(high,r)[1]
        for _ in range(95):
            mid=(low+high)/2
            value=system(mid,r)[1]
            if value>0: high=mid
            elif value<0: low=mid
            else: break
        right=low.union(high)
        assert right.rad()<arb("1e-17")
        window=left.union(right)
        assert min(system(window,r)[0])>0 and residue(window,r)>0
        assert system(arb_series([window,1],prec=2),r)[1][1]>0
        weights,grad=system(right,r)
        assert grad.contains(0) and (sum(weights)-1).contains(0)
        x=[v*right for v in [*ratios,r]]
        for j in (1,2,3):
            assert (sum(w/(1+j*j*v) for v,w in zip(x,weights))-T[j]).contains(0)
        for node in x:
            if node.is_zero(): continue
            f=1+node*invariants[0]+node**2*invariants[1]+node**3*invariants[2]
            assert f(arb(0,1))>0 and f.derivative().derivative()(arb(0,1))<0
        return right,weights
    b,w=root(arb(0)); A=small*b.sqrt()
    db=system(arb_series([b,1],prec=2),arb(0))[1][1]
    dr=system(b,arb_series([0,1],prec=2))[1][1]
    assert dr<0<db
    coeff=-(small**3/(2*b.sqrt()))*dr/db
    print('precision',prec,'sites',ids,'continuous',(small*bc.sqrt()).str(19),'discrete infimum',A.str(20),
          'increase',(small*(b-bc)/(b.sqrt()+bc.sqrt())).str(16))
    print('endpoint weights, infinite last',[v.str(16) for v in w],'cap coefficient',coeff.str(17))
    print('held-out fourth',sum(wi/(1+16*b*v) for wi,v in zip(w,[*ratios,arb(0)])).str(18))
    return [A,*w,coeff],root,small


if __name__=='__main__':
    model();l.ex=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    scan=json.loads(Path('scan.json').read_text());hits=list(map(int,scan['hits']))
    ids=(8359,max(n for n in hits if n<=156895051),min(n for n in hits if n>=156895052))
    blocks=sorted(scan['counts'])
    assert all(a[0]+a[1]==b[0] for a,b in zip(blocks,blocks[1:]))
    assert blocks[0][0]<=ids[1] and blocks[-1][0]+blocks[-1][1]>ids[2]
    print('examined',sum(x[2] for x in blocks),'three-mode',sum(x[3] for x in blocks),'full solves',sum(x[4] for x in blocks))
    a,_,_=certify(224,ids); b,_,_=certify(320,ids)
    assert all(x.overlaps(y) for x,y in zip(a,b))
