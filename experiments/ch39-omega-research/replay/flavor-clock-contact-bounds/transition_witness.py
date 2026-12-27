"""Check the retained up-transition probability with three exact ticks and stationarity."""
import frontier as f
from flint import arb_mat
from itertools import combinations
from math import prod
from transition_boxes import box

def certify(prec):
    physical=f.l.ex['physical']
    flavor=physical['joint']['flavor']
    ids=(8359,156893069,156913685,295873368963,295873014395)
    prior,_,h0=f.certify(prec,ids[:3])
    scale,*masses,hard_cap=prior
    f.ctx.prec=144
    heights=[f.acb.zeta_zero(i).imag for i in ids]
    f.ctx.prec=prec
    reader=flavor['reference_readout']()
    probs=[reader(flavor['singlet_at'](flavor['geom']['phases'](h))[0])[2]**2 for h in heights]
    target=reader(flavor['singlet'](11661)[0])[2]**2
    tail=(target-sum(w*u for w,u in zip(masses[:3],probs[:3])))/masses[3]
    lower,upper=(box(n,prec,f.arb(2)**-46) for n in (2529893,25215595))
    assert lower<tail<upper
    moment,times=f.moments(3)
    moment=moment[::-1]
    inv,ref,lam,sl=f.l.ex['shared']['flavor_data']()
    rhs=arb_mat([[v] for v in [*times,target]])
    ratios=[f.arb(1),*[(heights[0]/h)**2 for h in heights[1:]]]
    basis=[]
    fifth=[]
    for i,r in enumerate(ratios[:4]):
        other=[v for j,v in enumerate(ratios[:4]) if j!=i]
        den=prod(r-v for v in other)
        basis.append([(-1)**(3-j)*sum(prod(part) for part in combinations(other,3-j))/den for j in range(4)])
        fifth.append(prod(ratios[-1]-v for v in other)/den)
    def evaluate(A):
        b=(A/heights[0])**2
        xs=[b*r for r in ratios]
        D=[prod(1+j*j*x for j in (1,2,3)) for x in xs]
        v=[D[i]*sum(q*moment[j]/b**j for j,q in enumerate(row)) for i,row in enumerate(basis)]
        k=[d*t/D[-1] for d,t in zip(D[:4],fifth)]
        extra=(target-sum(w*u for w,u in zip(v,probs)))/(probs[-1]-sum(w*u for w,u in zip(k,probs)))
        w=arb_mat([[weight-extra*factor] for weight,factor in zip(v,k)]+[[extra]])
        mat=arb_mat([[f.arb(1)]*5]+[[1/(1+j*j*x) for x in xs] for j in (1,2,3)]+[probs])
        grad=sum(wi*f.l.ex['gradient'](x,lam,sl) for wi,x in zip(w.entries(),xs))
        return grad,w,mat,xs
    lo=scale.mid();hi=lo+20
    assert evaluate(lo)[0]<0<evaluate(hi)[0]
    for _ in range(70):
        mid=(lo+hi)/2
        value=evaluate(mid)[0]
        if value>0: hi=mid
        elif value<0: lo=mid
        else: break
    A=lo.union(hi)
    grad,w,mat,xs=evaluate(A)
    print('root width, weights and stationary residual', A.rad().str(8),[v.str(10) for v in w.entries()],grad.str(8))
    assert A.rad()<f.arb('1e-10') and min(w.entries())>0 and grad.contains(0)
    assert all(v.contains(0) for v in (mat*w-rhs).entries())
    for x in xs:
        det=1+x*inv[0]+x**2*inv[1]+x**3*inv[2]
        assert det(f.arb(0,1))>0 and det.derivative().derivative()(f.arb(0,1))<0
    print('required escaping mean up probability',tail.str(17),'target',target.str(16),'actual five-site scale',A.str(21),'above infimum',(A-scale).str(13))
    print('actual indices',ids,'physical masses',[p.str(14) for p in w.entries()])
    return [A,tail,*w.entries()]

if __name__=='__main__':
    f.model(); f.l.ex=f.cache_run(f.REPLAY/'ch39-physical-shared-scale.py')
    a,b=certify(256),certify(320)
    assert all(x.overlaps(y) for x,y in zip(a,b))
