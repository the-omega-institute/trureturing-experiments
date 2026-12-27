"""Certify the mixed four-clock/CKM extremum for two actual adjacent zero pairs."""
from pathlib import Path
from itertools import combinations, product
from math import prod
import json
import continuous as c
from continuous import moments,arb,acb,arb_mat,ctx,sign_root,cache_run,model,REPLAY
from flint import arb_poly


def elementary(values,j):
    return sum(prod(block) for block in combinations(values,j))


def certify(prec,ids,additional_check=None):
    ctx.prec,ctx.cap,ctx.threads=prec,3,1
    N,T=moments(4);N=N[::-1]
    inv,ref,poles,sl=c.ex['shared']['flavor_data']()
    assert inv[0].degree()<=1 and -1<ref<1 and 0<poles[0]<poles[1]<poles[2]<1 and min(sl[:2])>0>sl[2]
    h0=acb.zeta_zero(8359).imag
    lo,hi=arb('41312660.31094738'),arb('41312675.40981774808')
    bc=sign_root(lambda b:c.eval_at(b,N,poles,sl)[0],(lo/h0)**2,(hi/h0)**2,steps=85)
    gradient,cert,a,v,w=c.eval_at(bc,N,poles,sl)
    assert gradient.contains(0) and cert>0 and min(w)>0 and 0<a<v<bc
    rs=[arb(1),*[(h0/acb.zeta_zero(n).imag)**2 for n in ids[1:]]]
    assert rs[2]*bc<v<rs[1]*bc and rs[4]*bc<a<rs[3]*bc
    # The shifted polynomial eliminates the severe dependency loss for close pairs.
    origin=bc.mid()
    b=arb_poly([origin,1])
    numer=[]
    for i,t in enumerate(rs):
        others=[r for j,r in enumerate(rs) if j!=i]
        raw=sum((-b)**j*elementary(others,j)*N[4-j] for j in range(5))
        den=prod(t-r for r in others)
        numer.append(raw*(1/den)*prod(1+b*t*j*j for j in range(1,5)))
    factors={(i,j):1+b*t*z for i,t in enumerate(rs) for j,z in enumerate(poles)}
    score=arb_poly([0])
    for (i,j),factor in factors.items():
        rest=prod(value for index,value in factors.items() if index!=(i,j))
        score+=numer[i]*sl[j]*b*rs[i]*rest
    # All omitted denominators b^4 and (1+lambda_i x_k) are positive.
    assert score(bc-origin)<0
    hi_delta=arb('0.000001')
    while score(hi_delta)<0:
        hi_delta*=2
    assert score(hi_delta)>0 and score.derivative()((bc-origin).union(hi_delta))>0
    delta=sign_root(score,arb(0),hi_delta,steps=66)
    bstar=origin+delta
    interval=bc.union(bstar)
    pole_sum=sum(s*prod(k*k-z for k in (1,2,3,4))/prod(1+z*interval*r for r in rs) for z,s in zip(poles,sl))
    assert pole_sum>0
    xs=[bstar*r for r in rs]
    w=[poly(delta)/bstar**4 for poly in numer]
    assert min(w)>0 and (sum(w)-1).contains(0)
    assert sum(wi*c.ex['gradient'](x,poles,sl) for wi,x in zip(w,xs)).contains(0)
    for j in range(1,5):
        assert (sum(wi/(1+j*j*x) for wi,x in zip(w,xs))-T[j]).contains(0)
    direct=arb_mat([[arb(1)]*5]+[[1/(1+j*j*x) for x in xs] for j in range(1,5)]).solve(arb_mat([[t] for t in T]))
    assert all(u.overlaps(v) for u,v in zip(w,direct.entries()))
    for x in xs:
        det=1+x*inv[0]+x*x*inv[1]+x**3*inv[2]
        assert det(arb(0,1))>0 and det.derivative().derivative()(arb(0,1))<0
    A=h0*bstar.sqrt()
    excess=h0*(bstar-bc)/(bstar.sqrt()+bc.sqrt())
    held=sum(wi/(1+25*x) for wi,x in zip(w,xs))
    print('precision',prec,'scale',A.str(23),'continuous', (h0*bc.sqrt()).str(22),'excess',excess.str(18))
    print('physical masses',[x.str(16) for x in w],'fifth tick',held.str(19),'positive residue floor',pole_sum.str(13))
    flavor=c.ex['physical']['joint']['flavor']
    read=flavor['reference_readout']()
    reference=read(flavor['singlet'](11661)[0])
    rows=[read(flavor['singlet'](n)[0]) for n in ids]
    up=sum(p*row[2]**2 for p,row in zip(w,rows))
    charm=sum(p*row[1]**2*(1-row[2]**2) for p,row in zip(w,rows))
    jarlskog=sum(p*row[3] for p,row in zip(w,rows))
    deficits=(1-up.sqrt()/reference[2],1-up/reference[2]**2,
              1-charm/(reference[1]**2*(1-reference[2]**2)),1-jarlskog/reference[3])
    print('relative deficits: RMS Vub, mean Vub^2, mean Vcb^2, mean J',*[v.str(17) for v in deficits])
    extra=[]
    if additional_check:
        extra.append(additional_check(ids,rs,score,origin,bstar,numer,poles,sl,[row[2]**2 for row in rows],reference[2]**2,h0))
    return [A,excess,held,*w,*deficits,*extra]


def selected_sites():
    ids=[8359]
    for center in (1674659450,6025362920):
        scan=json.loads(Path(f'scan-{center}.json').read_text()); hits=list(map(int,scan['hits']))
        pair=[max(n for n in hits if n<=center),min(n for n in hits if n>center)]
        blocks=sorted(scan['counts'])
        assert blocks[0][0]<=pair[0] and blocks[-1][0]+blocks[-1][1]>pair[1]
        assert all(a[0]+a[1]==b[0] for a,b in zip(blocks,blocks[1:]))
        print('center',center,'neighbors',pair,'examined',sum(v[2] for v in blocks),'three-mode',sum(v[3] for v in blocks),'full solves',sum(v[4] for v in blocks))
        ids.extend(pair)
    return ids


if __name__=='__main__':
    model();c.ex=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    ids=selected_sites()
    lo,hi=certify(640,ids),certify(896,ids)
    assert all(a.overlaps(b) for a,b in zip(lo,hi))
