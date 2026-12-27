from pathlib import Path
import sys
import radau
from radau import model,cache_run,REPLAY,arb,ctx,moments,acb
from discrete import sign_root
from flint import arb_mat
from math import prod


def eval_at(b,N,poles,slopes):
    tilt=[b*N[j]-N[j+1] for j in range(4)]
    c=arb_mat([[tilt[i+j] for j in range(2)] for i in range(2)]).solve(arb_mat([[-tilt[2]],[-tilt[3]]])).entries()
    d=(c[1]**2-4*c[0]).sqrt()
    a,v=(-c[1]-d)/2,(-c[1]+d)/2
    x=[a,v,b]
    mat=arb_mat([[q**j for q in x] for j in range(3)])
    weights=mat.solve(arb_mat([[y] for y in N[:3]])).entries()
    assert all((sum(w*t**j for w,t in zip(weights,x))-N[j]).contains(0) for j in (3,4))
    prob=[w*prod(1+t*j*j for j in (1,2,3,4)) for t,w in zip(x,weights)]
    g=sum(w*ex['gradient'](t,poles,slopes) for w,t in zip(prob,x))
    coeff=sum(s*prod(k*k-z for k in (1,2,3,4))/prod(1+z*t for t in [a,a,v,v,b]) for z,s in zip(poles,slopes))
    return g,coeff,a,v,prob


if __name__=='__main__':
    model();ex=cache_run(REPLAY/'ch39-physical-shared-scale.py')
    ctx.prec,ctx.cap,ctx.threads=640,3,1
    _,_,po,sl=ex['shared']['flavor_data']()
    N=moments(4)[0][::-1]
    h0=acb.zeta_zero(8359).imag
    lo,hi=arb('41312660.31094738'),arb('41312675.40981774808')
    bc=sign_root(lambda b:eval_at(b,N,po,sl)[0],(lo/h0)**2,(hi/h0)**2,steps=85)
    g,c,a,v,w=eval_at(bc,N,po,sl)
    assert g.contains(0) and c>0 and min(w)>0 and 0<a<v<bc
    A=h0*bc.sqrt()
    heights=[A/t.sqrt() for t in (v,a)]
    print('continuous minimum',A.str(23),'heights',[h.str(18) for h in heights],'indices',[int(h.zeta_nzeros().unique_fmpz()) for h in heights])
