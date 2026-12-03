"""Classify the winning finite priors under two or three copies of passive prime labels."""
from pathlib import Path
from runpy import run_path
import json
from flint import arb,acb,ctx

HERE=Path(__file__).resolve().parent
E=run_path(str(HERE/'ch39-label-budget-energy.py'))['energy']


def certify():
    ctx.prec=160
    orbit=json.loads((HERE/'ch39-monotone-label-energy-selection.json').read_bytes())
    result=[]
    for row in orbit:
        n=row['ordinal']
        energies={}
        for prefix in ((2,),(2,3)):
            weights=dict.fromkeys(prefix,1)
            energy,tick=E(n,weights)
            pi=arb.pi()
            lam=arb(1)/20_000_000
            g=acb.zeta_zero(n).imag
            om=acb(-arb(1)/2,arb(3).sqrt()/2)
            sites=[(m,z*o) for p in prefix for z in (acb(0,arb(p).log()*g).exp(),) for m,o in zip((7,6,6),(1,om,om.conjugate()))]
            d=arb(tick)/10**16
            h=pi*d
            arm=acb(2*h.sin()**2,-(2*h).sin())/((arb(29)/21)*lam)
            velocity=acb(0,-1)*acb(0,2*h).exp()
            w=[m*(-(arm*z).real).exp() for m,z in sites]
            slope=arb('18.2125915802').union(arb('18.2125936297'))*d+2*pi*lam*sum(a*(velocity*z).real for a,(_,z) in zip(w,sites))/sum(w)
            shift=abs(slope).upper()/arb('1.3457')
            radius=d+arb(0,shift)
            energies[len(prefix)]=(energy,radius)
        if not energies[1][0]>energies[2][0]:raise ArithmeticError('two-copy competition')
        one=arb(row['energy'][0]).union(arb(row['energy'][1]))
        loss2=energies[2][0]-one
        loss3=energies[1][0]-one
        if n==5172506638 and not loss2>arb('6.94e-18'):raise ArithmeticError('two-copy loss')
        if not loss3>arb('7.94e-18'):raise ArithmeticError('three-copy loss')
        result.append(dict(ordinal=n,two_copy_angle_ticks_1e9=(energies[2][1]*10**9).str(14),
                           three_copy_angle_ticks_1e9=(energies[1][1]*10**9).str(14),
                           two_copy_excess_lower='0' if n==4677296508 else loss2.lower().str(18),
                           three_copy_excess_lower=loss3.lower().str(18)))
    return result


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
