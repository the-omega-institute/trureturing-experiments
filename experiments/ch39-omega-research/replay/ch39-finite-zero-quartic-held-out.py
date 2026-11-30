"""仅由截断有符号零点和读出第9931枚九个拍频，传入四次源及规范根。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

here = Path(__file__).parent
finite = run_path(str(here/"ch39-finite-zero-two-loop-roots.py"))
quartic = run_path(str(here/"ch39-prime-pair-quartic-source.py"))
inv = finite["inversion"]


def summed(centers, omega, modes, delay, cutoff):
    count = int(cutoff.zeta_nzeros().unique_fmpz())
    assert count==30324
    totals = [[acb(0) for _ in modes] for _ in centers]
    for start in range(1,count+1,128):
        for zero in acb.zeta_zeros(start,min(128,count-start+1)):
            t = zero.imag
            assert 0<t<cutoff
            clocks = [acb(0,t*v).exp() for v in omega]
            powers = [clocks[j]**k for j,k,n,shift in modes]
            for T,row in zip(centers,totals):
                windows = {}
                for (j,k,n,shift),phase,i in zip(modes,powers,range(len(modes))):
                    if (n,shift) not in windows:
                        center = T+shift*delay
                        windows[n,shift] = (finite["window"](t-center,n),finite["window"](t+center,n))
                    plus,minus = windows[n,shift]
                    row[i] += plus*phase+minus*phase.conjugate()
    return totals


def read(T, sums, modes, table, omega, delay, cutoff):
    residuals = {}
    for value,(j,k,n,shift) in zip(sums,modes):
        center = T+shift*delay
        tail = finite["omitted"](center,cutoff,n)
        err = arb(0,tail)
        residuals[j,k,shift] = finite["nonprime"](center,k*omega[j],n)-value+acb(err,err)
    phases = []
    for j,axis in enumerate(table):
        for k,band in enumerate(axis,1):
            for atom,(gap,_) in band.items():
                mixed = len(band)==2
                n = 22 if mixed else 32
                weight = arb(inv["gw"]["prime_base"](atom)).log()/arb(atom).sqrt()*finite["density"](gap,n)
                assert weight>0
                value = residuals[j,k,0]
                if mixed:
                    assert set(band)=={41,43}
                    value = (value+acb(0,-gap*delay).exp()*residuals[j,k,1])/2
                phases.append(value/weight)
    assert len(phases)==9 and all(abs(z).contains(1) for z in phases)
    assert max(max(z.real.rad(),z.imag.rad()) for z in phases)<arb(".000002")
    return phases


def geometry(z):
    A = z[3]**3*z[0].conjugate()**2
    U = z[1]*z[5].conjugate()
    V = z[2]*z[6].conjugate()
    candidate = acb(0,(U*A.conjugate()).arg()/2).exp()
    alignment = (V*candidate.conjugate()).real
    assert not alignment.contains(0)
    if alignment<0:
        candidate = -candidate
    return {724:U**8*candidate.conjugate()**7,804:A**4*U**5}


def verify():
    pair = inv["pair"]
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    terms,coeff = quartic["fit"]()
    ctx.prec = 192
    table = inv["band_table"](model)
    omega = [model["theta"](k)-model["theta"](244) for k in (724,804)]
    delay = arb.pi()/(arb(43)/41).log()
    modes = [(j,k,22 if len(b)==2 else 32,shift) for j,axis in enumerate(table)
             for k,b in enumerate(axis,1) if b for shift in range(len(b))]
    cutoff = arb(26000)
    centers = [acb.zeta_zero(h).imag for h in (35,9931)]
    totals = summed(centers,omega,modes,delay,cutoff)
    ref,cur = [read(T,row,modes,table,omega,delay,cutoff) for T,row in zip(centers,totals)]
    values = []
    for (a,b,c,d,_),(_,overlap,angle) in zip(quartic["recipes"],terms):
        beat = cur[a]*cur[b]*(cur[c]*cur[d]).conjugate()
        values.append(1+overlap*(beat*acb(0,angle).exp()).real)
    gain = (arb_mat([values])*coeff)[0,0]
    assert arb(".9306")<gain<arb(".9308")
    logs = []
    for state in (ref,cur):
        phases = geometry(state)
        assert max(max(v.real.rad(),v.imag.rad()) for v in phases.values())<arb("1e-20")
        logs.append(charged["phase_spectra"](model,phases,radius_text="1e-12"))
    tables = [u+12*v for u,v in zip(*logs)]
    w,ell = pair["branches"]["root_box"](tables,"-.4185542352","28.487846637",117,refine=True)
    assert arb("2.355e15")<1000*ell.exp()<arb("2.357e15")
    print("第9931枚有符号零点侧有限复算，四次源倍率",gain.str(9),
          "质量参数",w.str(10),"规范交点 GeV",(1000*ell.exp()).str(10))


if __name__ == "__main__":
    verify()
