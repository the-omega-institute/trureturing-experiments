"""从有限黎曼零点的区间读数围住逐超荷连续弧模型的两个规范根。"""
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

finite = run_path(str(Path(__file__).with_name("ch39-finite-zero-clock-recovery.py")))
inversion = finite["inversion"]
pair = inversion["pair"]
B = arb(1)/32
order = 32
ranks = finite["ranks"]


def density(gap, n):
    step = 2*B/n
    x = (B-abs(gap))/step
    assert x > 0
    last = int(x.floor().unique_fmpz())
    value = sum((-1)**j*comb(n,j)*(x-j)**(n-1) for j in range(last+1))
    return value/(step*factorial(n-1))


def window(z, n):
    return (z*(B/n)).sinc()**n


def nonprime(T, freq, n):
    assert freq > B
    # Fourier 密度是 n 个均匀分布之和，积分为一且支撑在 [-B,B]。
    total = (freq/2).exp()*window(acb(T,arb(1)/2),n)
    for j in range(32):
        s = arb(5)/2+2*j
        total -= (-s*freq).exp()*window(acb(T,-s),n)
    first = arb(5)/2+64
    tail = (-first*(freq-B)).exp()/(1-(-2*(freq-B)).exp())
    err = arb(0,tail.upper())
    return total+acb(err,err)


def omitted(T, cutoff, n):
    assert 0 < T < cutoff
    s = cutoff+arb(1)/2
    log_derivative = 1/s+1/(s-1)-arb.pi().log()/2+(s/2).digamma()/2
    return (2*cutoff*log_derivative/((B/n)*(cutoff-T))**n).upper()


def zero_sums(centers, delta, omega, cutoff):
    count = int(cutoff.zeta_nzeros().unique_fmpz())
    totals = [[acb(0) for _ in range(7)] for _ in centers]
    for start in range(1,count+1,128):
        for zero in acb.zeta_zeros(start,min(128,count-start+1)):
            t = zero.imag
            assert 0 < t < cutoff
            clocks = [acb(0,t*w).exp() for w in omega]
            modes = [clocks[j]**k for j,k in ranks]
            for T,row in zip(centers,totals):
                for n,center,channels in ((order,T,range(4)),(4,T,(4,5)),(4,T+delta,(6,))):
                    plus,minus = window(t-center,n),window(t+center,n)
                    for channel in channels:
                        z = modes[min(channel,5)]
                        row[channel] += plus*z+minus*z.conjugate()
    return count,totals


def recovered(T, delta, omega, table, sums, cutoff):
    residuals, errors = [], []
    for slot,(j,k) in enumerate((*ranks,ranks[-1])):
        n = order if slot<4 else 4
        center = T+delta if slot==6 else T
        band = table[j][k-1]
        residuals.append(nonprime(center,k*omega[j],n)-sums[slot])
        if slot < 5:
            (atom,) = band
        else:
            assert band.keys() == {41,43}
            atom = 41
        gap = band[atom][0]
        base = inversion["gw"]["prime_base"](atom)
        weight = arb(base).log()/arb(atom).sqrt()*density(gap,n)
        assert weight > 0
        errors.append(omitted(center,cutoff,n)/weight)
    # 在单原子带，尾界除以已知振幅给相对误差。两个混合带先隔离41。
    gap41 = table[1][7][41][0]
    isolated = (residuals[5]+acb(0,-delta*gap41).exp()*residuals[6])/2
    direction = finite["angle"]
    A = direction(residuals[1])**3*direction(residuals[0]).conjugate()**2
    U = direction(residuals[2])*direction(residuals[3]).conjugate()
    sign_phase = direction(residuals[4])*direction(isolated).conjugate()
    ea = 3*errors[1].asin()+2*errors[0].asin()
    eu = errors[2].asin()+errors[3].asin()
    ev = (ea+eu)/2
    esign = errors[4].asin()+((errors[5]+errors[6])/2).asin()
    root = acb(0,(U*A.conjugate()).arg()/2).exp()
    alignment = (sign_phase*root.conjugate()).real
    assert esign+ev < arb.pi()/2 and not alignment.contains(0)
    if alignment < 0:
        root = -root
    estimates = (U**8*root.conjugate()**7,A**4*U**5)
    widths = ((7*ea+9*eu)/2,4*ea+5*eu)
    phases = {}
    for key,z,width in zip((724,804),estimates,widths):
        err = arb(0,width.upper())
        phases[key] = z+acb(err,err)
    return phases,widths,esign


def verify():
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    ctx.prec = 192
    omega = [model["theta"](k)-model["theta"](244) for k in (724,804)]
    table = inversion["band_table"](model)
    delta = arb.pi()/(arb(43)/41).log()
    targets = {36:("-.4309725","28.6365238"),8359:("-.4206680640","28.51197158")}
    indices = [35,*targets]
    centers = [acb.zeta_zero(h).imag for h in indices]
    probe = 9*omega[0]
    assert nonprime(centers[0],probe,4).overlaps(finite["arch"](centers[0],probe))
    cutoff = arb(22000)
    count,totals = zero_sums(centers,delta,omega,cutoff)
    assert count == 25074
    spectra = {}
    for h,T,row in zip(indices,centers,totals):
        phases,widths,sign_error = recovered(T,delta,omega,table,row,cutoff)
        assert max(widths) < (arb("1.30e-20") if h==8359 else arb("2.73e-27"))
        print(h,count,"两钟角误差上界",[v.str(6) for v in widths],
              "定号角误差",sign_error.str(6),flush=True)
        # 浮点扫描只猜测能级位置。带完整相位区间的惯性计数认证端点。
        spectra[h] = charged["phase_spectra"](model,phases,radius_text="1e-12")
    for h,seed in targets.items():
        tables = [r+12*s for r,s in zip(spectra[35],spectra[h])]
        w,ell = pair["branches"]["root_box"](tables,*seed,117,refine=True)
        scale = 1000*ell.exp()
        lo,hi = ("2.73328e15","2.73329e15") if h==36 else ("2.41319e15","2.41320e15")
        assert arb(lo)<scale<arb(hi) and arb("-.45")<w<arb("-.40")
        print(h,"物质质量参数",w.str(12),"两圈匹配 GeV",scale.str(12),flush=True)


if __name__ == "__main__":
    verify()
