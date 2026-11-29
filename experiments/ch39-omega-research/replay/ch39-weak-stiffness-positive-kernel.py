"""用非负一维热核表示验证固定两种质量的长波弱极化符号。"""

from flint import arb, ctx


def verify():
    ctx.prec = 96
    light_hi = arb(".00000252020")
    heavy_lo = arb(".51337302820")
    step = arb(1)/256
    cutoff = 48
    modes = 160
    positive = arb(0)
    negative = arb(0)
    down,up = (-2*step).exp(),(2*step).exp()
    for i in range(256*cutoff):
        a,b = i*step,(i+1)*step
        # I_n(2t) 单调，故 f_n(t)=e^{-2t}I_n(2t) 的整段界由两端给出。
        if i == 0:
            left = [arb(1)]+[arb(0)]*(modes+1)
        else:
            left = right
        # I_{n-1}=I_{n+1}+n I_n/b，从高阶向低阶只作正项相加。
        right = [arb(0) for _ in range(modes)]+[
            (2*b).bessel_i(n,scaled=True) for n in (modes,modes+1)]
        for n in range(modes,0,-1):
            right[n-1] = right[n+1]+n*right[n]/b
        rlo = [v*down for v in left]
        rhi = [v*up for v in right]
        lo,hi = arb(0),arb(0)
        for n in range(modes+1):
            mult = 1 if n == 0 else 2
            low_d = (rlo[abs(n-1)]+rlo[n+1])/2
            high_d = (rhi[abs(n-1)]+rhi[n+1])/2
            # n f_n/(2t)=(f_{n-1}-f_{n+1})/2 使用连续延拓处理 t=0。
            low_e = (rlo[abs(n-1)]-rhi[n+1]).nonnegative_part()/2 if n else arb(0)
            high_e = (rhi[abs(n-1)]-rlo[n+1]).nonnegative_part()/2 if n else arb(0)
            lo += mult*rlo[n]**3*(arb(2)/3*low_d**2+2*low_e**2)
            hi += mult*rhi[n]**3*(arb(2)/3*high_d**2+2*high_e**2)
        # Chernoff: sum_{|n|>m} f_n <= 2 exp(2t(cosh(1)-1)-m).
        # 对导数因子用 |D_n|, |n f_n/(2t)| <= 1，f_n³<=f_n。
        rest = arb(16)/3*(2*b*(arb(1).cosh()-1)-modes).exp()
        lower = (92243*(-light_hi*b).exp()-230889*(-heavy_lo*a).exp())
        positive += step*lower.nonnegative_part()*a*lo
        negative += step*(-lower).nonnegative_part()*b*(hi+rest)
    # 在 cutoff 后轻、重两指数之比继续增大。
    assert 92243*(-light_hi*cutoff).exp() > 230889*(-heavy_lo*cutoff).exp()
    bound = positive-negative
    print("截取前48单位热时间后的全谱长波弱刚度下界",bound.str(14),flush=True)
    assert bound > arb("261.20575")
    # |n|≤√t/3 时的 f_n 与 D_n 共同高斯下界。
    start = arb(48)
    penalty = arb.pi()**3*arb.pi().sqrt()/64
    assert arb(2)/3-penalty*(arb(1)/9+1/start) > arb(1)/2
    decades = arb(0)
    for j in range(10):
        endpoint = start*2**j
        weight = 92243*(-2*endpoint*light_hi).exp()-230889*(-endpoint*heavy_lo).exp()
        assert weight > 0
        decades += weight*arb(2).log()/(144*arb.pi()**5)
    assert bound+decades > 275
    print("加入十段长热时间的解析下界", (bound+decades).str(14))


if __name__ == "__main__":
    verify()
