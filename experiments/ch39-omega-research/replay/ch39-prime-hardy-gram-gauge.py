"""从有限素数相位计算 Hardy Z 变号、认证零点编号并重放两圈匹配。"""
from flint import arb, acb, ctx
from math import factorial
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

src = Path(__file__).resolve().parent
ctx.prec=384
N, M = 4096,32
spf=list(range(N+1))
for k in range(2,int(N**.5)+1):
    if spf[k]==k:
        for n in range(k*k,N+1,k):
            if spf[n]==n: spf[n]=k
logs={p:arb(p).log() for p in range(2,N+1) if spf[p]==p}
berns=[arb.bernoulli(2*k)/factorial(2*k) for k in range(1,49)]

def hardy(t, order=M, *, cutoff=N, prime_logs=None):
    assert 1 <= order <= len(berns) and 2 <= cutoff <= N
    if prime_logs is None:
        prime_logs = logs
    s=acb(arb(1)/2,t)
    coeff=[acb(0),acb(1)]
    for n in range(2,cutoff+1):
        p=spf[n]
        coeff.append((-s*prime_logs[p]).exp() if p==n else coeff[p]*coeff[n//p])
    edge=coeff[cutoff]
    val=sum(coeff[1:cutoff]) + cutoff*edge/(s-1)+edge/2
    rising=s
    scale=edge/cutoff
    for k,b in enumerate(berns[:order],1):
        val += b*rising*scale
        if k<order:
            rising *= (s+2*k-1)*(s+2*k)
            scale /= cutoff*cutoff
    # 偶阶周期伯努利函数的傅里叶级数绝对收敛，其绝对值以 |B_{2M}| 为上界。
    err=abs(berns[order-1])*abs(rising*(s+2*order-1))*arb(cutoff)**(arb(1)/2-2*order)/(arb(2*order)-arb(1)/2)
    theta=acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2
    z=acb(0,theta).exp()*val
    assert (z.imag+arb(0,err.upper())).contains(0)
    return z.real+arb(0,err.upper())

def sign(t, order=M):
    z=hardy(t, order)
    if z>0:return 1
    if z<0:return -1
    raise ArithmeticError((t,z))

def bracket(h):
    left=arb.gram_point(h-2).mid()
    right=arb.gram_point(h-1).mid()
    # 用平滑计数的半整数目标求出试探中心，Gram 两端仍覆盖整个计数单元。
    target = (arb(h)-arb(3)/2)*arb.pi()
    center = ((left+right)/2).mid()
    for _ in range(3):
        point = acb(arb(1)/4, center/2)
        theta = point.lgamma().imag-center*arb.pi().log()/2
        speed = (point.digamma().real-arb.pi().log())/2
        center = (center-(theta-target)/speed).mid()
    assert left<center<right
    mesh = [(left+(center-left)*j/8).mid() for j in range(1,9)]
    mesh.extend((center+(right-center)*j/8).mid() for j in range(1,9))
    a=left; sa=sign(a)
    for b in mesh:
        sb=sign(b)
        if sa!=sb and a.zeta_nzeros().unique_fmpz()==h-1 and b.zeta_nzeros().unique_fmpz()==h:
            break
        a,sa=b,sb
    else: raise ArithmeticError("requested index absent from Gram interval")
    for _ in range(70):
        mid=((a+b)/2).mid()
        sm=sign(mid)
        if sm==sa:a=mid
        else:b=mid
    assert a.zeta_nzeros().unique_fmpz()==h-1 and b.zeta_nzeros().unique_fmpz()==h
    assert sign(a)*sign(b)==-1
    box=a.union(b)
    assert box.rad()<arb("6e-23")
    print(h, "零点高度、区间半径", box.str(25), box.rad().str(5), flush=True)
    return box

def gauge(heights):
    def certified_zero(index):
        return acb(arb(1)/2, heights[index])

    # 两个旧模块在导入时求第35枚作默认参考，限定导入期间取本轮认证的高度。
    with patch.object(acb, "zeta_zero", certified_zero):
        control = run_path(str(src / "ch39-smooth-count-gauge-control.py"))
    for h in heights:
        assert arb.gram_point(h-2)<control["smooth"](h)<arb.gram_point(h-1)
    runner=control["charged"]
    # 只取原几何模型，参考塔的相位在下面由刚认证的高度计算。
    native=runner["equal"]["shell"].__globals__["native"]
    native["refresh_geometry"]()
    model=native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    tables={h:runner["phase_spectra"](model,model["phases"](box),radius_text="1e-12")
            for h,box in heights.items()}
    seeds={36:("-.4309725","28.6365238"),8359:("-.4206680640","28.51197158"),9931:("-.4185542352","28.487846637")}
    for h,seed in seeds.items():
        levels=[a+12*b for a,b in zip(tables[35],tables[h])]
        w,L=control["decade"]["branches"]["root_box"](levels,*seed,117,refine=True)
        outer=(arb(seed[0])+arb(0,arb("2e-6")),arb(seed[1])+arb(0,arb("1e-4")))
        _, inside=control["decade"]["classify"](levels,outer)
        assert inside
        scale = 1000*L.exp()
        bounds = {36:("2.733280920e15","2.733280924e15"),
                  8359:("2.413192273e15","2.413192277e15"),
                  9931:("2.355670782e15","2.355670786e15")}
        lo, hi = bounds[h]
        assert arb(lo)<scale<arb(hi)
        print(h,"两圈唯一交点的参数及能标（GeV）",w.str(14),scale.str(15),flush=True)

if __name__=="__main__":
    gauge({h:bracket(h) for h in (35,36,8359,9931)})
