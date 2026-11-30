"""两个规范根方盒在整个自由三锥质量窗的有限格 Green 同伦。"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
mass = run_path(str(ROOT / "ch39-unit-gauge-mass-stability-schur.py"))
area = mass["area"]
closed = area["closed"]
np, acb, arb, ctx = (mass[k] for k in ("np","acb","arb","ctx"))


def endpoint_norms():
    edges, sites = closed["paths"]()
    green, coeff = closed["prior"]["local_green"](np.array(sites))
    # 自由 Green 的逐元素取整误差小于 1/S，厄米化再留一份。
    S = area["SCALE"]
    g = mass["hermitian_part"](area["quantize"](green))
    gnorm = mass["norm_of_fixed"](g) + F(2*len(sites)*4,S)
    assert gnorm < F(123,100)
    print("中心质量的端点 Green 范数上界",float(gnorm),flush=True)
    offsets = {v:4*i for i,v in enumerate(sites)}
    limits = []
    for zero in (48067,48068):
        a,b = closed["prior"]["search"]["clocks"](zero)
        dim = 4*len(sites)
        real,imag = (np.zeros((dim,dim),dtype=np.int64) for _ in range(2))
        phases = {}
        degree = dict.fromkeys(sites,0)
        for (x,j),(p,q) in edges.items():
            key = j,p,q
            if key not in phases:
                phases[key] = area["quantize"](coeff[j]*(acb(0,p*a+q*b).exp()-1))
            y = closed["shift"](x,closed["STEPS"][j])
            degree[x] += 1
            degree[y] += 1
            i,k = offsets[x],offsets[y]
            u,v = slice(i,i+4),slice(k,k+4)
            re,im = phases[key]
            real[u,v] += re
            imag[u,v] += im
            real[v,u] += re.T
            imag[v,u] -= im.T
        assert max(degree.values()) <= 10
        vnorm = mass["norm_of_fixed"]((real,imag)) + F(40,S)
        assert vnorm < F(44,100)
        print("编号、中心磁扰动范数上界",zero,float(vnorm),flush=True)
        limits.append(vnorm)
    return gnorm,max(limits)


def verify():
    with ctx.workprec(128):
        g0, v0 = endpoint_norms()
        m0, radius = F(139,40), F(1,40)
        low = (25-5*arb(5).sqrt())/4
        assert arb(345)/100 < low and low < arb(139)/40 < arb(7)/2
        # 已有 Fourier 压缩证书给出 ||R0||<7、||P* R0² P||<7.839843。
        motion = radius*F("7.839843")/(1-7*radius)
        box_radius = F(6,1000)
        kappa = (g0+motion)*(v0+30*box_radius)
        assert kappa < F(93,100)
        inverse = 7/(1-7*radius) + F("7.839843")*(v0+30*box_radius)/((1-7*radius)**2*(1-kappa))
        assert inverse < 73
        print("质量闭区间",m0-radius,m0+radius,"压缩 Green 运动上界",float(motion),
              "整相位盒与整质量带的乘积范数上界",float(kappa),"全格核隙下界",float(1/inverse),flush=True)


if __name__ == "__main__":
    verify()
