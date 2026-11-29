"""固定 Kirchhoff 站点等幅端口时，正共振可达性、两个全窗排除和零点比例。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    directory = Path(__file__).parent
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    wave = run_path(str(directory/"ch39-kirchhoff-circle-spectrum.py"))
    _,count = wave["circle_spectrum"]()
    pi,eps = arb.pi(),arb(".005")
    cube = acb(0,2*pi/3).exp()
    B = {(i,j):geo["unit"](i,j) for i in range(6) for j in (6,7,8)}
    sites = geo["sites"]
    classes = {(i,j):sum((x-y)**2 for x,y in zip(sites[i],sites[j],strict=True))
               for i,j in B}
    coeff = {}
    for i in range(6):
        key = classes[i,6],classes[i,7]
        coeff[key] = B[i,6].conjugate()*B[i,7]/18
    assert len(coeff) == 6

    def largest_squared(z,w):
        phases = {244:acb(1),724:z,804:w}
        off = sum(c*phases[a].conjugate()*phases[b] for (a,b),c in coeff.items())
        eig = [arb(1)/3+2*(off*cube**j).real for j in range(3)]
        return max(x.lower() for x in eig).union(max(x.upper() for x in eig))

    for n in (11430,11431,11432):
        h = acb.zeta_zero(n).imag
        assert count(h,eps) == 0
        t = h-eps
        z = geo["phases"](t)
        r = largest_squared(z[724],z[804]).sqrt()
        beta = pi*(t+arb(".5"))
        # 节点 Cayley 压缩的极端本征值。位于不同极点间时也直接验正见证。
        lam = r if beta.sin() > 0 else -r
        witness = -beta.sin()/(beta.cos()-lam)
        if n < 11432:
            assert abs(beta.cos()) > r and beta.cos()*beta.sin() > 0
            assert witness < 0
            # 当全部分母同号时，最大值在区间相应一端，取两端较大值。
            top = max(-beta.sin()/(beta.cos()-p) for p in (r,-r))
            print(n,"左端节点响应最大本征值",top.str(12))
        else:
            assert witness > 0
            print(n,"左端节点响应的正方向",witness.str(12))

    # 环面上面积相同的闭格，用 Arb 包住整格，不以中心点代替积分。
    cells = 256
    phases = [acb(0,(2*pi*i/cells).union(2*pi*(i+1)/cells)).exp() for i in range(cells)]
    total_lower,total_upper = arb(0),arb(0)
    for z in phases:
        for w in phases:
            lam = largest_squared(z,w)
            # Tr(M*M)=1，所有三根非负，所以 r² 位于 [1/3,1]。
            low = max((arb(1)/3).lower(),lam.lower())
            high = min(arb(1),lam.upper())
            total_lower += high.sqrt().acos() if high < 1 else arb(0)
            total_upper += low.sqrt().acos()
    a,b = total_lower/(pi*cells**2), total_upper/(pi*cells**2)
    assert arb(".23905") < a < b < arb(".24609")
    print("全部节点正共振排除的渐近零点比例区间",a.str(13),b.str(13))


if __name__ == "__main__":
    verify()
