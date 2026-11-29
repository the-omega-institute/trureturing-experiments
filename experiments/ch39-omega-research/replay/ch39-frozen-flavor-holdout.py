"""按预登记参数比较连续 1024 个实际零点窗与 1024 个相邻间隙中点窗。"""
from itertools import groupby
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def winding(phase, period):
    count = (phase/period).floor().unique_fmpz()
    assert count is not None
    return int(count)


def runs(flags):
    return max((sum(1 for _ in group) for yes, group in groupby(flags) if yes), default=0)


def summarize(zeros, mids):
    pairs = [sum(a==za and b==mb for a,b in zip(zeros,mids,strict=True))
             for za,mb in ((True,True),(True,False),(False,True),(False,False))]
    assert sum(pairs)==1024
    return pairs, (sum(zeros),sum(mids)), (runs(zeros),runs(mids))


def verify():
    root = Path(__file__).resolve().parent
    wave = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))
    modes = wave["circle_modes"]()
    _, background_count = wave["circle_spectrum"]()
    inputs = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    yukawa = list(map(arb,inputs["CENTERS"][:6]))
    gain_sq = arb(27830)/(yukawa[2]**2-yukawa[1]**2)
    spring = arb(2612342)-gain_sq*yukawa[1]**2
    mass = arb(".02143")
    pi, eps = arb.pi(),arb(".005")

    def at_endpoint(t):
        _, sigma = modes(t)
        labels = [(arb(0),3)]+[(x,1) for v in sigma for x in (v,-v)]
        beta = pi*(t+arb(".5"))
        common = 9*(winding(beta,2*pi)+winding(beta+pi,2*pi))
        elastic = spring/t-mass*t
        profiles = [arb(0),elastic]+[elastic+gain_sq*y**2*t/((t-1)*(t+1)) for y in yukawa]
        totals = []
        secular_signs = []
        cosine, sine = beta.cos(), beta.sin()
        assert not sine.contains(0)
        for react in profiles:
            alpha = react.atan()
            c = 1/(1+react**2).sqrt()
            value = common
            signs = []
            for lam, mult in labels:
                gap = (lam*c).acos()
                residual = cosine+react*sine-lam
                assert not residual.contains(0)
                signs.append(1 if residual>0 else -1)
                for phase in (beta-alpha-gap,beta-alpha+gap):
                    value += mult*winding(phase,2*pi)
            totals.append(value)
            secular_signs.append(signs)
        return totals, common, secular_signs

    def hits(h):
        (low,d_low,sl),(high,d_high,sr) = at_endpoint(h-eps),at_endpoint(h+eps)
        count = [b-a for a,b in zip(low,high,strict=True)]
        assert min(count) >= 0
        dark = d_high-d_low
        edge = (h-eps+arb(".5")).floor().unique_fmpz()
        assert edge is not None and dark in (0,9)
        center_sign = -1 if (int(edge)+1)%2 else 1
        if dark:
            modes(arb(int(edge)+1)-arb(".5"))
        bright = []
        for a,b,total in zip(sl,sr,count,strict=True):
            # 在暗分支频点切开时间窗；任一无极点区间上结点导纳严格递增。
            if dark:
                seen = any(x!=center_sign or y!=center_sign for x,y in zip(a,b,strict=True))
            else:
                seen = any(x!=y for x,y in zip(a,b,strict=True))
            assert seen == (total>dark)
            bright.append(seen)
        return count,bright

    for n in (11428,11429,11430,11431,11432,11433,11434):
        h = acb.zeta_zero(n).imag
        count,_ = hits(h)
        assert count[0]==background_count(h,eps)
        assert any(count[2:])==(11429<=n<=11433)
    heights = [z.imag for z in acb.zeta_zeros(11435,1025)]
    assert len(heights)==1025 and heights[-1].overlaps(acb.zeta_zero(12459).imag)
    paired, nodal = [], []
    for i,(h,following) in enumerate(zip(heights[:-1],heights[1:],strict=True)):
        midpoint = (h+following)/2
        (zero,bright_z),(control,bright_m) = hits(h),hits(midpoint)
        nodal.append((any(bright_z[2:]),any(bright_m[2:])))
        if i % 64 == 0:
            assert zero[0]==background_count(h,eps) and control[0]==background_count(midpoint,eps)
        paired.append((zero,control))
    for label, index in zip(("Kirchhoff","公共质量弹簧","u","c","t","d","s","b","六味并谱"),
                            (*range(8),None),strict=True):
        def selected(count):
            return bool(count[index]) if index is not None else any(count[2:])
        zeros = [selected(z) for z,_ in paired]
        mids = [selected(m) for _,m in paired]
        result = summarize(zeros,mids)
        print(label,"配对四类、命中总数、最长连续命中",result,flush=True)
        if index is None:
            assert result == ([0,65,54,905],(65,54),(2,3))
    print("仅结点可见六味，附加分解",summarize(*zip(*nodal,strict=True)))


if __name__ == "__main__":
    verify()
