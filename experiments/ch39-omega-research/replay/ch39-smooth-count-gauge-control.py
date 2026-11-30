"""以 Riemann–von Mangoldt 平滑计数中点高度替换实际零点，控制参考塔和目标塔。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

decade = run_path(str(Path(__file__).with_name("ch39-charged-unification-decade.py")))
charged = decade["charged"]


def smooth(h):
    def discrepancy(t):
        theta = acb(arb(1)/4,t/2).lgamma().imag-t*arb.pi().log()/2
        return theta-(arb(h)-arb(3)/2)*arb.pi()
    def derivative(t):
        return (acb(arb(1)/4,t/2).digamma().real-arb.pi().log())/2
    # 渐近式仅用于寻找小盒，盒端变号与完整导数认证真实的平滑高度。
    y = arb(h)-arb(11)/8
    t = 2*arb.pi()*y/(y/arb(1).exp()).lambertw()
    for _ in range(3):
        t = (t-discrepancy(t)/derivative(t)).mid()
    radius = arb("1e-30")
    assert discrepancy(t-radius)<0<discrepancy(t+radius) and derivative(t+arb(0,radius))>0
    return t+arb(0,radius)


def verify():
    ctx.prec = 384
    model = charged["equal"]["shell"]()[0]
    logs = {}
    seeds = {
        (36,"实","实"):("-.4309725","28.6365238"),(36,"实","均"):("-.419172115","28.4981632"),
        (36,"均","实"):("-.4301836025","28.635284151"),(36,"均","均"):("-.418377429","28.496281495"),
        (8359,"实","实"):("-.4206680640","28.51197158"),(8359,"均","实"):("-.4198743586","28.510178009"),
        (9931,"实","实"):("-.4185542352","28.487846637"),(9931,"均","实"):("-.4177590591","28.485925648")}
    actual_scale = smooth_scale = None
    for h in (35,36,8359,9931):
        actual,control = acb.zeta_zero(h).imag,smooth(h)
        lo,hi = {35:("-.349","-.348"),36:("-.0751","-.0750"),8359:("-.1900","-.1899"),
                 9931:(".2130",".2131")}[h]
        assert arb(lo)<actual-control<arb(hi)
        for mode,t in (("实",actual),("均",control)):
            logs[h,mode] = charged["phase_spectra"](model,model["phases"](t),radius_text="1e-12")
        if h==35:
            continue
        for base in ("实","均"):
            for target in ("实","均"):
                tables = [r+12*v for r,v in zip(logs[35,base],logs[h,target])]
                seed = seeds.get((h,base,target))
                box = decade["branches"]["root_box"](tables,*seed,117,refine=True) if seed else None
                # 分类器需要原局部盒，细化的小盒仅用于记录能标。
                coarse = (arb(seed[0])+arb(0,arb("2e-6")),arb(seed[1])+arb(0,arb("1e-4"))) if seed else None
                _,inside = decade["classify"](tables,coarse)
                assert bool(inside)==bool(seed)
                if box:
                    scale = 1000*box[1].exp()
                    if h==36 and base=="实":
                        if target=="实":
                            actual_scale = scale
                        else:
                            smooth_scale = scale
                    print(h,base,target,"唯一能标 GeV",scale.str(9),flush=True)
                else:
                    print(h,base,target,"全高能矩形无根",flush=True)
    assert arb(".870")<smooth_scale/actual_scale<arb(".872")
    print("固定实际参考塔，第36枚平滑/实际能标比",(smooth_scale/actual_scale).str(9))


if __name__ == "__main__":
    verify()
