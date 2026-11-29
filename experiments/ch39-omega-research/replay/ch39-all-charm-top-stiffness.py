"""五窗共同约束全部粲顶低内频拟合的结点刚度和欧氏相位响应。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def verify():
    root = Path(__file__).resolve().parent
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    branch_data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    feasible = run_path(str(root/"ch39-integer-ring-load.py"))["feasible"]
    y = [arb(v)+arb(0,arb(w)) for v,w in zip(physical["CENTERS"][:6],physical["WIDTHS"][:6],strict=True)]
    assert sum((v/y[2])**2 for i,v in enumerate(y) if i!=2) < arb(".01")
    ratio = (y[1]/y[2])**2
    eps, ref = arb(".005"), arb("11089.75")
    scale = 10**12

    def floor(x):
        return int((scale*x).lower().floor().unique_fmpz())

    prefixes = [((),())]
    for n in (11431,11432,11429,11433,11430):
        h = acb.zeta_zero(n).imag
        lo, hi = h-eps,h+eps
        bands = None
        for k in range(64):
            t = (lo+eps*k/32).union(lo+eps*(k+1)/32)
            c,s,labels = branch_data(modes,t)
            assert not s.contains(0)
            values = [t*(lam-c)/(s*ref) for lam in labels]
            if n in (11431,11432):
                sign = -1 if n==11431 else 1
                assert all(sign*v>0 for v in values)
            bands = values if bands is None else [a.union(b) for a,b in zip(bands,values,strict=True)]

        a_lo, a_hi = (lo-ref)*(lo+ref)/ref, (hi-ref)*(hi+ref)/ref
        flavors = (0,) if n==11431 else (1,) if n==11432 else (0,1)
        strips = []
        for flavor in flavors:
            relative = ratio if flavor==0 else arb(1)
            w_lo = -relative*lo**2/((lo-300)*(lo+300))
            w_hi = -relative
            for label,band in enumerate(bands):
                lower = tuple(floor(x) for x in (band,a_lo,w_lo))
                upper = tuple(-floor(-x) for x in (band,a_hi,w_hi))
                strips.append(((lower,upper),(flavor,label)))
        prefixes = [((*prev,strip),(*ids,tag)) for prev,ids in prefixes for strip,tag in strips
                    if feasible((*prev,strip))]
        print(n,"剩余分支前缀",len(prefixes))
    expected = {((0,k),(1,6),(1,0),(1,1),(0,4)) for k in (5,6)}
    assert {tags for _,tags in prefixes}==expected
    for strips,tags in prefixes:
        swapped = [((c,b,a),(f,e,d)) for (c,a,b),(f,d,e) in strips]
        mass_floor = 20157 if tags[0][1] == 5 else 10531
        assert not feasible(swapped,weight_max=(mass_floor,1000000))
        assert not feasible(swapped,weight_min=(22679,1000000))
        assert not feasible(strips,weight_max=(2464,1000))
        assert not feasible(strips,weight_min=(2516,1000))
        # K ≥ ref*[L0 + (ref+L1)*m + L2*(w_top/ref)].
        c,a,b = (arb(v)/scale for v in strips[0][0])
        assert ref+a>0 and b<0
        spring = ref*(c+(ref+a)*(arb(mass_floor)/1000000)+b*arb("2.516"))
        assert spring>1271000
    assert ref*arb("2.516")<27902
    # 欧氏上界只使用已证统一常数，允许内部频率在区间内重新分配。
    length = arb("5.8154")
    theta = run_path(str(root/"ch39-arc-relative-determinant.py"))["theta"]
    assert 2*arb.pi()+theta(244)-theta(804)>length
    peak = 16/(arb(2).exp()*length**2*1271000**2)
    pref = 96*27902*arb("1.01")/(1271000*(1-peak)**3)
    assert pref*peak**2 < arb("3.345e-27")
    assert pref*16/1271000**4*6/(2*length)**4 < arb("4.280e-27")
    print("所有粲顶解的六味欧氏曲率与积分上界", (pref*peak**2).str(12),
          (pref*16/1271000**4*6/(2*length)**4).str(12))


if __name__ == "__main__":
    verify()
