"""用模十三有限傅里叶核固定全部接线，检验原十九站的一切非负非增谱读数。"""
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

ports = run_path(str(Path(__file__).with_name("ch39-prime-cubic-site-orbits.py")))
inv, joint = ports["inv"],ports["joint"]
dag = lambda A:A.conjugate().transpose()


def polar(A):
    values,Q = (dag(A)*A).eig(right=True,algorithm="rump")
    assert all(z.imag.contains(0) and z.real>arb(".13") for z in values)
    D = acb_mat(3,3)
    for j,z in enumerate(values):
        D[j,j] = 1/z.real.sqrt()
    return A*Q*D*Q.inv()


def spectra_at(heights, *, shared_character=False, common_window=False):
    model = inv["pair"]["charged"]["equal"]["shell"]()[0]
    table = inv["band_table"](model)
    char = {pow(2,k,13):k%3 for k in range(12)}
    src = [[] for _ in range(3)]
    for j,axis in enumerate(table):
        for k,band in enumerate(axis,1):
            for n,(g,b) in band.items():
                src[char[n%13]].append(((724 if j==0 else 804,k,n),g,b))
    basis = ports["rot"]["sectors"](model["sites"])
    low = [acb_mat([[V[i,j] for j in range(3)] for i in range(9)]) for V in basis]
    full = model["matrix"](0,model["phases"](acb.zeta_zero(35).imag))
    spectrum = []
    for sector,V in enumerate(basis):
        values,Q = (dag(V)*full*V).eig(right=True,algorithm="rump")
        for j,z in enumerate(values):
            assert z.imag.contains(0)
            norm = sum(abs(Q[i,j])**2 for i in range(Q.nrows())).sqrt()
            bra = acb_mat([[Q[i,j].conjugate()/norm for i in range(3)]])
            spectrum.append((z.real,sector,bra))
    spectrum.sort(key=lambda row:float(row[0].mid()))
    assert len(spectrum)==19 and all(a[0]<b[0] for a,b in zip(spectrum,spectrum[1:]))
    times = {h:acb.zeta_zero(h).imag for h in heights}
    roots = [acb(0,2*arb.pi()*k/13).exp() for k in range(13)]
    for perm in permutations(range(3)):
        maps = []
        for V,terms in zip(low,src):
            A = acb_mat([[roots[sum(x[i]*label[perm[i]] for i in range(3))%13]
                          for label,_,_ in terms] for x in model["sites"][:9]])
            maps.append(polar(dag(V)*A))
        cumulative, layers = {}, {}
        for h,T in times.items():
            total,values = arb(0),[]
            levels = []
            for _,sector,bra in spectrum:
                row = bra*maps[sector]
                terms = src[sector]
                weight = arb(0)
                groups = (None,) if shared_character else {label[2] for label,_,_ in terms}
                for n in groups:
                    rays = [(g,row[0,i]*b*acb(0,T*g).exp()) for i,(label,g,b) in enumerate(terms)
                            if n is None or label[2]==n]
                    if common_window:
                        for i,(g,z) in enumerate(rays):
                            weight += abs(z)**2
                            for f,v in rays[:i]:
                                weight += 2*(z*v.conjugate()).real*window_overlap(g-f)
                    else:
                        weight += abs(sum(z for _,z in rays))**2
                assert weight>0
                levels.append(weight)
                total += weight
                values.append(total)
            cumulative[h] = values
            layers[h] = levels
        yield perm,cumulative,layers


def window_overlap(gap):
    win = inv["gw"]["window"]
    d = abs(gap)
    if d.contains(0):
        assert d<2*win["a"]
        # 内段密度随 |gap| 减小而增加，在零处等于 f0。
        right = d.upper()
        if right.is_zero():
            return arb(1)
        return (win["density"](right,True)/win["f0"]).union(arb(1))
    if d>win["B"]:
        return arb(0)
    assert d<win["B"] and (d<2*win["a"] or d>2*win["a"])
    return win["density"](d,d<2*win["a"])/win["f0"]


def verify():
    heights = [36,*joint["gw"]["returns"]["expected_ratios"]]
    best = {h:[] for h in heights[1:]}
    unrestricted = {h:[] for h in heights[1:]}
    for _,cumulative,layers in spectra_at(heights):
        for h in best:
            best[h].extend(v/base for v,base in zip(cumulative[h],cumulative[36]))
            ratios = [v/base for v,base in zip(layers[h],layers[36])]
            assert all(ratios[5]>v for i,v in enumerate(ratios) if i!=5)
            unrestricted[h].append(ratios[5])
    for h,(lo,hi) in zip(best,(("1.01910","1.01912"),("1.00838","1.00840"),("1.01805","1.01807"))):
        maximum = max(v.lower() for v in best[h]).union(max(v.upper() for v in best[h]))
        ratio = joint["gw"]["returns"]["expected_ratios"][h][1]
        needed = 1/arb(ratio,arb(".000001"))**2
        assert arb(lo)<maximum<arb(hi)<needed
        print(h,"任意坐标配对和非负非增谱权的最大倍率",maximum.str(9),"所需",needed.str(8))
        peak = max(v.lower() for v in unrestricted[h]).union(max(v.upper() for v in unrestricted[h]))
        expected = {5457:"1.165744",6447:"1.50236",7975:"1.25159"}
        assert abs(peak-arb(expected[h]))<arb(".00001")
        assert (peak<needed) if h==5457 else (peak>needed)
        print("放开单调性的第六层最高倍率",peak.str(9))


if __name__ == "__main__":
    verify()
