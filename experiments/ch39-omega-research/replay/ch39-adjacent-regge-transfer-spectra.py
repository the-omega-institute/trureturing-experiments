"""以第35枚完整标量壳的28胞读数，给两个相邻实际正零点的24胞预报。"""
from pathlib import Path
from runpy import run_path
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
square = run_path(str(ROOT/"ch39-actual-clock-square-roots.py"))
regge = run_path(str(ROOT/"ch39-native-regge-scaling-shell-force.py"))
small = regge["previous"]
CHARGES = square["charged"]["charges"]


def shapes():
    p,r,w = regge["geometry"]()
    data = [(small["p"],small["r"],21), (p,r,18)]
    return [([int(v) for v in (p-r).coeffs()][::-1], [int(v) for v in r.coeffs()][::-1], c)
            for p,r,c in data]


def value(poly,x):
    v = arb(0)
    for c in poly:
        v = v*x+c
    return v


def one_mode(shape,x):
    delta,den,_ = shape
    return (value(delta,x)/value(den,x)).log1p()/2


def weight(shape, levels, scale, tail):
    light = sum(m*one_mode(shape,scale*v) for v,m in levels)
    rest = shape[2]*65*tail/scale.lower()**6
    return light+arb(0).union(rest.upper())


def bracket(f,y):
    # 不同相位的真实能量与校准值均落入包围；仅已严格分类的端点可缩进。
    ends = []
    for low in (True,False):
        a,b = arb(1)/256,arb(256)
        assert f(a)>y and f(b)<y
        for _ in range(48):
            m=(a+b)/2
            t=f(m)
            if (t>y if low else not t<y):
                a=m
            else:
                b=m
        ends.append(a if low else b)
    assert ends[0]<ends[1]
    return ends[0].union(ends[1])


def tower_boxes(model, zero, radius):
    center = model["phases"](zero.imag)
    degrees = [0]*19
    for i,j,d,_ in model["edges"]:
        if d in square["keys"]:
            degrees[i]+=1
            degrees[j]+=1
    return [v for charge in CHARGES for v in
            square["squared_levels"](model,center,radius,degrees,charge)]


def bounds(name,box):
    print(name,box.lower().str(17),box.upper().str(17), flush=True)


def verify():
    ctx.prec=384
    polys=shapes()
    refzero=acb.zeta_zero(35)
    assert refzero.real==arb(1)/2
    model,reference=square["geometry"](refzero.imag)
    assert CHARGES==(1,-4,6,2,-3) and len(model["edges"])==135 and len(model["sites"])==19
    ref=[1024*(2*w).exp() for row in reference for w in row]
    assert len(ref)==45 and min(ref)>0
    # 每座荷线塔的端点值空间为19维，下面第10至19项皆有20000的统一下界。
    dirichlet = arb.pi()**2/max(model["rho"]*model["theta"](d) for _,_,d,_ in model["edges"])
    tail = 10/arb(20000)**6+135*(arb(12)/11)/dirichlet**6
    bounds("每座塔Σ_{j>9} E_j^-6 上界",tail)
    calibration=weight(polys[1],[(x,13) for x in ref],arb(1),tail)
    bounds("参考塔13份且五荷全部标量化的28胞校准",calibration)
    calibration_band=arb(".065054").union(arb(".065057"))
    assert calibration_band.contains(calibration)
    hits=[]
    fixed=[]
    band_results=[]
    towers=[]
    for n in (48067,48068):
        zero=acb.zeta_zero(n)
        assert zero.real==arb(1)/2
        targets=tower_boxes(model,zero,arb("1e-8"))
        assert len(targets)==45 and min(targets)>0
        levels=[(x,1) for x in ref]+[(x,12) for x in targets]
        assert sum(m for x,m in levels)==585
        towers.append(levels)
        def phi28(scale):
            return weight(polys[1],levels,scale,tail)
        s=bracket(phi28,calibration)
        prediction=weight(polys[0],levels,s,tail)
        s_band=bracket(phi28,calibration_band)
        band_results.append(weight(polys[0],levels,s_band,tail))
        fixed_scale=arb(".99999").union(arb("1.00001"))
        at_one=weight(polys[0],levels,fixed_scale,tail)
        fixed.append(at_one)
        hits.append(prediction)
        print(n,flush=True)
        for title,v in (("28胞校准确定 s",s),("消尺度的24胞读数",prediction),
                        ("近1共同尺度24胞读数",at_one),
                        ("s=1的28胞读数",phi28(arb(1))),("校准容差内24胞读数",band_results[-1])):
            bounds(title,v)
    assert hits[0]-hits[1] > arb(".00042156")
    assert fixed[1]-fixed[0] > arb(".00025467")
    assert band_results[0] > band_results[1]
    bounds("给定校准容差的右减左",band_results[1]-band_results[0])
    bounds("同标定下右零点减左零点",hits[1]-hits[0])
    bounds("共同近一尺度下右零点减左零点",fixed[1]-fixed[0])
    def difference(scale):
        left,right = [weight(polys[0],t,scale,tail) for t in towers]
        return right-left
    lo,hi=arb(".4"),arb(".8")
    assert difference(lo)<0<difference(hi)
    for _ in range(18):
        mid=(lo+hi)/2
        delta=difference(mid)
        if delta<0:
            lo=mid
        elif delta>0:
            hi=mid
        else:
            break
    assert difference(lo)<0<difference(hi)
    bounds("两谱取同一尺度时24胞差额过零区间",lo.union(hi))
    bounds("左端差",difference(lo))
    bounds("右端差",difference(hi))


if __name__=="__main__":
    verify()
