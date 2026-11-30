"""验证第 12182 枚十九站三读数在完整双角环面上的原像。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

ROOT=Path(__file__).resolve().parent
atlas=run_path(str(ROOT/"ch39-global-schur-two-reading-fibers.py"))


def blocks(matrix, rows, columns):
    return type(matrix)([[matrix[i,j] for j in columns] for i in rows])


def verify():
    model,schur,_=atlas["equal"]["shell"]()
    direct=run_path(str(ROOT/"ch39-arc-relative-determinant.py"))
    ctx.prec=320
    # 旧九站实现实际加载的就是本次十九站构造的同一个源文件与函数。
    assert model["matrix"].__code__==direct["matrix"].__code__
    assert model["sites"]==direct["sites"]
    labels=lambda m:[(i,j,d) for i,j,d,_ in m["edges"]]
    assert labels(model)==labels(direct)
    clocks=Counter((d,j<9) for i,j,d,_ in model["edges"] if d in (724,804))
    assert clocks=={(724,True):6,(804,True):6}
    # 逐项验证两份几何数据的传输因子一致；实质相等由相同生成表达式保证。
    assert model["unit"].__code__==direct["unit"].__code__
    for (_,_,_,u),(_,_,_,v) in zip(model["edges"],direct["edges"]):
        assert (u-v).contains(0) and abs(u-v)<arb("1e-45")
    actual=model["phases"](acb.zeta_zero(12182).imag)
    full=model["matrix"](0,actual)
    heavy=blocks(full,range(9,19),range(9,19))
    assert heavy.det().real>0
    check=heavy.det()*schur(actual).det()/full.det()
    assert abs(check-1)<arb("1e-45") and (check-1).contains(0)
    observed=full.inv()
    reduced=schur(actual).inv()
    for i in (0,1):
        assert abs(observed[i,i]-reduced[i,i])<arb("1e-45")
        assert (observed[i,i]-reduced[i,i]).contains(0)
    pivots=[1/observed[i,i].real for i in (0,1)]
    assert all(p>2 for p in pivots)
    functions=atlas["fourier"](schur,actual,sites=(0,1))
    centers=[]
    wide,narrow=arb(1)/32768,arb("1e-20")
    for x,y in (("3.613084445857","2.582712986373"),("3.033715464488","2.354546004008")):
        xy=[arb(t)/arb.pi() for t in (x,y)]
        for _ in range(3):
            val,jac=atlas["evaluate"](functions[:2],xy)
            step=jac.solve(arb_mat([[v] for v in val]))
            xy=[(u-step[i,0]).mid() for i,u in enumerate(xy)]
        centers.append(xy)
    assert all(wide<u<2-wide for c in centers for u in c)
    assert abs(centers[0][0]-centers[1][0])>2*wide
    atlas["certify_root_boxes"](functions[:2],centers,narrow)
    pair_cover=atlas["cover"](functions[:2],centers,wide)
    p1s=[]
    for center in centers:
        ph={k:acb(0,arb.pi()*(u+arb(0,narrow))).exp() for k,u in zip((724,804),center)}
        p1s.append(1/schur(ph).inv()[1,1].real)
    assert p1s[0].overlaps(pivots[1]) and abs(p1s[1]-pivots[1])>arb(".0076")
    gap=abs(p1s[1]-p1s[0])
    assert gap/2>arb(".0039426818")
    for d,c in zip((724,804),centers[0]):
        angle=actual[d].arg()/arb.pi()
        if angle<0:
            angle+=2
        assert abs(angle-c)<narrow
    # F0 = exp(ΔD)-1，Fi = exp(ΔD) [p_i(target)/p_i-1]。
    # 因此原三个读数各相差 <=1e-8，所用三函数均绝对小于 1.01e-8。
    eps=arb("1e-8")
    tolerance=arb("1.01e-8")
    assert eps.expm1()<tolerance
    assert all(eps.exp()*eps/(v-eps)<tolerance for v in pivots)
    triple_cover=atlas["cover"](functions,[centers[0]],wide,tolerance)
    print("两读数全环面覆盖",dict(pair_cover))
    print("两组相位与第一站枢轴",
          [([ (arb.pi()*u).str(18) for u in c],p.str(18)) for c,p in zip(centers,p1s)])
    print("第一站枢轴差与对称半间距",gap.str(18),(gap/2).str(18))
    print("三读数全环面覆盖、物理读数的统一容差及相位半径",
          dict(triple_cover),eps.str(4),(wide*arb.pi()).str(14))


if __name__=="__main__":
    verify()
