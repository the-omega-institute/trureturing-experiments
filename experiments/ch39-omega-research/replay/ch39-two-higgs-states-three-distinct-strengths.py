"""对七个非零共有动量格中的任意二态希格斯制备，核对右手响应的两块行列式。"""
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
spin = run_path(str(ROOT/"ch39-eight-gauge-hits-right-spin-spectrum.py"))
cells, src = spin["cells"], spin["src"]


def unit_line(projector):
    i = max(range(projector.nrows()), key=lambda j: float(projector[j,j].real.mid()))
    norm = projector[i,i].real.sqrt()
    assert norm > 0
    return [projector[j,i]/norm for j in range(projector.nrows())]


def close(x):
    return x.contains(0) and abs(x)<arb("1e-29")


def verify():
    ctx.prec = 288
    n = 12546
    h = cells["phase_cells"]["prime"]["bracket"](n)
    a,b = cells["phase_cells"]["encode"](cells["fiber"]["shell"],h)
    angles = [(2*j+1)*arb.pi()/2**24 for j in (a,b)]
    k=(6,0,7,0)
    pair=[k,tuple(-v%13 for v in k)]
    trig=[(2*arb.pi()*j/13).sin_cos() for j in range(13)]
    fields=list(cells["fiber"]["grid"]["words"](arb(1),*angles))
    colors = [unit_line(spin["color_projection"](w,fields,trig)) for w in pair]
    shifts=sorted({tuple((f-h)%13 for f,h in zip(v,w)) for v in pair for w in pair})
    rows=[]
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),angles))):
        terms=src["noncommuting_terms"](arb(1))
        for f in pair:
            left=unit_line(spin["lowest_projector"](src["at_fiber"](f,terms)[0]))
            for h,color in zip(pair,colors):
                p=tuple((i-j)%13 for i,j in zip(f,h))
                row=[acb(0) for _ in range(2*len(shifts))]
                for i in range(2):
                    row[2*shifts.index(p)+i]=sum(left[2*i+c].conjugate()*color[c] for c in range(2))
                rows.append(row)
    vertex=acb_mat(rows)
    gram=vertex*src["adj"](vertex)
    b=gram[0,0].real
    weights=[b,1-b,1-b,b]
    assert arb(".96")<b<arb(".98")
    for i in range(4):
        for j in range(4):
            assert close(gram[i,j]-(weights[i] if i==j else 0))
    # 从原顶角的四条行向量直接算三种制备，并与两块的解析特征多项式比较。
    preparations = (
        ("coherent", arb(3)/5, acb(1,1)/5),
        ("three", b, acb(0)),
        ("pure", arb(1)/2, acb(0,arb(1)/2)),
    )
    for tag, a, c in preparations:
        rho=acb_mat([[a,c],[c.conjugate(),1-a]])
        raw=acb_mat(4,4)
        for i in range(4):
            for j in range(4):
                if i//2==j//2:
                    raw[i,j]=rho[i%2,j%2]
        normal=src["adj"](vertex)*raw*vertex
        p=b*(1-b)*rho.det().real
        t=a*b+(1-a)*(1-b)
        poly=normal.charpoly()
        # det(sI-B)=s²(s²-ts+p)(s²-(1-t)s+p)。
        expected=[0,0,p*p,-p,t*(1-t)+2*p,-1,1]
        assert all(close(z-v) for z,v in zip(poly.coeffs(),expected,strict=True))
        if tag == "three":
            eigen=[(1-b)**2,b*(1-b),b**2]
            assert close(eigen[1]**2-eigen[0]*eigen[2])
            assert 0 < eigen[0] < eigen[1] < eigen[2]
            print("12546 格心零动量占比", b.str(12))
            print("12546 格心：产生三档时的三个相对平方强度",*[x.str(12) for x in eigen])
    low=arb("105.65")**2/(arb(".5111")*arb("1777.1"))
    assert low>arb("12.2891") and low.sqrt().sqrt()>arb("1.8723")
    print("带电轻子保守质量窗的非等比率下界与乘性误差下界",low.lower().str(12),low.sqrt().sqrt().lower().str(12))


if __name__=="__main__":
    verify()
