"""直接从两个手征子空间认证等幅站点桥，无需选用固定的上下手征坐标图。"""

import csv
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat, ctx


replay = Path(__file__).resolve().parent
kernel = run_path(str(replay/"ch39-weyl-full-clock-endpoint.py"))


def minor(matrix, rows, columns):
    return acb_mat([[matrix[i,j] for j in columns] for i in rows])


def evaluate(point, left, free, axes, irows, jrows, mass):
    p, dp = kernel["evaluate"](point,left,axes,13,spectral_projection=True)
    f, df = kernel["evaluate"](point,free,axes,13,spectral_projection=True)
    assert abs(minor(p,irows,irows).det()) > 0 and abs(minor(f,jrows,jrows).det()) > 0
    metric = acb_mat([[int(i==j)*(2/mass if i<4 else mass/2) for j in range(8)] for i in range(8)])
    block = minor(f*metric*p,jrows,irows)
    deriv = [minor(a*metric*p+f*metric*b,jrows,irows) for a,b in zip(df,dp)]
    det = block.det()
    jac = [kernel["determinant_derivative"](block,d) for d in deriv]
    return arb_mat([[det.real],[det.imag]]),arb_mat([[x.real for x in jac],[x.imag for x in jac]])


def verify():
    ctx.prec = 768
    with (replay/"ch39-weyl-onsite-projectors.csv").open() as source:
        rows = list(csv.DictReader(source))
    assert [int(row["zero"]) for row in rows] == list(range(35,59))
    assert all(row["mass"]=="2" for row in rows)
    free = kernel["transport"](None)
    rates = []
    for row in rows:
        index = int(row["zero"])
        left = kernel["transport"](index)
        axes = [int(row[k]) for k in ("axis1","axis2")]
        irows,jrows = [list(map(int,row[k])) for k in ("left_rows","free_rows")]
        point = [arb(row[f"k{i}"]) for i in range(1,5)]
        mass = arb(row["mass"])
        args = left,free,axes,irows,jrows,mass
        value,jac = evaluate(point,*args)
        inverse = arb_mat([[x.mid() for x in r] for r in jac.inv().tolist()])
        radius = arb(10)**(-int(row["radius_exponent"]))
        box = [x+arb(0,radius.upper()) if i in axes else x for i,x in enumerate(point)]
        _,dj = evaluate(box,*args)
        rate = kernel["norm"](arb_mat([[1,0],[0,1]])-inverse*dj)
        shift = kernel["norm"](inverse*value)
        assert rate<1 and shift+radius*rate<radius
        rates.append(rate)
    print("按两个手征子空间直接认证",len(rows),"个端点，最大收缩率上界",max(rates).str(8))


if __name__ == "__main__":
    verify()
