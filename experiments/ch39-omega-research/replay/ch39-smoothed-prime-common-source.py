"""完整显式公式的公共平滑读数使十一处平方谱力同时匹配的最低阶。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

here = Path(__file__).parent
gw = run_path(str(here/"ch39-smoothed-prime-unification.py"))
heights = (1342,36,1138,1649,2183,236,4725,3539,5457,6447,7975)
dual = (154156,-74146,421797,786892,-295011,517739,-179721,919097,-1000000,-440422,-810499)


def fit_system():
    bands = gw["frequencies"](27)
    ctx.prec = 160
    rates = [arb(1)]*8+[arb(gw["returns"]["expected_ratios"][h][1],arb(".000001"))**2
                         for h in heights[8:]]
    tables = [gw["moments"](h,bands)[0] for h in heights]
    low = sum((gw["toeplitz"](table,26)*(r*y).lower() for table,r,y in zip(tables,rates,dual)),
              acb_mat(27,27))
    assert all(v.real > 0 for v in low.eig(algorithm="rump"))
    assert sum(dual) < 0
    vectors = []
    for line in (here/"ch39-smoothed-prime-27-coefficients.txt").read_text().splitlines():
        pairs = list(map(int,line.split()))
        assert len(pairs)==56
        vectors.append(acb_mat([[acb(re,im)] for re,im in zip(pairs[::2],pairs[1::2])]))
    assert len(vectors)==11
    matrix = []
    for table in tables:
        G = gw["toeplitz"](table,27)
        matrix.append([(v.conjugate().transpose()*G*v)[0,0].real for v in vectors])
    system = arb_mat(matrix)
    return bands,vectors,system,arb_mat([[1/r] for r in rates])


def fit():
    bands,vectors,system,rhs = fit_system()
    weights = system.solve(rhs).entries()
    assert all(w > 0 for w in weights),weights
    return bands,vectors,weights


if __name__ == "__main__":
    _,_,weights = fit()
    print("一个共用的全圆非负读数经平滑后同时补足十一处，最低阶为27。正系数", [v.str(3) for v in weights])
