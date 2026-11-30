"""认证开相位盒中一个非零动量的谱连续扫过正长度区间，以检验解析精确平台。"""
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

import sympy as sp
from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
matter = run_path(str(ROOT/"ch39-eight-gauge-hit-yukawa-cells.py"))
source = matter["src"]
P = (0, 1, 0, 0)


def check_embeddings():
    j = sp.Matrix([[0,1],[-1,0]])
    conjugator = sp.kronecker_product(j,j)
    v1 = sp.kronecker_product(sp.eye(2),sp.Matrix([1,0]))
    v2 = sp.kronecker_product(sp.eye(2),sp.Matrix([0,1]))
    assert conjugator*v1 == -v2*j
    assert v1*v1.H+v2*v2.H == sp.eye(4)


def verify():
    check_embeddings()
    ctx.prec = 256
    alpha,beta = [(2*k+1)*arb.pi()/2**24 for k in (16491493,154265)]
    r = arb(1)/2000
    native = source["ground"]["regge"]["native"]
    with patch.dict(native,{"a":alpha,"b":beta}):
        terms = source["noncommuting_terms"](arb(1))
        hw = matter["kernel_at"](P,terms)
        _,_,gap = matter["residual_blocks"](hw,source)
        assert gap-16*r > arb("3.274")
    records = []
    for direction in (-1,1):
        with patch.dict(native,{"a":alpha+direction*r,"b":beta}):
            terms = source["noncommuting_terms"](arb(1))
            block = source["at_fiber"](P,terms)[0]
            roots = block.eig(multiple=True)
            assert len(roots)==4 and all(z.imag.contains(0) for z in roots)
            values = sorted((z.real for z in roots),key=lambda u:float(u.mid()))
            assert all(a<b for a,b in zip(values,values[1:]))
            trace=block.trace()
            assert trace.imag.contains(0)
            records.append((values[0],trace.real))
    left,right = records
    assert left[0]>arb(".0375019") and right[0]<arb(".0374645")
    assert left[1]-right[1]>arb(".00017449")
    print("核隙整段下界", (gap-16*r).lower().str(16))
    for name,(bottom,trace) in zip(("左端","右端"),records):
        print(name,"最低特征值及迹",bottom.str(18),trace.str(18))


if __name__=="__main__":
    verify()
