"""借同一规范环的行列式线读取外尔和希格斯分块，全程只测实期望。"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from flint import arb,ctx,fmpq_mat


def verify(sterile):
    ctx.prec = 160
    fields = run_path(str(Path(__file__).with_name("ch39-weyl-higgs-cyclic-readout.py")))
    weights = fields["columns"]((3,3),(-2,-2,-2))+(([0],) if sterile else ())
    charges = [block[0] for block in weights]
    assert all(all(t==q for t in block) for q,block in zip(charges,weights,strict=True))
    rows = [(0,0),(1,-1),(2,-1),(2,1),(3,-1),(3,2)]+([(1,0)] if sterile else [])
    spins = [0,0,0,F(-1,2),1,F(-1,2)]+([1] if sterile else [])
    haar = []
    for j,m in rows:
        row = []
        for col,q in enumerate(charges):
            if j==0:
                value = F(1)
            elif j*q+6*m!=0:
                value = F(0)
            elif j==3 and col in (1,2):
                value = F(1,3)
            else:
                value = F(spins[col])
            row.append(str(value))
        haar.append(row)
    base = fmpq_mat(haar)
    assert base.nrows()==base.ncols() and base.det()!=0
    inv = base.inv()
    # 首行是恒等元插入，其扰动严格为零；其余逐项界 δ。
    factor = max(sum(abs(inv[i,j]) for j in range(1,len(rows))) for i in range(len(rows)))
    beta = arb(1)/10
    delta = beta*(beta/2).exp()/arb(90).sqrt()
    bound = len(rows)*arb(str(factor))*delta
    assert bound<1 and 2*delta<arb(1)/2
    print("含无荷态、Haar 归一化行列式、相对扰动无穷范数上界、H/L 差读数的转移斜率下界",
          sterile,base.det(),bound.str(10),(1-4*delta).str(10))


if __name__=="__main__":
    verify(False)
    verify(True)
