"""五种场的热时间均值相等时，认证两高度裸规范迹配平的最小场间倍率。"""
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

weyl = run_path(str(Path(__file__).with_name("ch39-charged-weyl-spectral-order.py")))
SIGNS = (weyl["COLOR_WEAK"], weyl["HYPERCHARGE"])
INPUTS = (2346276,2346290)
DUAL = """
-0.04674807420960379 0.02437594756973109 0.002028545121395441 -0.0020266031028691803
0.02237018793831109 -0.33241888646533935 -0.04325403429330264 0.029823319668746948
-0.31372169955759904 -0.5559549210243054 -0.466515964101494 0.5558317622328618 0.46515842973924687
"""
ATOMS = (
    (".214005","01110"), (".01","10100"), (".012046","00001"), (".01","10110"),
    (".013489","01001"), (".028282","10000"), (".01","00110"), (".01332","01001"),
    (".014538","01000"), (".214005","00111"), (".014604","01010"),
    (".203678","00101"), (".214005","00110"),
)


def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))


@cache
def spectra(index):
    levels = weyl["charged_spectra"](index)
    assert len(levels)==5 and all(len(band)==19 and all(0<z<36 for z in band) for band in levels)
    return levels


def heat(index,t,order=0):
    return [sum((-z)**order*(-t*z).exp() for z in band) for band in spectra(index)]


def certify_lower():
    r,start = arb("18.769"), arb(".01")
    dual = list(map(arb,DUAL.split()))
    offsets = [z-arb("3e-10") for z in dual[:5]]
    slopes = [-sum(dual[5:9]),*dual[5:9]]
    assert sum(offsets)>arb("1.81696e-9")
    coeff = [[dual[9+2*i]*SIGNS[0][j]+dual[10+2*i]*SIGNS[1][j] for j in range(5)]
             for i in range(2)]

    def certify(left,right,depth):
        mid,rad = (left+right)/2,(right-left)/2
        jets = []
        for n in range(5):
            traces = [heat(i,mid,n) for i in INPUTS]
            jets.append([sum(coeff[i][j]*traces[i][j] for i in range(2)) for j in range(5)])
        jets[0] = [z+a+b*(mid-start) for z,a,b in zip(jets[0],offsets,slopes)]
        jets[1] = [z+b for z,b in zip(jets[1],slopes)]
        remainder = [19*sum(abs(coeff[i][j]) for i in range(2))*36**5*rad**5/factorial(5)
                     for j in range(5)]
        ranges = [jets[0][j]+arb(0, remainder[j]+sum(abs(jets[n][j])*rad**n/factorial(n)
                                                      for n in range(1,5))) for j in range(5)]
        # 在整段已知符号的分量只须检查使线性函数最大的那个端点。
        ends = [(r,) if g>0 else (arb(1),) if g<0 else (arb(1),r) for g in ranges]
        for v in product(*ends):
            bound = (dot(v,jets[0])+dot(v,remainder)
                     +sum(abs(dot(v,jets[n]))*rad**n/factorial(n) for n in range(1,5)))
            if not bound < 0:
                assert depth<30
                return certify(left,mid,depth+1)+certify(mid,right,depth+1)
        return 1

    count = certify(start,arb(".214005"),0)
    print("下界对偶常数与覆盖的连续子区间数",sum(offsets).str(13),count)


def certify_upper():
    ratio = arb("18.771")
    masks = [[ratio if bit=="1" else arb(1) for bit in mask] for _,mask in ATOMS]
    columns = []
    for (raw,_),mask in zip(ATOMS,masks):
        t = arb(raw)
        col = mask+[(t-arb(".01"))*(mask[j]-mask[0]) for j in range(1,5)]
        for i in INPUTS:
            weighted = [a*b for a,b in zip(mask,heat(i,t))]
            col.extend(dot(weighted,sign) for sign in SIGNS)
        columns.append(col)
    system = arb_mat([list(row) for row in zip(*columns)])
    solution = system.solve(arb_mat([[1]]*5+[[0]]*8))
    assert all(c>arb("3.8936e-5") for c in solution)
    mean = sum(arb(t)*mask[0]*solution[j,0] for j,((t,_),mask) in enumerate(zip(ATOMS,masks)))
    print("正原子列数与共同热时间均值",len(ATOMS),mean.str(14))
    return [[solution[i,0]*v for v in mask] for i,mask in enumerate(masks)]


def remaining_heights(measures):
    # 固定两行的正解，然后枚举原有二十四枚中其余全部输入。
    signs = []
    errors = []
    for i in range(2346268,2346315,2):
        values = [arb(0) for _ in range(5)]
        for (t,_),masses in zip(ATOMS,measures):
            values = [x+m*y for x,m,y in zip(values,masses,heat(i,arb(t)))]
        residual = [dot(values,sign) for sign in SIGNS]
        if i in INPUTS:
            assert all(z.contains(0) for z in residual)
            continue
        assert all(not z.contains(0) for z in residual)
        signs.append(tuple(1 if z>0 else -1 for z in residual))
        errors.append(max(abs(z) for z in residual))
    print("其余各高度的严格符号计数",{s:signs.count(s) for s in sorted(set(signs))})
    print("其余 22 枚的最小最坏绝对迹差",min(errors).str(14))


if __name__=="__main__":
    ctx.prec = 320
    certify_lower()
    remaining_heights(certify_upper())
