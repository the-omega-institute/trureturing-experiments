"""认证两个实际零点生成的十九站传播代数及固定规范纤维的重数限制。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat,ctx

ROOT = Path(__file__).resolve().parent


def load(name):
    return run_path(str(ROOT/f"ch39-{name}.py"))


def commutator_rank_certificate(blocks):
    n = blocks[0].nrows()
    cols = [(k,l) for k in range(n) for l in range(n) if (k,l)!=(n-1,n-1)]
    rows = []
    for block in blocks:
        for i in range(n):
            for j in range(n):
                rows.append([(block[i,k] if l==j else 0)-(block[l,j] if i==k else 0) for k,l in cols])
    entries = acb_mat(rows)
    gram = entries.conjugate().transpose()*entries
    det = gram.det().real
    print("扇区维数、列数、Gram 行列式",n,len(cols),det.str(11),flush=True)
    return det


def verify():
    graph = load("three-ray-chiral-boundary")
    shell = load("shell-weak-extra-states")
    ctx.prec = 384
    nums = (2345698,2346228)
    blocks = [shell["sector_matrices"](graph,n)[1] for n in nums]
    # 第一算子的所有本征值简单且跨扇区严格分离。
    _,spectrum = shell["sector_spectrum"](graph,nums[0])
    ordered = sorted(spectrum.values(),key=lambda a:float(a.mid()))
    assert all(a<b for a,b in zip(ordered,ordered[1:]))
    assert [b.nrows() for b in blocks[0].values()]==[7,6,6]
    for k in range(3):
        det = commutator_rank_certificate([m[k] for m in blocks])
        assert det>0


if __name__=="__main__":
    verify()
