"""六处精确驻定对全部四次局域制备在第 4725 枚的读数约束。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat, fmpq

poly = run_path(str(Path(__file__).with_name("ch39-four-resolvent-local-polynomial.py")))
source = poly["source"]
denominator = 10**8
# 前六个分量按训练高度次序，最后一项乘新高度的 Gram 矩阵。
upper = (-875096,39041045,-129471968,155788484,-50672987,86041259,-denominator)
lower = (826942,-36377501,120058657,-143007738,42467195,-83816905,denominator)


def positive(matrix):
    for k in range(1,6):
        assert arb_mat([[matrix[i,j] for j in range(k)] for i in range(k)]).det() > 0


def verify():
    model = source["pair"]["charged"]["equal"]["shell"]()[0]
    heights = (*poly["coherence"]["heights"],4725)
    rows = source["pair"]["matched_rows"](heights,refine=True,radius_text="1e-12")
    grams, scales, norms = [], [], []
    identity = acb_mat(19,19)
    for i in range(19):
        identity[i,i] = 1
    for h,(w,parts) in zip(heights,rows):
        force, _ = source["ball"]["radial_force_and_slope"](parts)
        assert force > 0
        scales.append(25/((1+5*w)**16*force**2))
        moment = source["inverse_moment"](model,h,-4,6)
        grams.append(poly["gram_matrix"](model,h,moment))
        norms.append(poly["gram_matrix"](model,h,identity))
    for weights in (lower,upper):
        positive(sum((G*(s*y).lower() for G,s,y in zip(grams,scales,weights)),arb_mat(5,5)))
    lo = -fmpq(sum(lower[:-1]),denominator)
    hi = fmpq(sum(upper[:-1]),denominator)
    assert arb(".99849") < lo < hi < arb(".99851")
    eta = arb(".000002")
    for G in norms[1:]:
        positive(G-(1-eta)*norms[0])
        positive((1+eta)*norms[0]-G)
    # 定迹后，原线性关系中的第 h 个平方速度比须乘以该高度相对参考的迹比。
    lo = (lo-eta*sum(map(abs,lower[:-1]))/denominator)/(1+eta)
    hi = (hi+eta*sum(map(abs,upper[:-1]))/denominator)/(1-eta)
    assert lo > arb(".99847") and hi < arb(".99853")
    print("第4725枚全部六点精确四次源的平方速度比在 (0.99849,0.99851)，另行定迹后在 (0.99847,0.99853)")


if __name__ == "__main__":
    verify()
