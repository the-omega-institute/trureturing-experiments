"""六个平方谱力对共同正动能的最小最大相对误差与精确驻定所需调制幅度。"""
from pathlib import Path
from runpy import run_path

from flint import arb_mat

ball = run_path(str(Path(__file__).with_name("ch39-four-ball-six-vacuum.py")))
q = ball["q"]


def positive_definite(matrix):
    return (matrix[0,0]>0 and matrix[0,0]*matrix[1,1]-matrix[0,1]**2>0
            and matrix.det()>0)


def verify():
    heights = (1342,36,1138,1649,2183,236)
    rows = ball["pair"]["matched_rows"](heights,refine=True,radius_text="1e-12")
    forces = [ball["radial_force_and_slope"](parts)[0] for _,parts in rows]
    coordinates = ball["normalized_tangent_rows"](rows,forces)
    # 在归一化的三个基切向量上指定 Gram 矩阵。
    gram = arb_mat([[99872062115,84610413649,47552112907],
                    [84610413649,99872059691,87022892339],
                    [47552112907,87022892339,100127940063]])/100000000000
    assert positive_definite(gram)
    ratios = []
    for row in coordinates:
        v = arb_mat([row])
        ratios.append((v*gram*v.transpose())[0,0])
    upper = max(abs(t-1).upper() for t in ratios)
    # 对偶矩阵为正时，每一个正半定 Gram 矩阵同它的迹配对均非负。
    weights = [-407400,11166130,-32306968,35148162,-17349364,3621505]
    dual = arb_mat([[sum(y*r[i]*r[j] for y,r in zip(weights,coordinates))
                     for j in range(3)] for i in range(3)])
    error = max(sum(dual[i,j].rad() for j in range(3)) for i in range(3)).upper()
    safe = dual.mid()
    for i in range(3):
        safe[i,i] -= error
    assert positive_definite(safe)
    lower = -q(str(sum(weights)))/sum(map(abs,weights))
    assert q(".00127935")<lower<upper<q(".00127945"), (lower,upper)
    print("常正动能的最小最大相对误差与稳定调制半径的共同下确界，百分数介于 0.127935 和 0.127945",flush=True)


if __name__=="__main__":
    verify()
