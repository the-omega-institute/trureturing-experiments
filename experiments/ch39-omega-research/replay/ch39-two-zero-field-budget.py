"""两枚换支实际零点在同一十六点格的全质量混合统计成本。"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

root = Path(__file__).resolve().parent
budget = run_path(str(root/"ch39-six-volume-field-budget.py"))
anchors = run_path(str(root/"ch39-two-zero-clock-torque-jump.py"))
source = budget["source"]


def verify():
    _,_,target = anchors["branch"](6448,(1,1))
    tables = []
    for number in (54382,6448):
        buckets,_,_,atoms = source["accumulate"](16,number)
        source["verify_cubic"](buckets)
        tables.append(source["compact"](atoms))

    def column(x):
        return [source["positive_response"](table,16,x) for table in tables]

    first = column(arb(0))
    ratio = first[1]/first[0]
    def blended(x):
        return [value+base for value,base in zip(column(x),first)]

    # 求 R2(x)+R2(0) 与 R1(x)+R1(0) 的对数导数相等处，确定候选接触质量。
    def derivative(x):
        num = blended(x)
        change = [source["positive_response"](tab,16,x,True) for tab in tables]
        return change[1]*num[0]-change[0]*num[1]

    lo,hi = arb(0),arb(2)
    assert derivative(lo) > 0 > derivative(hi)
    for _ in range(24):
        mid = (lo+hi)/2
        if derivative(mid) > 0:
            lo = mid
        else:
            assert derivative(mid) < 0
            hi = mid
    selected = (lo+hi)/2
    second = column(selected)
    matrix = arb_mat([[a,b] for a,b in zip(first,second)])
    weights = list(matrix.solve(arb_mat([[0],[target]])))
    sign = arb_mat([[1 if w>0 else -1] for w in weights])
    dual = list(matrix.transpose().solve(sign))
    series = [arb(0) for _ in range(101)]
    tail = sum(budget["add_response"](series,tab,16,y) for y,tab in zip(dual,tables))
    bound = budget["upper_norm"](series,tail,count=32768)
    lower = target*dual[1]/bound
    upper = sum(abs(w) for w in weights)
    # 保持带符号统计，改用相邻的整数副本并让两个质量独立变化。
    copies = (-92243,230889)
    center = [arb(0),selected]
    rhs = arb_mat([[0],[target]])
    def values(xs):
        return arb_mat([[sum(w*source["positive_response"](tab,16,x)
                             for w,x in zip(copies,xs))] for tab in tables])
    def jac(xs):
        return arb_mat([[w*source["positive_response"](tab,16,x,True)
                        for w,x in zip(copies,xs)] for tab in tables])
    for _ in range(3):
        step = list(jac(center).solve(values(center)-rhs))
        center = [(x-d).mid() for x,d in zip(center,step)]
    radius = arb("1e-11")
    box = [x+arb(0,radius) for x in center]
    assert all(x>0 for x in box)
    inverse = jac(center).inv()
    defect = arb_mat([[1,0],[0,1]])-inverse*jac(box)
    norm = max(sum(abs(v).upper() for v in row).upper() for row in defect.tolist())
    error = max(abs(v).upper() for v in inverse*(values(center)-rhs))
    print("整数质量根盒中心与压缩常数", [x.str(14) for x in center],norm.str(10))
    assert norm < 1 and error+radius*norm < radius
    assert lower > arb("323131.08049") and upper < arb("323131.08778")
    assert sum(map(abs,copies)) == 323132
    print("两高度零质量响应比、选用的第二质量平方",ratio.str(12),selected.str(14))
    print("任意质量总权下界及两质量达到总权",lower.str(14),upper.str(14))
    print("带符号实权以及全质量对偶上界",[w.str(12) for w in weights],bound.str(12))


if __name__ == "__main__":
    verify()
