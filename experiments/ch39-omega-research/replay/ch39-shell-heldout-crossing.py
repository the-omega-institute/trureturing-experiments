"""两壳均取近端时，连续耦合可通过第43枚留出，同时第42枚严格失配。"""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

analytic = run_path(str(Path(__file__).with_name("ch39-shell-analytic-matching.py")))
model, flow, rg = (analytic[k] for k in ("model", "flow", "rg"))
prior = flow["prior"]
radius = analytic["ordered"]["analytic_radius"]
center = arb(26)/10**9
half_width = arb(4)/10**9


def complex_bound(movement=None):
    # 每个标量的对数和源端标定在复参数圆盘的位移界。
    if movement is None:
        movement = radius/4
    log_movement = movement/(2*(1-movement))
    time_movement = 3*log_movement
    assert time_movement < arb(".014")
    # 实路径有九个可动的标量端点，每个至多影响左右两段。
    path_length = prior["tau"]-flow["prefix_time"]+18*time_movement
    assert path_length < arb("4.13")
    slopes = [2*abs(b+s*d+arb(8)*f/3)/rg["loop"] for b, d in zip(rg["beta"], rg["d"])
              for s in (0, 9) for f in (0, 2)]
    inverse_floor = arb(".89")-max(slopes)*18*time_movement
    assert inverse_floor > arb(".85")
    assert max(sum(row) for row in rg["C"])/inverse_floor < 14
    # 复矩阵流按算子范数比较 u' ≤ (48 u²+28 u)/loop，时间按复路径弧长计。
    initial = arb(".245")
    growth = (28*path_length/rg["loop"]).exp()
    denominator = 1-initial*48*(growth-1)/28
    assert denominator > 0 and initial*growth/denominator < 1

    total_length = flow["prefix_time"]+path_length
    columns = [sum(abs(prior["projection"][i])*(abs(rg["B"][i][j])
                   +9*abs(rg["BD"][i][j])+2*abs(rg["BF"][i][j])/3)
                   for i in range(3)) for j in range(3)]
    normalization = 32*arb.pi()**3
    gauge = sum(columns)*total_length/(inverse_floor*normalization)
    yukawa = path_length*3*sum(abs(w) for w in flow["weights"])/normalization
    # 四个九层对数和，每一个低对数质量的模小于2。
    drift = 4*9*2
    scalar = 4*9/(inverse_floor*normalization)
    fermion = 2*max(abs(d) for d in rg["d"])*drift*2/(rg["loop"]*inverse_floor**2*normalization)
    raw = max(scalar, fermion, 4*(gauge+yukawa)+drift/(2*arb.pi()))
    assert raw < 1000
    return 1000


@cache
def prefix_matrices():
    return flow["advance"](flow["initial"](), flow["prefix_time"], rg["G0"],
                           [2*b/rg["loop"] for b in rg["beta"]])[0]


def determinants(coupling):
    def masses(scale, zero, far):
        values = model["density_spectrum"](coupling, scale, zero, far)
        return [v.log()/2 for v in values[:10]]
    rows = list(model["model"]["matching_rows"]((), (), range(36, 44), prefix_matrices(), {}, masses))
    basis = arb_mat([row[:6] for row in rows[:6]]).det()
    augmented = [arb_mat(rows[:6]+[row]).det() for row in rows[-2:]]
    return [basis, *augmented]


def sample(node):
    # 进程间使用文本保存严格球外包。
    x = (arb.pi()*node/(2*nodes)).cos()
    return [v.str(50) for v in determinants(center+half_width*x)]


nodes = 30


def enclosure(values, bound):
    # 在第一类 Chebyshev 的根上恢复至多 nodes−1 次插值的系数。
    coefficients = []
    for k in range(nodes):
        weighted = sum(v*(arb.pi()*k*(2*j+1)/(2*nodes)).cos() for j, v in enumerate(values))
        coefficients.append(weighted*(1 if k == 0 else 2)/nodes)
    # Cauchy 插值余项。实段上的每个节点因子最多 2w，圆上至少 R−w。
    error = bound*radius/(radius-half_width)*(2*half_width/(radius-half_width))**nodes
    spread = sum(abs(v).upper() for v in coefficients[1:])+error
    return coefficients[0]+arb(0, spread.upper())


def verify(workers=1):
    analytic["uniform_running"]()
    entry_bound = complex_bound()
    inputs = range(1, 2*nodes, 2)
    if workers == 1:
        rows = list(map(sample, inputs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(sample, inputs))
    columns = [[arb(row[j]) for row in rows] for j in range(2)]
    basis, held42 = [enclosure(values, factorial(n)*entry_bound**n)
                     for values, n in zip(columns, (6, 7))]
    assert basis > 0 and held42 < 0, (basis, held42)
    residual_floor = abs(held42).lower()/basis.upper()
    assert residual_floor > arb("5e-12")
    left, right = [determinants(arb(q)/(2*10**9))[2] for q in (47, 48)]
    assert left < 0 < right
    print("整个小窗的六阶基行列式与第42枚七阶行列式", basis, held42)
    print("第42枚拟合后残差绝对值的整窗下界", residual_floor)
    print("第43枚七阶行列式在 23.5 与 24 个十亿分之一处", left, right)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    verify(parser.parse_args().workers)
