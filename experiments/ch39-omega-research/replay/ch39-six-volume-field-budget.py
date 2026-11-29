"""六种周期格允许全部重选统计和质量时的五链传播场总权界。"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

holdout = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-holdout.py")))
source = holdout["source"]
lengths = (13, 16, 14, 17, 15, 20)
dual = (-517944960, 3949965300, 2464318510, -1385076710, -4562390290, 51107500)
degree = 100
masses = (".000001", ".00852", ".03814", ".11130", ".32481", "1.05501")


def add_response(series, table, length, coefficient):
    tail = arb(0)
    for energy, positive, negative in table:
        root = energy.sqrt()
        r = (root-1)/(root+1)
        norm = abs(r).upper()
        assert norm < arb(".71")
        factor = coefficient/(2*length**4*root)
        for j in range(len(series)):
            term = negative*factor-positive*factor
            series[j] += term if j == 0 else 2*term
            factor *= r
        tail += 4*(positive+negative)*abs(factor).upper()/(1-norm)
    return tail


def spectral_expansion():
    series = [arb(0) for _ in range(degree+1)]
    tail = arb(0)
    matrix = []
    for length, coefficient in zip(lengths, dual):
        _, _, _, atoms = source["accumulate"](length)
        table = source["compact"](atoms)
        matrix.append([source["positive_response"](table,length,arb(x)) for x in masses])
        tail += add_response(series, table, length, coefficient)
    return series, tail, arb_mat(matrix)


def upper_norm(series, tail, count=8192):
    # (1-cos θ)Σa_j cos(jθ) 的线性插值误差由二阶导数控制。
    second = sum(abs(a).upper()*(1+2*j+2*j*j) for j,a in enumerate(series))
    cosines = [(j*arb.pi()/count).cos() for j in range(2*count)]
    maximum = arb(0)
    for k in range(count+1):
        value = (1-cosines[k])*sum(a*cosines[(j*k)%(2*count)] for j,a in enumerate(series))
        maximum = max(maximum,abs(value).upper())
    return maximum + second*(arb.pi()/count)**2/8 + tail


def verify():
    series, tail, matrix = spectral_expansion()
    target = arb_mat([[-holdout["background"](length)[1]] for length in lengths])
    bound = upper_norm(series, tail)
    lower = sum(v*t for v,t in zip(dual,target))/bound
    weights = matrix.solve(target)
    upper = sum(abs(v) for v in weights)
    residual = (sum(v*t for v,t in zip(dual,target))-32500*bound)/sum(map(abs,dual))
    assert lower > 463256745 and upper < 466974377 and residual > arb(".03610892")
    print("32500 总权重选时的最坏斜率下界", residual.str(10))
    print("切比雪夫截断误差、分离响应上界、总权下界与达到总权",
          tail.str(10), bound.str(10), lower.str(12), upper.str(12), flush=True)
    print("给定六个质量平方的带符号实权", [w.str(10) for w in weights], flush=True)


if __name__ == "__main__":
    verify()
