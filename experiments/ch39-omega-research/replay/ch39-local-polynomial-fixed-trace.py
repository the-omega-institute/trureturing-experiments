"""制备后分别定迹时，当前刚度局域多项式的最低次数。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, arb_mat

poly = run_path(str(Path(__file__).with_name("ch39-four-resolvent-local-polynomial.py")))


def cubic_trace_bound(trace_grams, eta):
    base = trace_grams[0]
    for current in trace_grams[1:]:
        for difference in (current-base*(1-eta), base*(1+eta)-current):
            for k in range(1,5):
                minor = arb_mat([[difference[i,j] for j in range(k)] for i in range(k)])
                assert minor.det() > 0
    raw_lower = -arb(sum(poly["dual"]))/sum(map(abs,poly["dual"]))
    assert (raw_lower-eta)/(1+eta) > arb(".06908")


def verify():
    model, system, rhs = poly["fit_system"]()
    identity = acb_mat(19,19)
    for i in range(19):
        identity[i,i] = 1
    trace_grams = [poly["gram_matrix"](model, h, identity) for h in poly["coherence"]["heights"]]
    cubic_trace_bound(trace_grams, arb(".000001"))
    entries = [poly["responses"](G) for G in trace_grams]
    trace_system = arb_mat([[rhs[i,0]*v for v in row] for i, row in enumerate(entries)])
    operator = system.solve(trace_system)
    assert all(x > 0 for x in operator.entries())
    # 原制备的输出迹变化使用相关差分，先减去同一参考矩阵再取迹。
    weights = system.solve(rhs).entries()
    assert all(x > 0 for x in weights)
    base = sum(x*v for x, v in zip(weights,entries[0]))
    changes = [sum(x*v for x, v in zip(weights,poly["responses"](G-trace_grams[0])))/base
               for G in trace_grams[1:]]
    assert all(0 < v < arb("1.2e-16") for v in changes)
    print("正矩阵的全部 36 项已认证，共同定迹后四次仍恰好足够。原制备六点间最大相对参考迹差小于 1.2e-16")


if __name__ == "__main__":
    verify()
