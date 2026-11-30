"""用当前静态刚度的局域多项式从均匀源制备六个匹配根。"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb_mat, fmpq

coherence = run_path(str(Path(__file__).with_name("ch39-four-resolvent-coherence.py")))
source = coherence["source"]
dual = (72943, -493530, 410546, 674545, 142470, -1000000)
# 牛顿基节点为 0、960000、1280000、5，常数项为一。
coefficients = (
    ("-11.96544994539", "-.00033472535413494", "-6.942691110436e-11", "3.913484523946e-11"),
    ("-42.60278438198", "-.001192142446279", "-2.218326437123e-10", "1.393766433564e-10"),
    ("60.19598893056", ".001669205226337", "2.854319837731e-10", "-1.953304565792e-10"),
    ("-24.42441442766", "-.0006676007083508", "-1.281638595074e-10", "7.823734311430e-11"),
    ("15891626.3736971", "-49.6602669513857", "-.00005172968499382165", "1.040042201451e-11"),
    ("3.259027956300", "-.0003532814914948", "-1.120829404108e-10", "3.608301893893e-11"),
)


def gram_matrix(model, height, moment, nodes=(0,960000,1280000,5)):
    phases = model["phases"](acb.zeta_zero(height).imag)
    return phase_gram_matrix(model, phases, moment, nodes)


def phase_gram_matrix(model, phases, moment, nodes):
    stiffness = source["station"]["stiffness"](model, phases, -4)
    identity = acb_mat(19,19)
    for i in range(19):
        identity[i,i] = 1
    basis = [identity]
    for root in nodes:
        basis.append((stiffness-identity*root)*basis[-1])
    return arb_mat([[(moment*a*b).trace().real for b in basis] for a in basis])


def rational_vector(values):
    entries = [Fraction(t) for t in ("1", *values)]
    return arb_mat([[fmpq(t.numerator,t.denominator)] for t in entries])


def responses(gram, rows=coefficients):
    values = []
    for row in rows:
        v = rational_vector(row)
        values.append((v.transpose()*gram*v)[0,0])
    return values


def fit_system():
    model = source["pair"]["charged"]["equal"]["shell"]()[0]
    moments, scales = coherence["moments_and_scales"]()
    grams = [gram_matrix(model, h, M) for h, M in zip(coherence["heights"], moments)]
    certificate = sum((G*(s*y).lower() for G, s, y in zip(grams, scales, dual)), arb_mat(5,5))
    for k in range(1,5):
        minor = arb_mat([[certificate[i,j] for j in range(k)] for i in range(k)])
        assert minor.det() > 0
    assert -sum(dual)*100000 > 6908*sum(map(abs,dual))
    # 未知谱力对整行的所有通道作用相同，只在右侧使用其区间。
    system = arb_mat([[s.mid()*x for x in responses(G)] for G, s in zip(grams, scales)])
    return model, system, arb_mat([[s.mid()/s] for s in scales])


def fit():
    model, system, rhs = fit_system()
    weights = system.solve(rhs).entries()
    assert all(t > 0 for t in weights), weights
    return model, weights


if __name__ == "__main__":
    _, weights = fit()
    print("三次及以下的全部复多项式正混合受同一分离界限制，四次制备在六处严格局部稳定",
          [w.str(6) for w in weights])
