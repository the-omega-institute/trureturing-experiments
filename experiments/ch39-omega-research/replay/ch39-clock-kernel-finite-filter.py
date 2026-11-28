"""原钟边关联的一步收缩要叠加多少次才能在三个字符上读到负干涉。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

phase = run_path(str(Path(__file__).with_name("ch39-clock-kernel-geometric-phase.py")))
adjoint, identity = phase["adjoint"], phase["identity"]


def verify():
    ctx.prec = 384
    inputs = acb_mat(12, 3)
    for k, (basis, v, w, _) in enumerate(phase["character_data"]()):
        line = basis*(v+w)
        norm = (adjoint(line)*line)[0, 0].real.sqrt()
        for j in range(12):
            inputs[j, k] = line[j, 0]/norm

    filters, projections = [], []
    for z in (acb(-4, 3)/5, acb(-4, -3)/5):
        incidence = phase["incidence_at"](z)
        filters.append(identity(12) - incidence*adjoint(incidence)/6)
        projections.append(phase["edge_kernel"](z))
    # 两处的 cos(t) 同为 -4/5。三个字符的非零谱来自十二钟边的九站谱式。
    gap = 3-(5+4*arb(4)/5*19/(2*arb(259).sqrt())).sqrt()
    contraction = 1-gap/6
    ideal = adjoint(inputs)*projections[0]*projections[1]*inputs
    margin = min(-ideal[k, k].real for k in range(3))
    assert 2*contraction**150 < margin and margin > arb("0.0003233")

    plus = minus = inputs
    for n in range(150):
        overlap = adjoint(plus)*minus
        # 这个读数是两种次序平均后的厄米期望，等于两路干涉项的实部。
        for k, first in enumerate((3, 29, 20)):
            value = overlap[k, k].real
            assert value < 0 if n >= first else value > 0
        if n in (28, 29):
            print("每路步数与三个字符的干涉实部", n, [overlap[k,k].real.str(12) for k in range(3)])
        plus, minus = filters[0]*plus, filters[1]*minus

    print("自第150步起的统一尾界及理想投影最小负裕量",
          (2*contraction**150).str(12), margin.str(12))


if __name__ == "__main__":
    verify()
