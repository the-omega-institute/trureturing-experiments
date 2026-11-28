"""从原磁拉普拉斯的对角度数选出边界，检验保留度数缺额时的第四轻层。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def verify():
    ctx.prec = 320
    geo, soft = graph["geo"], graph["soft"]
    degree = Counter(i for u,v,_,_ in geo["edges"] for i in (u,v))
    pole, tuned = soft["pole"], set(soft["star"]["orbit"])
    boundary = {i for i in range(19) if degree[i] == 18 and i not in tuned | {pole}}
    assert boundary == set(graph["boundary_sites"]()) == {6,7,8}
    interior = sorted(set(range(19)) - boundary)
    assert degree[pole] == 18 and len(tuned) == 3
    assert max(degree[i] for i in interior if i != pole) == 16
    for number in (1, 14, 2346292):
        h = acb.zeta_zero(number).imag
        delta = (arb(23)/25)*arb(2)**-20/(h*h + soft["point"]["study"]["offset"])
        lap = graph["laplacian"](1,h)
        deficits = [arb(18-degree[i]) + delta*(3 if i == pole else int(i in tuned))
                    for i in range(19)]
        errors = [18 - lap[i,i].real - deficits[i] for i in range(19)]
        assert all(x.contains(0) and abs(x).upper() < arb("1e-40") for x in errors)
        assert all(deficits[i].is_zero() for i in boundary)
        assert all(deficits[i] >= 2 for i in interior if i != pole)
        d = acb_mat([[deficits[i].sqrt()*lap[i,j] for j in range(19)] for i in interior])
        gram = d*d.conjugate().transpose()
        values = gram.eig(multiple=True)
        assert all(z.imag.contains(0) for z in values)
        eigen = sorted(z.real for z in values)
        assert 27*delta < eigen[0] < 1026*delta < 18 < eigen[1]
        print("零点、度数缺额 3δ、首个正平方质量、第二个正平方质量",
              number, (3*delta).str(12), eigen[0].str(12), eigen[1].str(12))


if __name__ == "__main__":
    verify()
