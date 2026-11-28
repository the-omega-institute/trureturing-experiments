"""同一绕数读数在坐标置换、等长边及正反端口限制下的跨高度倍率。"""
from collections import defaultdict
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

original = run_path(str(Path(__file__).with_name("ch39-native-winding-preparation.py")))
graph = original["graph"]
geo = graph["geo"]
CHORD_BASIS = (172, 200, 296, 504, 632)


def orbit(edge):
    sites = geo["sites"]
    result = set()
    for perm in permutations(range(3)):
        pair = [sites.index(tuple(sites[i][k] for k in perm)) for i in edge]
        result.add(tuple(sorted(pair)))
    return tuple(sorted(result))


def verify():
    ctx.prec = 256
    pole = graph["soft"]["pole"]
    sites = geo["sites"]
    classes = defaultdict(list)
    columns = {}
    ratios = []
    for i, j, d, phase in geo["edges"]:
        if d in (724, 804):
            continue
        column = [((phase**(2*q)-phase**q)/36).real for q in original["CHARGES"]]
        columns[i, j] = column
        classes[d].append(column)
        q2, q6 = column[2], column[4]
        if pole in (i, j) or geo["det"](sites[pole], sites[i], sites[j]) == 0:
            assert q2.contains(0) and q6.contains(0)
        else:
            assert q2 < 0 and q6 < 0
            ratios.append(q6/q2)

    minimum = min(r.lower() for r in ratios).union(min(r.upper() for r in ratios))
    maximum = max(r.lower() for r in ratios).union(max(r.upper() for r in ratios))
    assert arb("8.12162") < minimum < arb("8.12163")
    assert arb("8.99307") < maximum < arb("8.99308")
    negative = (2+minimum/3)/(maximum-minimum)
    cancellation = 1+6*negative
    assert arb("33.40931") < cancellation < arb("33.40933")
    print("只规定荷二、六分量时荷二所需最小绝对贡献比", cancellation.str(16))

    # 同一 S3 轨道相位可共轭，实读数相同。通过原整数几何逐项核查。
    p = sites[pole]
    def invariant(edge):
        i, j = edge
        a, b = sites[i], sites[j]
        return (geo["dot"](a, b), geo["dot"](p, a)+geo["dot"](p, b),
                abs(geo["det"](p, a, b)))

    for edge in original["STATIC_EDGES"]:
        assert all(other in columns and invariant(other) == invariant(edge)
                   for other in orbit(edge))

    averages = {d: [sum(v[q] for v in vals)/len(vals) for q in range(5)]
                for d, vals in classes.items()}
    basis = arb_mat([[averages[d][q] for d in CHORD_BASIS] for q in range(5)])
    target = arb_mat([[arb(a)/b] for a, b in original["DIRECTION"]])
    weights = basis.solve(target)
    norm = sum(abs(w) for w in weights.entries())
    expected_sign = (-1, -1, 1, -1, 1)
    for w, sign in zip(weights.entries(), expected_sign):
        assert w*sign > 0
    dual = basis.transpose().solve(arb_mat([[sign] for sign in expected_sign]))
    dual_ceiling = max(abs(sum(v[q]*dual[q, 0] for q in range(5))).upper()
                       for v in averages.values())
    lower = 1/norm
    upper = dual_ceiling/(target.transpose()*dual)[0, 0]
    assert arb("3.90439099e-11") < lower and upper < arb("3.90439101e-11")
    assert arb(".6596") < -sum(w for w in weights.entries() if w < 0)/norm < arb(".6598")
    original["coherent_pairs"]()
    print("同弦长等权的达到倍率与统一上界", lower.str(16), upper.str(16))
    assert arb("1.43194776e-7")/upper > 3667


if __name__ == "__main__":
    verify()
