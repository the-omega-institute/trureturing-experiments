"""原边超荷及色背景上用实际电荷、超荷和弱同位旋读出有限动量极化。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-native-color-connection.py")))
graph, three = source["graph"], source["three"]


def current_weights(profiles):
    # 每个弱分量按 (6Y, 6T3) 的电荷加权；色三重态的三个权逐一计入。
    rows = [Counter() for _ in range(3)]
    for q, dim, sign in zip(source["charges"], source["dimensions"], source["color_signs"]):
        weak_six = (-3, 3) if dim in (2, 6) else (0,)
        for profile in profiles:
            for h in profile if sign else (0,):
                for t in weak_six:
                    for out, w in zip(rows, (q*q, q*t, t*t)):
                        out[abs(2*q)] += w
                        out[abs(q+sign*h)] -= w
    assert all(sum(row.values()) == 0 for row in rows)
    assert all(n == 0 for n in rows[1].values())
    return rows[0], rows[2]


def verify():
    ctx.prec = 320
    heights, boundary, deficits, _, beta = three["three_height_weights"](graph)
    weights = [current_weights(p) for p in source["profiles"]]
    result = [[[arb(0), arb(0)] for _ in range(2)] for _ in weights]
    for h, b, deficit in zip(heights, beta, deficits):
        for q in sorted({q for rows in weights for row in rows for q, w in row.items() if w}):
            if q == 0:
                spectra = source["flat_spectra"](boundary, deficit)
            else:
                matrix = graph["laplacian"](q, h)
                eig = matrix.eig(multiple=True)
                assert all(z.imag.contains(0) for z in eig)
                spectra = ([z.real for z in eig], graph["high_squares"](matrix, boundary))
            for kind, levels in enumerate(spectra):
                reading = sum(source["model"]["gauge"]["subtracted_kernel"](1+x, arb(1)) for x in levels)
                for i, rows in enumerate(weights):
                    scale = b*reading/(36*len(source["profiles"][i]))
                    for j, row in enumerate(rows):
                        result[i][j][kind] += scale*row.get(q, 0)
    for hyper, weak in result:
        assert hyper[0] > arb(".0054") and weak[0] > arb(".00447")
        assert hyper[1] < arb("-.0005") and weak[1] < arb("-.00072")
        assert arb(".00988") < hyper[0]+weak[0] < arb(".01230")
        assert arb("-.001304") < hyper[1]+weak[1] < arb("-.001274")
    for profile, (hyper, weak) in zip(source["profiles"], result):
        print("最大色频率", max(max(abs(x) for x in row) for row in profile))
        for kind in range(2):
            print("谱序、超荷、弱三分量及电磁流", kind,
                  *(v.str(14) for v in (hyper[kind], weak[kind], hyper[kind]+weak[kind])))


if __name__ == "__main__":
    verify()
