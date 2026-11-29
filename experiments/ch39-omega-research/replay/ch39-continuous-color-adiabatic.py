"""连续扫过三十三枚零点时，三射线手征 Hamiltonian 的绝热误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def verify():
    model = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    ctx.prec = 160
    start = acb.zeta_zero(2346312).imag - arb(1)/200
    stop = acb.zeta_zero(2346344).imag + arb(1)/200
    assert start > 10**6 and stop - start < arb("16.07")
    geo, soft = model["geo"], model["soft"]
    phases = geo["phases"].__globals__
    frequencies = {724: abs(phases["a"]), 804: abs(phases["b"])}
    boundary = set(model["boundary_sites"]())
    inside = [i for i in range(19) if i not in boundary]
    edges = geo["edges"]
    tuned = {tuple(sorted((soft["pole"], j))) for j in soft["star"]["orbit"]}
    assert all(not (set(pair) & boundary) for pair in tuned)
    assert all(sum(i == v and j in boundary or j == v and i in boundary
                   for i, j, _, _ in edges) >= 3 for v in inside)
    assert soft["point"]["study"]["offset"] > 0
    assert max(sum(v in (i, j) for i, j, _, _ in edges) for v in range(19)) <= 18
    derivatives = []
    for order in (1, 2):
        entries = [[arb(0) for _ in range(19)] for _ in range(19)]
        for i, j, length, _ in edges:
            if tuple(sorted((i,j))) in tuned:
                # 23/(25·2^20)/(h²+offset) 的一、二阶导数绝对值均小于 10^-18。
                for a, b in ((i,i), (i,j), (j,i), (j,j)):
                    entries[a][b] += arb("1e-18")
            elif soft["pole"] not in (i,j) and length in frequencies:
                bound = (9*frequencies[length])**order
                entries[i][j] += bound
                entries[j][i] += bound
        row = max(sum(entries[i]).upper() for i in inside)
        column = max(sum(entries[i][j] for i in inside).upper() for j in range(19))
        derivatives.append((row*column).sqrt())
    first, second = derivatives
    gap = arb(3)
    constant = 2*first/gap**2 + (stop-start)*(15*first**2/gap**3 + 2*second/gap**2)
    assert first < arb("11.2") and second < arb("44.53") and constant < 1281
    speed, mesh = arb(2)**16, arb(2)**-37
    width = stop - start
    amplitude = constant/speed + speed*first*width*mesh/4 + speed**3*36**3*width*mesh**2/12
    assert amplitude**2 < arb(".00043")
    print("有限 Cayley 细分的末端重态概率上界", (amplitude**2).upper().str(10))
    print("一、二阶导数范数上限", first.upper().str(9), second.upper().str(9),
          "绝热振幅常数", constant.upper().str(11))


if __name__ == "__main__":
    verify()
