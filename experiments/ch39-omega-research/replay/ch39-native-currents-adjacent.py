"""冻结两个原边背景，在三枚零点各自的两个邻号上检验电弱和引力读数。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ew = run_path(str(Path(__file__).with_name("ch39-native-electroweak-currents.py")))
source = ew["source"]
three, graph = source["three"], source["graph"]


def forward(numbers, profiles=None):
    if profiles is None:
        profiles = source["profiles"]
    heights, boundary, deficits, _, beta = three["three_height_weights"](graph, numbers)
    weights = [(source["periods"](p), *ew["current_weights"](p)) for p in profiles]
    charges = sorted({q for rows in weights for row in rows for q, n in row.items() if n})
    result = [[[arb(0), arb(0)] for _ in range(3)] for _ in weights]
    for h, b, deficit in zip(heights, beta, deficits):
        for charge in charges:
            spectra = source["spectra_at"](charge, h, boundary, deficit)
            for kind, levels in enumerate(spectra):
                masses = [1+x for x in levels]
                kernel = source["model"]["curvature"]["einstein_kernel"]
                gravity = sum(kernel(m+1)-kernel(m) for m in masses)
                gauge = sum(source["model"]["gauge"]["subtracted_kernel"](m, arb(1)) for m in masses)
                for i, rows in enumerate(weights):
                    for j, value in enumerate((gravity, gauge/36, gauge/36)):
                        result[i][j][kind] += b*rows[j].get(charge, 0)*value/len(profiles[i])
    return result


def verify():
    ctx.prec = 320
    for shift in (-1, 1):
        ns = tuple(n+shift for n in three["NUMBERS"])
        result = forward(ns)
        for i, (gravity, hyper, weak) in enumerate(result):
            if shift == 1:
                assert gravity[0] < 0 < gravity[1]
                assert min(hyper[0], weak[0]) > 0 > max(hyper[1], weak[1])
            else:
                assert hyper[0] < 0 < weak[0] and weak[1] < 0 < hyper[1]
            for s in range(2):
                readings = (gravity[s], hyper[s], weak[s], hyper[s]+weak[s])
                print("邻号、色制备、谱序、曲率、超荷、弱与电磁", shift, i, s,
                      *(v.str(10) for v in readings))
        if shift == -1:
            # 五频谱型的概率 eta。十六重两响应在整段保持中心处的符号。
            ga, ya, wa = result[0]
            gb, yb, wb = result[1]
            qa, qb = ya[0]+wa[0], yb[0]+wb[0]
            assert ga[0] < 0 < gb[0] and qb < 0 < qa
            assert min(ga[1], gb[1]) > 0 and max(ya[1]+wa[1], yb[1]+wb[1]) < 0
            em_boundary = qa/(qa-qb)
            gravity_boundary = ga[0]/(ga[0]-gb[0])
            assert arb(".30195113") < em_boundary < arb(".30195115")
            assert arb(".53216790") < gravity_boundary < arb(".53216791")
            print("左邻组同时保留中心两对符号的严格概率上界", em_boundary.str(12))



if __name__ == "__main__":
    verify()
