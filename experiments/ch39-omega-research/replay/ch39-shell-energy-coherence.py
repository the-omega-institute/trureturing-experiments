"""在原壳的内部单态上，用至多两次跃迁核验精确目标所需的能量相干。"""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

from flint import acb, arb

hubbard = run_path(str(Path(__file__).with_name("ch39-native-hubbard-shell-state.py")))
geometry = hubbard["cover"]["geometry"]


def second_and_fourth(matrix):
    n = matrix.nrows()
    origin = (1,) * n
    hops = [(i, j, matrix[i, j]) for i in range(n) for j in range(n)
            if i != j and not matrix[i, j].is_zero()]
    variance = 2 * sum(abs(z) ** 2 for _, _, z in hops)
    twice = defaultdict(acb)
    for i, j, z in hops:
        occupied = list(origin)
        occupied[i] += 1
        occupied[j] -= 1
        once = arb(2).sqrt() * z
        twice[tuple(occupied)] += (matrix[i, i] - matrix[j, j]) * once
        for dest, src, hopping in hops:
            if occupied[src] == 0:
                continue
            factor = arb(occupied[src] * (occupied[dest] + 1)).sqrt()
            occupied[src] -= 1
            occupied[dest] += 1
            twice[tuple(occupied)] += hopping * factor * once
            occupied[src] += 1
            occupied[dest] -= 1
    assert twice[origin].overlaps(variance)
    fourth = sum(z.real * z.real + z.imag * z.imag for z in twice.values())
    assert fourth.is_finite() and fourth >= variance * variance
    return variance, fourth


def verify():
    hubbard["verify_exchange"]()
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    assert len(meshes) == 12
    widths, fidelities = [], []
    for scale, far in meshes:
        for zero in (35, 36, 37):
            matrix = geometry["normalized"](scale, zero, far)
            variance, fourth = second_and_fourth(matrix)
            # 能量支撑宽度至少是两倍标准差。独立双读出给出最大单能量概率上界。
            widths.append(2 * variance.sqrt())
            collision_bound = 1 - 2 / (fourth / variance ** 2 + 3)
            fidelities.append(collision_bound.sqrt())
    assert min(widths) > arb("15095.61")
    assert max(fidelities) < arb(".99969254") and min(fidelities) < arb(".80475")
    print("目标能量支撑宽度下界的网格范围", min(widths).str(12), max(widths).str(12))
    print("零排斥下平稳态平方保真度上界的网格范围",
          min(fidelities).str(12), max(fidelities).str(12))


if __name__ == "__main__":
    verify()
