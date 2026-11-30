"""用第 35 枚零点的原壳热态，核验三站及全壳参照精确归还的概率。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

crossing = run_path(str(Path(__file__).with_name("ch39-shell-hubbard-rotation-crossing.py")))
geometry = crossing["geometry"]


def thermal_sectors(grid):
    rotation = crossing["rotation"](grid)
    orbit = (0, rotation[0], rotation[rotation[0]])
    assert len(set(orbit)) == 3
    matrix = geometry["normalized"](grid[0], 35, grid[1])
    eigenvalues, vectors = matrix.eig(right=True, algorithm="rump")
    levels = sorted((v.real for v in eigenvalues), key=lambda x: x.mid())
    assert all(a < b for a, b in zip(levels, levels[1:]))
    weights = [(levels[0] - v.real).exp() for v in eigenvalues]
    partition = sum(weights)
    omega = acb(-1, arb(3).sqrt()) / 2
    local = [arb(0) for _ in range(3)]
    whole = [arb(0) for _ in range(3)]
    for i, weight in enumerate(weights):
        vector = [vectors[j, i] for j in range(len(rotation))]
        norm = sum(abs(z) ** 2 for z in vector)
        character = sum(vector[t].conjugate() * z for t, z in zip(rotation, vector)) / norm
        # 原壳精确保持三循环，简单本征空间只带其中一个特征。
        sector, = (k for k in range(3) if character.overlaps(omega ** k))
        whole[sector] += weight / partition
        for k in range(3):
            amplitude = sum(omega ** (j * k) * vector[t] for j, t in enumerate(orbit))
            local[k] += weight * abs(amplitude) ** 2 / (3 * norm * partition)
    assert sum(whole).contains(1) and all(p > 0 for p in whole + local)
    return local, whole


def return_fraction(weights):
    # 成功的原边操作把系统的循环特征 2 移入参照。
    return min(weights[(k - 2) % 3] / weights[k] for k in range(3))


def verify():
    geometry["study"]["source"]["native"]["refresh_geometry"]()
    grids = geometry["six"]["grids"]
    meshes = grids(37257, (632, 804)) + grids(78597, (632, 724, 804))
    assert len(meshes) == 12
    projected, retained, joint = [], [], []
    copies = [[] for _ in range(8)]
    for grid in meshes:
        local, whole = thermal_sectors(grid)
        projected.append(sum(local))
        retained.append(return_fraction(local))
        joint.append(projected[-1] * retained[-1])
        total = [arb(1), arb(0), arb(0)]
        for results in copies:
            total = [sum(total[(k - j) % 3] * whole[j] for j in range(3)) for k in range(3)]
            results.append(return_fraction(total))

    assert min(projected) > arb(".4233349") and min(retained) > arb(".6918714")
    assert min(joint) > arb(".2928972") and max(joint) < arb(".2929004")
    for row, lower, upper in zip(copies, (
        ".6271710", ".9531338", ".9948393", ".9990022",
        ".9998713", ".9999891", ".9999980", ".99999969",
    ), (
        ".6271895", ".9531390", ".9948404", ".9990026",
        ".9998714", ".9999892", ".9999981", ".99999970",
    ), strict=True):
        assert min(row) > arb(lower) and max(row) < arb(upper)
    print("三站投影、通过投影后的归还率、两项乘积的十二网格下界",
          min(projected).str(12), min(retained).str(12), min(joint).str(12))
    for n, row in enumerate(copies, start=1):
        print("全壳参照份数、十二网格中的最小和最大归还率", n,
              min(row).str(12), max(row).str(12))


if __name__ == "__main__":
    verify()
