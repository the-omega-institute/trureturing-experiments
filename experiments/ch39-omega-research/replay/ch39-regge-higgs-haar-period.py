"""重放八层格可平行展开的生成树和一个 Haar 周期的临界形状参数。"""
from itertools import product
import sympy as sp


def verify():
    # 坐标顺序为高度与三个模四坐标。以下边的提升从不穿过高度缝面。
    vertices = list(product(range(8), range(4), range(4), range(4)))
    parents = {}
    for vertex in vertices[1:]:
        parent = list(vertex)
        # 分别对应原坐标的 e1、e1+e2、e3、e4 的反向步。
        axis = next(i for i, value in enumerate(vertex) if value)
        parent[axis] -= 1
        parents[vertex] = tuple(parent)
    assert len(parents) == 511
    for vertex in vertices:
        while vertex in parents:
            old = vertex
            vertex = parents[vertex]
            assert sum(vertex) == sum(old) - 1
        assert vertex == (0, 0, 0, 0)

    # 对单位复双重态 n=(1,0)，李代数生成元在 n 上的作用给轨道维数。
    i = sp.I
    central = i * sp.eye(2)
    weak = [sp.diag(i, -i), sp.Matrix([[0, 1], [-1, 0]]),
            sp.Matrix([[0, i], [i, 0]])]
    for name, algebra, expected_rank, expected_shape in [
        ("中心 U(1)", [central], 1, sp.Rational(6401, 2)),
        ("SU(2)", weak, 3, sp.Integer(3200)),
        ("U(2)", weak + [central], 3, sp.Integer(3200)),
    ]:
        columns = []
        for generator in algebra:
            u, v = generator[:, 0]
            columns.append(sp.Matrix([sp.re(u), sp.im(u), sp.re(v), sp.im(v)]))
        rank = sp.Matrix.hstack(*columns).rank()
        exponent = 512 + sp.Rational(3*511 + rank, 2)
        shape = (7680 - exponent)/2
        assert (rank, shape) == (expected_rank, expected_shape)
        print(name, "轨道维数", rank, "体积 Gamma 形状参数", shape)


if __name__ == "__main__":
    verify()
