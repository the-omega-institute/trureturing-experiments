"""在 Hesse 九态的精确数域上核对双味传播的层析与噪声界。"""
from itertools import combinations_with_replacement, product

import sympy as sp


def expand(matrix):
    return matrix.applyfunc(sp.expand)


def flavor_states():
    omega = (-1 + sp.I * sp.sqrt(3)) / 2
    states = []
    for left, right in ((0, 1), (1, 2), (2, 0)):
        for phase in (1, omega, sp.conjugate(omega)):
            state = sp.zeros(3, 1)
            state[left] = 1 / sp.sqrt(2)
            state[right] = -phase / sp.sqrt(2)
            states.append(state)
    return states


def verify():
    states = flavor_states()
    # |v^T G w|² 的分析向量是共轭的 v、w。G 按行展平。
    proj = [expand(v.conjugate() * v.T) for v in states]
    dual = [(4 * p - sp.eye(3)) / 3 for p in proj]
    for i, j in product(range(3), repeat=2):
        unit = sp.zeros(3)
        unit[i, j] = 1
        obs = [p[j, i] for p in proj]
        frame = sum((c * p for c, p in zip(obs, proj)), sp.zeros(3))
        assert expand(frame) == 3 * (unit + unit.trace() * sp.eye(3)) / 4
        back = sum((c * p for c, p in zip(obs, dual)), sp.zeros(3))
        assert expand(back) == unit

    raw = sp.Matrix([[1, 2 + sp.I, -1], [2 + sp.I, 0, sp.I], [-1, sp.I, 3]])
    vector = raw.reshape(9, 1)
    rho = expand(vector * vector.H)
    table = sp.zeros(9)
    for i, j in combinations_with_replacement(range(9), 2):
        signal = sp.expand((states[i].T * raw * states[j])[0])
        intensity = sp.expand(signal * sp.conjugate(signal))
        product_proj = sp.kronecker_product(proj[i], proj[j])
        assert sp.expand(sp.trace(product_proj * rho)) == intensity
        table[i, j] = table[j, i] = intensity
    assert sum(table) == 9 * rho.trace()
    # 每一端先换到对偶基，得到完整的秩一矩阵。
    basis_change = sp.Matrix.hstack(*(p.reshape(9, 1) for p in dual))
    coefficients = expand(expand(basis_change * table) * basis_change.T)
    for a, b, c, d in product(range(3), repeat=4):
        assert coefficients[3*a+c, 3*b+d] == rho[3*a+b, 3*c+d]
    # 有序表的离对角读数计两次。
    assert sum(table[i, j]**2 * (1 if i == j else 2)
               for i, j in combinations_with_replacement(range(9), 2)).expand() == sum(
                   value**2 for value in table).expand()
    a, b, c = sp.symbols("a b c", real=True)
    squared_distance = a**2 + b**2 - 2*c
    squared_lift = a**4 + b**4 - 2*c**2
    assert sp.expand(2*squared_lift - squared_distance**2
                     - (a**2-b**2)**2 - 4*c*squared_distance) == 0
    assert sp.Rational(25, 12) * sp.Rational(4, 3) * sp.Rational(5, 4) == sp.Rational(125, 36)
    print("9 个单站基元与 45 个双端强度已精确核对，双端框架下界为 9/16。")


if __name__ == "__main__":
    verify()
