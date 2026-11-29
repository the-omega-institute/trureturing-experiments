"""由一个非零欧氏动量的活跃传播精确恢复 Dirac 与 Majorana 的基不变量。"""
import sympy as sp


def reduce_entries(matrix):
    return matrix.applyfunc(sp.cancel)


def observables(d, m, p):
    zero = sp.zeros(3)
    s = zero.row_join(d).col_join(d.T.row_join(m))
    k = (p*p*sp.eye(6) + s.H*s).inv()
    return k[:3, :3], (k*s.H)[:3, :3]


def recover(n, g, p):
    active = (-sp.I*p*n).row_join(-g).col_join((-g.H).row_join(-sp.I*p*n.conjugate()))
    self_energy = sp.I*p*sp.eye(6) - active.inv()
    inverse = reduce_entries(self_energy.inv())
    d_squared = reduce_entries(sp.I*p*inverse[3:, 3:].inv())
    assert reduce_entries(inverse[:3, :3] - sp.I*p*d_squared.conjugate().inv()) == sp.zeros(3)
    return d_squared, -inverse[:3, 3:]


def verify():
    i = sp.I
    p = sp.Integer(2)
    # h 是给定的正定平方根；乘右酉阵让物理 Dirac 块为一般复矩阵。
    h = sp.Matrix([[3, i, 1], [-i, 4, 0], [1, 0, 2]])
    unitary = sp.Matrix([[3,4*i,0],[4*i,3,0],[0,0,5*i]])/5
    assert h.is_positive_definite and unitary.H*unitary == sp.eye(3)
    d = h*unitary
    full = sp.Matrix([[1,2+i,0],[2+i,0,-i],[0,-i,2]])
    rank_one = sp.Matrix([1,i,2])*sp.Matrix([[1,i,2]])
    for m in (full, rank_one, sp.zeros(3)):
        n, g = observables(d, m, p)
        dsq, b = recover(n, g, p)
        assert dsq == h*h and reduce_entries(d.T*b*d-m) == sp.zeros(3)
        canonical = reduce_entries(h.T*b*h)
        assert canonical == reduce_entries(unitary.conjugate()*m*unitary.H)
        other_n, other_g = observables(h, canonical, p)
        assert reduce_entries(other_n-n) == reduce_entries(other_g-g) == sp.zeros(3)
        alt_dsq, alt_b = recover(n, i*g, p)
        assert alt_dsq == dsq and reduce_entries(alt_b-i*b) == sp.zeros(3)
    # 降秩 Dirac 耦合留下对全部活跃动量不可见的惰性质量。
    rank_two = sp.diag(1, 2, 0)
    q = sp.symbols("q", positive=True)
    pair = [observables(rank_two, sp.diag(2, 1, mass), q) for mass in (3, 7)]
    assert pair[0] == pair[1]
    print("一个正动量恢复未知满秩 Dirac 块与任意秩 Majorana 块到惰性基；降秩 Dirac 的全动量反例成立。")


if __name__ == "__main__":
    verify()
