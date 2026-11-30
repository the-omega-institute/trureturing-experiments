"""从原五步跳跃核验同一动量的 Clifford 分解及两手完整平方谱配对。"""
import sympy as sp


def chiral(g):
    return sp.zeros(2).row_join(g).col_join(g.H.row_join(sp.zeros(2)))


def kron(a, b):
    return sp.kronecker_product(a, b)


def verify():
    eye2 = sp.eye(2)
    pauli = [sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]]), sp.diag(1,-1)]
    color = [eye2, *pauli]
    gamma = [chiral(sp.I*t) for t in pauli] + [chiral(eye2)]
    gamma5 = sp.diag(1,1,-1,-1)
    cliff = [sp.I*gamma5*g for g in gamma] + [gamma5]
    for i,g in enumerate(cliff):
        assert g.H == g
        for j,h in enumerate(cliff):
            assert g*h+h*g == (2 if i==j else 0)*sp.eye(4)
    # 上游 transport 中前四行给符号的空间分量，第五方向的空间分量为零。
    tetra = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1),(0,0,0)]
    frame = sp.Matrix([(*r, (4 if i==4 else -1)/sp.sqrt(5)) for i,r in enumerate(tetra)])/2
    assert frame.T*frame == sp.eye(4)
    assert frame*frame.T == sp.eye(5)-sp.ones(5)/5
    for j in range(5):
        hop_gamma = sum((frame[j,k]*gamma[k] for k in range(4)), sp.zeros(4))
        for t in color:
            for z, require in [(t, -kron(gamma5,t)), (sp.I*t, kron(sp.I*gamma5*hop_gamma,t))]:
                raw = kron(gamma5*(hop_gamma-sp.eye(4)),z)/2
                assert (raw+raw.H-require).applyfunc(sp.expand) == sp.zeros(8)
    # 用满秩的系数矩阵以及秩下降、零系数情况核验补方向和偶特征式。
    test = sp.Matrix([[2,1,0,3],[0,-2,1,0],[1,0,3,1],[1,2,0,-1],[2,0,2,1]])
    for matrix in (test, test*sp.diag(1,1,0,0), sp.zeros(5,4)):
        axis = matrix.T.nullspace()[0]
        kernel = sum((matrix[i,j]*kron(cliff[i],color[j])
                      for i in range(5) for j in range(4)),sp.zeros(8))
        flip = kron(sum((axis[i]*cliff[i] for i in range(5)),sp.zeros(4)),eye2)
        assert flip**2 == axis.dot(axis)*sp.eye(8)
        assert (flip*kernel+kernel*flip).applyfunc(sp.expand) == sp.zeros(8)
        coeff = kernel.charpoly().all_coeffs()
        assert coeff[1::2] == [0]*4
    # 一个含零、4 和两种内部值的精确投影，检查两手不遗漏端点重数。
    x = sp.diag(0,1,sp.Rational(3,5),sp.Rational(5,13))
    y = sp.diag(1,0,sp.Rational(4,5),sp.Rational(12,13))
    w = x.col_join(y)
    assert w.H*w == sp.eye(4)
    sign = 2*w*w.H-sp.eye(8)
    dirac = sp.eye(8)+kron(gamma5,eye2)*sign
    left, right = (dirac.H*dirac)[:4,:4], (dirac.H*dirac)[4:,4:]
    assert left.charpoly().all_coeffs() == right.charpoly().all_coeffs()
    assert sorted(left.eigenvals()) == [0,sp.Rational(100,169),sp.Rational(36,25),4]
    print("五个 Clifford 方向、五边各八个实色基跳跃、三种系数秩与含端点的双手谱均通过")


if __name__ == "__main__":
    verify()
