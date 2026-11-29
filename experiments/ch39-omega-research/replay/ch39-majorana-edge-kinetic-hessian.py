"""由同一实动能源行列式的一、二次响应恢复马约拉纳传播强度。"""
from itertools import combinations_with_replacement, product

import sympy as sp


def expand(matrix):
    return matrix.applyfunc(sp.expand_complex).applyfunc(sp.simplify)


def det_ratio(resolvent, frequency, columns, weights):
    # Sylvester 恒等式把原十二阶行列式之比准确降成至多四阶。
    lifts = sp.Matrix.hstack(*columns)
    small = sp.eye(len(columns)) + sp.I*frequency*sp.diag(*weights)*lifts.H*resolvent*lifts
    return sp.factor(small.det())


def verify():
    i = sp.I
    p = sp.Integer(4)
    d = sp.diag(1, 2, 3)
    m = sp.Matrix([[1, 1+i, 0], [1+i, 1, -i], [0, -i, 2]])
    mass = sp.zeros(3).row_join(d).col_join(d.row_join(m))
    hamiltonian = sp.zeros(6).row_join(mass.H).col_join(mass.row_join(sp.zeros(6)))
    kinetic = i*p*sp.eye(12) - hamiltonian
    resolvent = kinetic.inv()
    nfull = (p*p*sp.eye(6) + mass.H*mass).inv()
    normal = nfull[:3, :3]
    anomalous = (nfull*mass.H)[:3, :3]
    assert anomalous == anomalous.T
    states = [sp.Matrix([[1, 0, 0]]), sp.Matrix([[0, 1, 0]]), sp.Matrix([[0, 0, 1]])]
    for a, b in ((0, 1), (0, 2), (1, 2)):
        for phase in (1, i):
            row = sp.zeros(1, 3)
            row[a], row[b] = 1, phase
            states.append(row)

    def lifts(row):
        a = sp.zeros(12, 1)
        b = sp.zeros(12, 1)
        a[:3, :] = row.H
        b[6:9, :] = row.T
        return [a, b]

    columns = [lifts(v) for v in states]
    # 由九个一次响应直接重建厄米正规块，校验展平与共轭的顺序。
    first = []
    for v, pair in zip(states, columns):
        plus, minus = (det_ratio(resolvent, p, pair, [x,x]) for x in (1,-1))
        first.append((plus-minus)/2)
    design = sp.Matrix.vstack(*[(v.H*v).T.reshape(1, 9) for v in states])
    recovered = (design.inv()*sp.Matrix(first)/(2*p*p)).reshape(3, 3)
    assert expand(recovered-normal) == sp.zeros(3)
    # 正规传播打破仅有反常传播时的倒数奇异值歧义。核对一般秩与两个退化情形。
    for block in (m, sp.Matrix([[1,i,0],[i,-1,0],[0,0,0]]), sp.zeros(3)):
        full = sp.zeros(3).row_join(d).col_join(d.row_join(block))
        k = (p*p*sp.eye(6) + full.H*full).inv()
        n = k[:3, :3]
        g = (k*full.H)[:3, :3]
        back = -d*(sp.eye(3)-p*p*n).inv()*g*d.inv()*(p*p*sp.eye(3)+d**2)
        assert expand(back-block) == sp.zeros(3)
    # 直接算十二阶实例，独立检验缩减后的源行列式。
    u, w = columns[3], columns[6]
    direct = kinetic + i*p*sum((q*q.H for q in u+w), sp.zeros(12))
    assert sp.factor(direct.det()/kinetic.det()) == det_ratio(resolvent, p, u+w, [1]*4)
    # 每一源的行列式次数至多二，整数点的中心混合差精确给出交叉系数。
    for e, f in combinations_with_replacement((0, 3, 4, 6), 2):
        raw = sum(a*b*det_ratio(resolvent, p, columns[e]+columns[f], [a,a,b,b])
                  for a,b in product((-1,1), repeat=2))/4
        hessian = raw - first[e]*first[f]
        v, w = states[e], states[f]
        n = (v*recovered*w.H)[0]
        g = (v*anomalous*w.T)[0]
        assert sp.simplify(hessian/(2*p*p) + p*p*n*sp.conjugate(n) - g*sp.conjugate(g)) == 0
    print("同一实动能源行列式的一阶响应恢复正规块，二阶响应精确给出对角及非对角反常强度。")


if __name__ == "__main__":
    verify()
