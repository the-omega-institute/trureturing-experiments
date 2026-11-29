"""在 Q(ζ₂₀) 中精确算五步重叠核三个锥的临界强度二阶系数。"""

from functools import cache

from sympy import QQ
from sympy.polys.matrices import DomainMatrix


field = QQ.cyclotomic_field(20)
one = field.one
zeta = field.unit
imag = zeta**5
sqrt5 = one + 2*(zeta**4 + zeta**16)


@cache
def conjugate(value):
    """在二十分圆多项式的幂基中以 ζ⁻¹ 替换 ζ。"""
    result = field.zero
    for coefficient in value.to_list():
        result = result*zeta**19 + field.convert(coefficient)
    return result


def matrix(rows):
    return DomainMatrix([[field.convert(x) if isinstance(x, int) else x for x in row]
                         for row in rows], (len(rows), len(rows[0])), field).to_sparse()


def zero(size):
    return DomainMatrix.zeros((size, size), field)


def eye(size):
    return DomainMatrix.eye(size, field)


def adj(mat):
    return mat.transpose().applyfunc(conjugate, field)


def kron(left, right):
    rows = [DomainMatrix.hstack(*(right.mul(x) for x in row)) for row in left.to_list()]
    return DomainMatrix.vstack(*rows)


def product(left, right):
    """矩阵多项式乘法，只保留常数项至三次项。"""
    return [sum((left[j]*right[k-j] for j in range(k+1)), zero(left[0].shape[0]))
            for k in range(4)]


pauli = (matrix([[0, 1], [1, 0]]), matrix([[0, -imag], [imag, 0]]), matrix([[1, 0], [0, -1]]))
frame = [tuple(one*x/2 for x in row) + (one*fourth/(2*sqrt5),)
         for row, fourth in (((1, 1, 1), -1), ((1, -1, -1), -1), ((-1, 1, -1), -1),
                             ((-1, -1, 1), -1), ((0, 0, 0), 4))]
chirality = DomainMatrix.diag([one]*4 + [-one]*4, field)
bell = matrix([[0], [1], [1], [0]])
projector = (bell*adj(bell)).mul(one/2)


def gauge_links(a, b):
    links = []
    for row in frame[:4]:
        generator = sum((p.mul(v*d) for p, v, d in zip(pauli, row, (a, b, a+b))), zero(2))
        square = generator*generator
        links.append([eye(2), generator.mul(imag), square.mul(-one/2),
                      (square*generator).mul(-imag/6)])
    ordered = links[0]
    for link in links[1:]:
        ordered = product(ordered, link)
    return [*links, [adj(term) for term in ordered]]


def gamma(row):
    upper = eye(2).mul(row[3]) + sum((p.mul(imag*v) for p, v in zip(pauli, row)), zero(2))
    return zero(2).hstack(upper).vstack(adj(upper).hstack(zero(2)))


clifford = [gamma(row) for row in frame]


def schur_jet(links, phase, spatial, fourth):
    cosine = (phase+conjugate(phase))/2
    r = one*139/40 - 5 + 5*cosine
    hermitian = [chirality.mul(-r), zero(8), zero(8), zero(8)]
    for row, link, generator in zip(frame, links, clifford):
        displacement = sum((x*y for x, y in zip(row, (*spatial, fourth))), field.zero)
        for k in range(1, 4):
            # 原动量位移为 t²w，色联络按 t 开启。
            term = link[k] + (link[k-2].mul(imag*displacement) if k >= 2 else zero(2))
            term = term.mul(phase)
            reverse = adj(term)
            hermitian[k] += (chirality*(kron(generator, term-reverse)
                                         - kron(eye(4), term+reverse))).mul(one/2)

    square = product(hermitian, hermitian)
    assert square[0] == eye(8).mul(r*r)
    v = [zero(8)] + [term.mul(one/(r*r)) for term in square[1:]]
    v2 = product(v, v)
    v3 = product(v2, v)
    inverse_root = [(eye(8) if k == 0 else zero(8)) - v[k].mul(one/2)
                    + v2[k].mul(3*one/8) - v3[k].mul(5*one/16) for k in range(4)]
    # r sign(H) = H (I+v)^(-1/2)，取右上块后除以 it cos(q)。
    sign = product(hermitian, inverse_root)
    leading, linear, quadratic = [
        term.extract(range(4), range(4, 8)).mul(one/(imag*cosine)) for term in sign[1:]
    ]
    assert (leading*bell).is_zero_matrix and (adj(bell)*leading).is_zero_matrix
    reduced_inverse = (leading+projector).inv() - projector

    def expectation(block):
        return (adj(bell)*block*bell).to_list()[0][0]/2

    return expectation(linear), expectation(quadratic-linear*reduced_inverse*linear)


def verify_ratio(b):
    # 以齐次性置 a=1。清分母 b(1+b) 后，所有待证等式的次数至多为六。
    links = gauge_links(1, b)
    origin = (0, 0, 0)
    for exponent in (0, 4, 16):
        phase = zeta**exponent
        first, _ = schur_jet(links, phase, origin, 0)
        assert first == conjugate(first)
        drift = -first

        def value(spatial):
            linear, quadratic = schur_jet(links, phase, spatial, drift)
            assert linear == field.zero
            return (quadratic-conjugate(quadratic))/(2*imag)

        constant = value(origin)
        gradient, positive = [], []
        for i, curvature in enumerate((-one, -one/b, one/(1+b))):
            step = tuple(int(k == i) for k in range(3))
            right = value(step)
            left = value(tuple(-v for v in step))
            assert right+left-2*constant == curvature
            positive.append(right)
            gradient.append((right-left)/2)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            step = tuple(int(k in (i, j)) for k in range(3))
            assert value(step)-positive[i]-positive[j]+constant == field.zero
        assert gradient == [field.zero]*3
        assert constant == 2*one*(1+b)**2/(5*b)


def verify():
    assert zeta**20 == one and imag*imag == -one and sqrt5*sqrt5 == 5*one
    for ratio in range(1, 8):
        verify_ratio(ratio)
    print("三锥共有二阶系数 2a²(a+b)²/(5b)，七个精确节点验证清分母后的次数六恒等式")


if __name__ == "__main__":
    verify()
