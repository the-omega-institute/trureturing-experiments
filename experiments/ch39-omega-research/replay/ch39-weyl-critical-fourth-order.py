"""在两条强度均为一时，比较中心锥与两个外锥的四阶临界值。"""

from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

core = run_path(str(Path(__file__).with_name("ch39-weyl-critical-second-order.py")))
one, imag, field, zeta = (core[name] for name in ("one", "imag", "field", "zeta"))
zero, eye, adj, kron = (core[name] for name in ("zero", "eye", "adj", "kron"))
frame, clifford, chirality = (core[name] for name in ("frame", "clifford", "chirality"))
bell, projector, pauli = (core[name] for name in ("bell", "projector", "pauli"))
conjugate = core["conjugate"]
order = 5


def product(left, right):
    return [sum((left[j]*right[k-j] for j in range(k+1)), zero(left[0].shape[0]))
            for k in range(order+1)]


def identity_series(size):
    return [eye(size)] + [zero(size) for _ in range(order)]


def power_series(terms, coefficients):
    size = terms[0].shape[0]
    power = identity_series(size)
    result = [zero(size) for _ in range(order+1)]
    for degree, coefficient in enumerate(coefficients):
        if degree:
            power = product(power, terms)
        for k in range(degree, order+1):
            result[k] += power[k].mul(coefficient)
    return result


def weak_transport():
    links = []
    for row in frame[:4]:
        # c(t)=2+8t²/5，求此曲线与真正临界曲线在 t⁴ 的差。
        terms = [zero(2) for _ in range(order+1)]
        terms[1] = sum((p.mul(imag*v*d) for p, v, d in zip(pauli, row, (1, 1, 2))), zero(2))
        terms[3] = pauli[2].mul(imag*row[2]*8/5)
        links.append(power_series(terms, [one/factorial(n) for n in range(order+1)]))
    chain = identity_series(2)
    for link in links:
        chain = product(chain, link)
    return [*links, [adj(x) for x in chain]]


links = weak_transport()


def schur(phase, spatial, shifts):
    cosine = (phase+conjugate(phase))/2
    r = one*139/40-5+5*cosine
    h = [chirality.mul(-r)] + [zero(8) for _ in range(order)]
    for row, link, gamma in zip(frame, links, clifford):
        # p−q 的四个分量为 (t³X,t³Y,t³Z,t²S₂+t³S₃+t⁴S₄)。
        d2, d3, d4 = [imag*row[3]*x for x in shifts]
        d3 += imag*sum((x*y for x, y in zip(row, spatial)), field.zero)
        motion = (one, field.zero, d2, d3, d4+d2*d2/2, d2*d3)
        for k in range(1, order+1):
            term = sum((link[k-j].mul(phase*motion[j]) for j in range(k+1)), zero(2))
            reverse = adj(term)
            h[k] += (chirality*(kron(gamma, term-reverse) - kron(eye(4), term+reverse))).mul(one/2)
    v = [term.mul(one/(r*r)) for term in product(h, h)]
    assert v[0] == eye(8)
    v[0] -= eye(8)
    root = power_series(v, [one, -one/2, 3*one/8, -5*one/16, 35*one/128, -63*one/256])
    blocks = [term.extract(range(4), range(4, 8)).mul(one/(imag*cosine))
              for term in product(h, root)[1:]]
    assert (blocks[0]*bell).is_zero_matrix and (adj(bell)*blocks[0]).is_zero_matrix
    inverse = (blocks[0]+projector).inv()-projector
    lift = [bell]
    scalar = []
    for n in range(1, len(blocks)):
        vector = sum((blocks[k]*lift[n-k] for k in range(1, n+1)), bell.mul(field.zero))
        scalar.append((adj(bell)*vector).to_list()[0][0]/2)
        lift.append(-inverse*vector)
    return scalar


def coefficient(phase):
    origin = (0, 0, 0)
    def real(x):
        return (x+conjugate(x))/2

    d2 = -real(schur(phase, origin, origin)[0])

    @cache
    def value(spatial):
        d3 = -real(schur(phase, spatial, (d2, 0, 0))[1])
        d4 = -real(schur(phase, spatial, (d2, d3, 0))[2])
        terms = schur(phase, spatial, (d2, d3, d4))
        assert terms[:3] == [field.zero]*3
        return (terms[3]-conjugate(terms[3]))/(2*imag)

    center = value(origin)
    gradient, positive = [], []
    for i, curvature in enumerate((-one, -one, one/2)):
        step = tuple(int(i == j) for j in range(3))
        plus, minus = value(step), value(tuple(-x for x in step))
        assert plus+minus-2*center == curvature
        gradient.append((plus-minus)/2)
        positive.append(plus)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        step = tuple(int(k in (i, j)) for k in range(3))
        assert value(step)-positive[i]-positive[j]+center == field.zero
    gx, gy, gz = gradient
    return center + (gx*gx+gy*gy)/2 - gz*gz


def verify():
    central = -48*one/25
    outer = (1804444742*one + 807183084*core["sqrt5"])/801025
    for exponent, expected in ((0, central), (4, outer), (16, outer)):
        assert coefficient(zeta**exponent) == expected
    print("中心锥的四阶系数 −48/25，外锥均为 (1804444742+807183084√5)/801025")


if __name__ == "__main__":
    verify()
