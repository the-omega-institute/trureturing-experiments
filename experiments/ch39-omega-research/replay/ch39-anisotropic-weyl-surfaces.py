"""四维五步重叠核的各向异性弱联络：双重态零集和线丛陈数的有限代数。"""

import sympy as sp


def verify():
    x, y, z, a, b, c, lam = sp.symbols("x y z a b c lam", real=True)
    pauli = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
    ident = sp.eye(2)
    block = sum((sp.kronecker_product(s, k*ident+d*s)
                 for s, k, d in zip(pauli, (x, y, z), (a, b, c))), sp.zeros(4))
    radius = x*x+y*y+z*z
    norm = a*a+b*b+c*c
    determinant = (radius+a*a+b*b-c*c)**2+4*(c*c-a*a)*x*x+4*(c*c-b*b)*y*y-4*a*a*b*b
    polynomial = lam**4-2*(radius+norm)*lam**2+8*a*b*c*lam+determinant
    charpoly = block.charpoly()
    assert sp.expand(charpoly.as_expr().subs(charpoly.gen, lam)-polynomial) == 0
    assert sp.expand(determinant.subs({x: 0, y: 0, z: 0})
                     -(c*c-(a+b)**2)*(c*c-(a-b)**2)) == 0
    axes = sp.Matrix([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [0, 0, 0]])/2
    frame = axes.row_join(sp.Matrix([-1, -1, -1, -1, 4])/(2*sp.sqrt(5)))
    assert frame.T*frame == sp.eye(4) and frame*frame.T == sp.eye(5)-sp.ones(5)/5

    generator = (sp.kronecker_product(pauli[2], ident)+sp.kronecker_product(ident, pauli[2]))/2
    def pole_weight(strength, position):
        kernel = block.subs({x: 0, y: 0, z: position, a: 1, b: 1, c: strength}).nullspace()
        assert len(kernel) == 1
        vector = kernel[0]
        return sp.simplify((vector.H*generator*vector)[0]/(vector.H*vector)[0])

    assert pole_weight(1, -1)-pole_weight(1, 1) == 2
    for sign in (-1, 1):
        south = pole_weight(3, sign*sp.sqrt(5))
        north = pole_weight(3, sign*3)
        assert sign*(south-north) == 1
    print("线性临界面 c=a+b；两侧每锥零模球面陈数分别为 (2) 和 (1,1)")


if __name__ == "__main__":
    verify()
