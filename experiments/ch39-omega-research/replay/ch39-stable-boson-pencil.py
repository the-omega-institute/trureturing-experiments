"""对含三次相互作用的玻色质量铅笔重放四次行列式下界。"""
import sympy as sp


def coefficient(b, s, k, p):
    v = sp.symbols("v", real=True)
    kernel = p**2*sp.eye(b.rows)+b
    poly = sp.Poly((kernel+v*s+v**2*k).det()/kernel.det(), v)
    a,b2,c,d = (poly.nth(j) for j in range(1,5))
    return sp.expand((d-a*c-b2**2/2+a*a*b2-a**4/4)/2)


def verify():
    c = sp.Matrix([[1,sp.I],[2,0],[0,1]])
    z = sp.Matrix([[0,2],[1,0],[1,sp.I]])
    b, k = c.H*c, z.H*z
    s = c.H*z+z.H*c
    assert b*s != s*b and k*s != s*k
    for p in (1, 2, 5):
        direct = coefficient(b,s,k,p)
        # 矩形因子倍增有一个多余零模，在源之比中消去。
        h = sp.zeros(2).row_join(c.H).col_join(c.row_join(sp.zeros(3)))
        w = sp.zeros(2).row_join(z.H).col_join(z.row_join(sp.zeros(3)))
        r = (sp.I*p*sp.eye(5)-h).inv()
        assert sp.simplify(direct+sp.trace((r*w)**4)/8) == 0
        lower = -sp.trace(k**2)/(4*p**4)
        assert lower <= direct and coefficient(sp.zeros(2),sp.zeros(2),k,p) == lower
    # 只在原点附近非负不够。K=0 时线性变质量也产生负四次项。
    assert coefficient(sp.ones(1),sp.ones(1),sp.zeros(1),1) == -sp.Rational(1,128)
    print("矩形非对易质量因子、裸质量为零取等以及只局部稳定的反例均通过。")


if __name__ == "__main__":
    verify()
