"""用两条复味制备射线的二十二个强度重建三代对称传播矩阵到公共相位。"""
import sympy as sp


Z = sp.symbols("z")
DIRECTION = (3+4*sp.I)/5
POWERS = (0,1,2,3,4,6)


def polynomial(matrix):
    state = sp.Matrix([1,Z,Z**3])
    return (state.T*matrix*state)[0].expand()


def interpolate(samples, powers):
    points = list(samples)
    design = sp.Matrix([[x**n for n in powers] for x in points])
    coeffs = design.inv()*sp.Matrix([samples[x] for x in points])
    return sum(c*Z**n for c,n in zip(coeffs,powers,strict=True))


def recover(measured):
    real_data, tilted_data = measured
    first = sp.Poly(interpolate(real_data,(*range(11),12)),Z)
    if first.is_zero:
        return sp.zeros(3)
    shared = first.nth(0)+first.nth(12)*Z**12
    reduced = {x:value-shared.subs(Z,x) for x,value in tilted_data.items()}
    second = interpolate(reduced,range(1,11))+shared
    tilted = sp.expand(second.subs(Z,sp.conjugate(DIRECTION)*Z))
    kappa = sp.conjugate(DIRECTION)**2
    columns = [sp.Poly(sp.expand((tilted-first.as_expr()*kappa**n)*Z**n),Z) for n in POWERS]
    equations = sp.Matrix([[column.nth(k) for column in columns] for k in range(19)])
    basis = equations.nullspace()
    assert len(basis)==1
    b = [sp.conjugate(value) for value in basis[0]]
    trial = sum(value*Z**n for value,n in zip(b,POWERS,strict=True))
    x = next(x for x,value in real_data.items() if value>0)
    v = trial.subs(Z,x)
    scale = sp.sqrt(sp.cancel(real_data[x]/(v*sp.conjugate(v))))
    a,b12,c,b13,b23,f = b
    return scale*sp.Matrix([[a,b12/2,b13/2],[b12/2,c,b23/2],[b13/2,b23/2,f]])


def measure(p):
    def at(direction,x):
        value = sp.expand_complex(p.subs(Z,direction*x))
        return sp.expand(value*sp.conjugate(value))
    return ({x:at(1,x) for x in range(12)}, {x:at(DIRECTION,x) for x in range(1,11)})


def verify():
    kappa = sp.conjugate(DIRECTION)**2
    assert all(sp.expand(kappa**k)!=1 for k in range(1,7))
    i = sp.I
    cases = [sp.Matrix([[1,5,1-4*i],[5,5,3+4*i],[1-4*i,3+4*i,1]]),
             sp.Matrix([[1,i,0],[i,-1,0],[0,0,0]]),sp.diag(0,0,2*i),sp.zeros(3)]
    for matrix in cases:
        result = recover(measure(polynomial(matrix)))
        if matrix==sp.zeros(3):
            assert result==matrix
            continue
        row,col = next((k,l) for k in range(3) for l in range(3) if matrix[k,l]!=0)
        phase = sp.simplify(result[row,col]/matrix[row,col])
        assert sp.simplify(phase*sp.conjugate(phase)-1)==0
        assert (result-phase*matrix).applyfunc(sp.simplify)==sp.zeros(3)
    original = measure(polynomial(cases[0]))
    mirror = measure(polynomial(cases[0].conjugate()))
    assert original[0]==mirror[0] and original[1]!=mirror[1]
    print("22 个精确强度可复原满秩、降秩与零块；复方向区分示例的 CP 共轭")


if __name__=="__main__":
    verify()
