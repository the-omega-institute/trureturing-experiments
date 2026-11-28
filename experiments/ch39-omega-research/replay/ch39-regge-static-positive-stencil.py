"""用格点一、二步的正标量拉普拉斯匹配静态雷吉核的首个方向修正。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import arb,ctx

ROOT = Path(__file__).resolve().parent


def verify():
    x,y,z = sp.symbols("x y z")
    p = (x,y,z,-x-y-z)
    d = sum(a*a for a in p)
    quartic = sum(a**4 for a in p)
    def step_sets(p):
        return (tuple(p),tuple(a+b for a,b in combinations(p,2)),
                tuple(a-b for a,b in combinations(p,2)))

    norms = [sp.Integer(2),sp.Integer(1),sp.Rational(1,2)]
    components = step_sets(p)
    assert all(sp.expand(w*sum(s*s for s in steps)/2-d)==0 for w,steps in zip(norms,components))
    four = [sp.expand(10*w*sum(s**4 for s in steps)/24) for w,steps in zip(norms,components)]
    target = sp.Rational(83,240)*d*d+quartic/6
    b,c = sp.symbols("b c")
    eq = sp.Poly((1-b-c)*four[0]+b*four[1]+c*four[2]-target,x,y,z).coeffs()
    solution = sp.solve(eq,(b,c),dict=True)
    assert solution==[{b:sp.Rational(4,15),c:sp.Rational(1,50)}]
    weights = [sp.Rational(107,150),solution[0][b],solution[0][c]]
    assert sp.expand(target-sp.Rational(11,15)*four[0]-sp.Rational(4,15)*four[1]-d**2/80)==0
    print("三种正步长权、单边模板的额外接触项",weights,sp.Rational(1,80))

    ctx.prec = 192
    coeff = run_path(str(ROOT/"ch39-regge-fierz-pauli.py"))["coefficients"]()
    response = run_path(str(ROOT/"ch39-regge-static-angular-response.py"))["response"]
    for direction in ((5,5,-5,-5),(7,1,-1,-7)):
        exact = response(coeff,direction)
        symbol = sum(arb(str(w*norm))*sum(1-(arb.pi()*s/24).cos() for s in steps)
                     for w,norm,steps in zip(weights,norms,step_sets(direction)))
        scalar = 10/symbol
        assert not (exact-scalar).contains(0)
        print("有限格方向、雷吉响应、标量替代、差",direction,exact.str(13),
              scalar.str(13),(exact-scalar).str(13))


if __name__=="__main__":
    verify()
