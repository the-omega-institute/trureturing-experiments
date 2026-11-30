"""在整张双钟环面上清点第 36 枚的行列式与第零站响应的逆像。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat

equal = run_path(str(Path(__file__).with_name("ch39-equal-determinant-two-loop.py")))
q = equal["q"]


def fourier(schur, actual, *, sites=(0,)):
    def determinants(phase):
        s = schur(phase)
        result = [s.det().real]
        for site in sites:
            keep = [i for i in range(9) if i != site]
            minor = type(s)([[s[i,j] for j in keep] for i in keep])
            result.append(minor.det().real)
        return result
    targets = determinants(actual)
    n = 19
    points = [acb(0,2*arb.pi()*k/n).exp() for k in range(n)]
    samples = []
    for a in points:
        line = []
        for b in points:
            normalized = [v/t for v,t in zip(determinants({724:a,804:b}), targets)]
            line.append([normalized[0]-1]+[v-normalized[0] for v in normalized[1:]])
        samples.append(line)
    functions = []
    for col in range(len(targets)):
        terms, omitted, curvature = [], arb(0), arb(0)
        for k in range(-9,10):
            transformed = [sum(samples[i][j][col]*points[-i*k%n] for i in range(n))/n
                           for j in range(n)]
            for l in range(-9,10):
                c = sum(v*points[-j*l%n] for j,v in enumerate(transformed))/n
                freq = arb.pi()*(abs(k)+abs(l))
                curvature += abs(c)*freq**2
                if abs(c) < q("1e-50"):
                    omitted += abs(c)*(1+freq)
                else:
                    terms.append((k,l,c))
        functions.append((terms, omitted.upper(), curvature.upper()))
    return functions


def evaluate(functions, center):
    powers = []
    for angle in center:
        z = acb(0,arb.pi()*angle).exp()
        powers.append({k:z**k for k in range(-9,10)})
    val, rows = [], []
    for terms, omitted, _ in functions:
        err = arb(0,omitted)
        f, a, b = err, err, err
        for k,l,c in terms:
            term = c*powers[0][k]*powers[1][l]
            f += term.real
            a -= arb.pi()*k*term.imag
            b -= arb.pi()*l*term.imag
        val.append(f)
        rows.append([a,b])
    return val, arb_mat(rows)


def cover(functions, centers, radius, tolerance=0):
    for center in centers:
        values, jac = evaluate(functions,center)
        left = arb_mat([[jac[i,j] for j in range(2)] for i in range(2)]).inv()
        for i in range(2):
            residual = sum(left[i,j]*values[j] for j in range(2))
            # 行和范数控制根盒自映射和整盒导数收缩。
            lipschitz = sum(abs(left[i,j])*functions[j][2] for j in range(2))
            assert abs(residual)/radius+lipschitz*radius < 1
    # [0,2]² 的每个叶格，要么有一条读数严格排除，要么属于已证单根盒。
    counts = Counter()
    stack = [(0,0,0)]
    while stack:
        k,i,j = stack.pop()
        r = arb(1)/2**k
        xy = [(2*i+1)*r,(2*j+1)*r]
        if any(all(abs(t-u)+r < radius for t,u in zip(xy, center)) for center in centers):
            counts["root"] += 1
            continue
        value, deriv = evaluate(functions,xy)
        if any(abs(value[a]) > tolerance+r*(abs(deriv[a,0])+abs(deriv[a,1]))+functions[a][2]*r**2/2
               for a in range(len(functions))):
            counts["separated"] += 1
            continue
        assert k < 30
        counts["subdivided"] += 1
        stack.extend((k+1,2*i+x,2*j+y) for x,y in ((0,0),(0,1),(1,0),(1,1)))
    assert counts["root"]+counts["separated"] == 1+3*counts["subdivided"]
    return counts


def verify():
    model, schur, actual = equal["shell"]()
    for height in range(36, 44):
        actual = model["phases"](acb.zeta_zero(height).imag)
        center = [actual[d].arg()/arb.pi() for d in (724,804)]
        center = [v if v>0 else v+2 for v in center]
        functions = fourier(schur, actual, sites=(0,1))
        radius = arb(1)/32768
        if height == 36:
            alternative = [q(".978099920367836546"),q("1.00495636083734026")]
            assert all(radius < v < 2-radius for v in center+alternative)
            assert abs(center[0]-alternative[0]) > 2*radius
            print("第36枚双读数、两个根盒", dict(cover(functions[:2],[center,alternative],radius)),
                  flush=True)
        print(height, "三读数、唯一根盒",dict(cover(functions,[center],radius,q("1.01e-8"))),flush=True)


if __name__ == "__main__":
    verify()
