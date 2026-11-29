"""第 35、36 枚零点处六个 Dirac 块逐支吸收尖阈值及三项平滑差的区间见证。"""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from flint import arb, arb_mat, ctx

root = Path(__file__).resolve().parent
spectrum = run_path(str(root / "ch39-refined-nine-thresholds.py"))["spectrum"]
ctx.prec = 384
x = [1024*arb("-53.74").exp()] + [i*arb("1e-7") for i in (1, 2, 3)]
scale = (arb(1)/5, -arb(3)/70, arb(1)/105)
lo, H, radius = arb(1)/1024, arb(".028"), arb("1e-9")
eta = sum(x)/4
assert 0 < x[0] < x[1] and x[3]/4 < arb("1e-7")
assert 7*eta*H**4*48*(H/lo).log()/2 < arb("5.3e-11")

# 标量与 Dirac 核的正矩分别取 shift=0 和 1，减法常数在差商中消去。
def coefficients(shift):
    moment, result = arb(1), []
    for n in range(1, 13):
        moment *= arb(n+shift)/(4*n+6)
        result.append((-1)**(n-1)*moment/(2*n))
    return result

def kernel(s, q, coeff):
    return sum(c*(s*q)**n for n, c in enumerate(coeff, 1)) + arb(0, "1e-90")

def divided(values):
    result = []
    for n in range(1, 4):
        values = [(values[j+1]-values[j])/(x[j+n]-x[j])
                  for j in range(len(values)-1)]
        result.append(values[0]/scale[n-1])
    return result

scalar, dirac = coefficients(0), coefficients(1)

def phi(s):
    smooth = divided([kernel(s, q, dirac) for q in x])
    return arb_mat([[s.log()/2]] + [[v] for v in smooth])

signs = (-1, 1, -1, 1)

def exposure(points):
    return sum((sign*phi(s) for sign, s in zip(signs, points)), arb_mat(4, 1))

def jacobian(points, enclose=False):
    columns = []
    for s in points:
        column = [1/(2*s)]
        for n in range(1, 4):
            error = arb(0, (eta*s**n/2).upper()) if enclose else 0
            column.append(s**(n-1)/2+error)
        columns.append(column)
    return arb_mat([[signs[j]*columns[j][n] for j in range(4)] for n in range(4)])

def certify(rhs, seed):
    # 迭代给出盒心。存在性来自后面的区间压缩及自映射检验。
    center = list(map(arb, seed))
    for _ in range(10):
        step = jacobian(center).inv()*(exposure(center)-rhs)
        center = [(s-u).mid() for s, u in zip(center, step.entries())]
    box = [s+arb(0, radius) for s in center]
    assert all(arb(".00320") < s < arb(".02380") for s in box)
    assert box[0] < box[1] and box[2] < box[3]
    A = jacobian(center).inv()
    residual = max(abs(v).upper() for v in (A*(exposure(center)-rhs)).entries())
    AJ = A*jacobian(box, enclose=True)
    contraction = max(sum(abs(AJ[i,j]-int(i == j)).upper() for j in range(4))
                      for i in range(4))
    assert residual < arb("3.29e-28") and contraction < arb("1.739e-5")
    assert residual+contraction*radius < radius

def grids(size, classes):
    return [(size, group) for n in range(len(classes)+1)
            for group in combinations(classes, n)]

def verify():
    small, large = grids(37257, (632, 804)), grids(78597, (632, 724, 804))
    data = {(g, h): spectrum(g[0], h, g[1])
            for g, h in product(small+large, (35, 36))}
    B = phi(arb(".022"))-phi(arb(".004"))
    count = 0
    for a, b in product(small, large):
        a0, a1, b0, b1 = [data[g, h] for g, h in ((a,35), (a,36), (b,35), (b,36))]
        c = ((sum(v.log() for v in b0[:9])-sum(v.log() for v in a0[:9]))/9).exp()
        spectra = [[c*v for v in a1], [c*v for v in a0], b0, b1]
        assert all(all(1 < v < 11 for v in row[:9]) and all(v > 4096 for v in row[9:])
                   for row in spectra)
        signed = tuple(zip((1, -1, 1, -1), spectra))
        sharp = sum(t*sum(v.log() for v in row[:9]) for t, row in signed)/2
        smooth = [-sum(t*sum(kernel(1/v, q, scalar) for v in row)
                       for t, row in signed) for q in x]
        D = [sharp, *divided(smooth)]
        assert abs(D[3])-3*H*abs(D[2])-3*H**2*abs(D[1])-H**3*abs(D[0]) > arb("1.37e-10")
        target = arb_mat([[v/4] for v in D])
        certify(B/2-target, (".005", ".009", ".015", ".020"))
        certify(3*B/2+target, (".0035", ".015", ".008", ".0235"))
        count += 1
    assert count == 32
    print("通过的网格对、四端点压缩盒", count, 2*count)


if __name__ == "__main__":
    verify()
