"""Single-zeta-zero arrowhead witness. Requires Python 3 and python-flint."""
from flint import acb, arb, arb_series, ctx

ctx.prec = 360
ctx.cap=1
lo,hi=arb('17018038.619222295'),arb('17018038.619295236')
Z=lambda v: arb_series([v],1).riemann_siegel_z()[0]
assert Z(lo)*Z(hi)<0
n0,n1=lo.zeta_nzeros(),hi.zeta_nzeros()
assert n0.is_exact() and n1.is_exact() and n1-n0==1
index=int(n1.unique_fmpz())
height=acb.zeta_zero(index).imag
assert lo<height<hi
print('index, ordinate',index,height.str(21))
angles = [height * arb(prime).log() for prime in (2, 3, 5)]
cosines = [angle.cos() for angle in angles]
center = [value - sum(cosines) / 3 for value in cosines]
length = sum(value**2 for value in center).sqrt()
t = arb(6).sqrt() * sum((value / length)**3 for value in center)
p = (1 + t) / 2
q = 1 - p
phase = acb(0, angles[1] - angles[0]).exp()
assert 0 < q < p < 1


def eigenvectors(middle, light_ratio, fraction):
    middle_sq = middle**2
    light_sq = (middle * light_ratio)**2
    x = light_sq + fraction * (middle_sq - light_sq)
    numerator = (x - light_sq) * (middle_sq - x) * (1 - x)
    target = numerator * p / q

    def cubic(y):
        return (y - light_sq) * (y - middle_sq) * (1 - y) - target

    left, right = arb(7) / 8, arb(1)
    assert light_sq < x < middle_sq < left
    assert cubic(left) > 0 and cubic(right) < 0
    assert 2 * (1-left) < (left-light_sq) * (left-middle_sq)
    for _ in range(230):
        midpoint = (left + right) / 2
        test = cubic(midpoint)
        if test > 0:
            left = midpoint
        elif test < 0:
            right = midpoint
        else:
            raise ArithmeticError("increase precision")
    y = left.union(right)
    coupling = (numerator / (q * (y - x))).sqrt()
    k, j = coupling * p.sqrt(), coupling * q.sqrt()
    result = []
    for eigenvalue in (light_sq, middle_sq, arb(1)):
        raw = [arb(1), k / (eigenvalue - y), j / (eigenvalue - x)]
        norm = sum(v**2 for v in raw).sqrt()
        result.append([v / norm for v in raw])
    return result


def mixing(up, down):
    def entry(i, j):
        u, d = up[i], down[j]
        return u[0]*d[0]*phase + u[1]*d[1] + u[2]*d[2]
    us, cb, ub, cs = entry(0,1), entry(1,2), entry(0,2), entry(1,1)
    s13 = abs(ub)
    c13 = (1-s13**2).sqrt()
    s12, s23 = abs(us)/c13, abs(cb)/c13
    quartet = us * cb * ub.conjugate() * cs.conjugate()
    rephased = quartet/(s12*s23*s13*c13**2) + s12*s23*s13
    return s12, s23, s13, rephased.arg(), quartet.imag


def inside(value, box):
    left, right = map(arb, box)
    assert left < value < right, (value, box)


yu,yc,yt,yd,ys,yb=map(arb,['.00000615','.00311','.8616','.0000135','.000268','.01401'])
masses=[yc/yt,yu/yc,ys/yb,yd/ys]
up=eigenvectors(*masses[:2],arb('.007720749408108672'))
down=eigenvectors(*masses[2:],arb('.04156918949309874'))
a,b,c,delta,J=mixing(up,down)
out=[a.asin(),b.asin(),c.asin(),delta]
bounds=[('.22704','.00082'),('.04275','.00042'),('.00377','.00008'),('1.139','.023')]
for val,(center,error) in zip(out,bounds,strict=True):
    assert abs(val-arb(center))<arb(error)
    print(val.str(18))
print('J',J.str(17))
