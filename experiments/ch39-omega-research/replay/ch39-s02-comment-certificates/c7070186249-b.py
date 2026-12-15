"""Local rank of the real mixing map; Python 3 with python-flint."""
from flint import acb, arb, arb_mat, arb_series, ctx

ctx.prec = 360
ctx.cap = 2


def jet(value, slope=0):
    return arb_series([value, slope], 2)


def columns(m, f, eta, p, q):
    E, L = m**2, (m*f)**2
    x = L + eta*(E-L)
    A = (x-L)*(E-x)*(1-x)
    target = A*p/q
    left, right = arb(7)/8, arb(1)

    def cubic(y):
        return (y-L)*(y-E)*(1-y)

    assert 2*(1-left) < (left-L)*(left-E)
    assert cubic(left) > target[0] > cubic(right)
    def bound(lower):
        lo, hi = left, right
        for _ in range(250):
            mid = (lo+hi)/2
            value = cubic(mid)-target[0]
            if (value.lower() if lower else value.upper()) > 0:
                lo = mid
            else:
                hi = mid
        return lo if lower else hi
    y0 = bound(True).union(bound(False))
    derivative = (2*y0-L-E)*(1-y0)-(y0-L)*(y0-E)
    y = jet(y0,target[1]/derivative)
    strength = (A/(q*(y-x))).sqrt()
    cols = []
    for lam in (L,E,arb(1)):
        raw = [jet(1),strength*p.sqrt()/(lam-y),strength*q.sqrt()/(lam-x)]
        norm = sum(a*a for a in raw).sqrt()
        cols.append([a/norm for a in raw])
    a=1+E+L-x-y
    g=(y/p+x/q)/2
    xi=(q*y-p*x)/(q*y+p*x)
    return cols,[xi[0],(L*E/(a*x*y))[0],(a/g/(1-xi))[0]]


yu,yc,yt,yd,ys,yb=map(arb,['.00000615','.00311','.8616','.0000135','.000268','.01401'])
masses = [yc/yt,yu/yc,ys/yb,yd/ys]

def evaluate(point):
    rows = []
    for k in range(4):
        u,d,r,phi = [jet(v,int(i==k)) for i,v in enumerate(point)]
        D = 1-r+r*r
        t = (1+r)*(2-r)*(1-2*r)/(2*D*D.sqrt())
        q = 27*r*r*(1-r)**2/(8*D**3*(1+t))
        p = 1-q
        up,up_parameters = columns(*masses[:2],u,p,q)
        down,down_parameters = columns(*masses[2:],d,p,q)
        values, moduli = [], []
        for i,j in ((0,1),(1,2),(0,2),(1,1)):
            col, other = up[i], down[j]
            a = col[0]*other[0]
            b = col[1]*other[1]+col[2]*other[2]
            square = a*a+b*b+2*a*b*phi.cos()
            values.append(square[1])
            moduli.append(square[0])
        rows.append(values)
    J = arb_mat(rows).transpose()
    def entry(i,j):
        a,b=up[i],down[j]
        return a[0][0]*b[0][0]*acb(0,point[3]).exp()+a[1][0]*b[1][0]+a[2][0]*b[2][0]
    oriented=(entry(0,1)*entry(1,2)*entry(0,2).conjugate()*entry(1,1).conjugate()).imag
    return arb_mat([[v] for v in moduli]), J, (oriented,up_parameters,down_parameters)

s12,s23,s13=[arb(t).sin() for t in ('.22704','.04275','.00377')];delta=arb('1.139')
c12,c23,c13=[(1-s*s).sqrt() for s in (s12,s23,s13)]
a,b=c12*c23,s12*s23*s13
target=arb_mat([[(s12*c13)**2],[(s23*c13)**2],[s13*s13],[a*a+b*b-2*a*b*delta.cos()]])
point=list(map(arb,['.007886','.0414365','-.001313','1.61836']))
for _ in range(10):
    value, jac, _ = evaluate(point)
    step=jac.solve(value-target)
    point=[(p-step[i,0]).mid() for i,p in enumerate(point)]
error=arb(1)/10**28
box=[p+arb(0,error) for p in point]
value, jac, _ = evaluate(point)
_, variation, (jcp,up,down)=evaluate(box)
C=jac.inv()
residual=C*(value-target)
defect=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])-C*variation
assert max(abs(residual[i,0]).upper() for i in range(4)) < error/2
assert max(sum(abs(defect[i,j]) for j in range(4)).upper() for i in range(4)) < arb(1)/4
assert jcp>0
for param in box:
    print(param.str(25))
print('J physical',jcp.str(16),'mixing Jacobian determinant',variation.det().str(14))

print('up,down: visibility, Schur deficit, singlet relative to weak channel')
for params in (up,down):
    print([v.str(14) for v in params])
xu,xd=up[0],down[0];cosd=box[3].cos()
radius=((xu*xu+xd*xd-2*xu*xd*cosd)/(1-cosd*cosd)).sqrt()
print('deficit ratio', (down[1]/up[1]).str(14),'source radius',radius.str(14))
