"""Certify the fourth CKM window with the same two degree-114 amplitude vectors."""
from pathlib import Path
from runpy import run_path
from flint import arb, arb_series, arb_mat, arb_poly, fmpq, ctx

ref = run_path(str(Path(__file__).with_name("ch39-six-face-flavor-degree.py")))
matrix, invariant, unit, C = (ref[name] for name in ("matrix","invariant","unit","C"))
e1, e2, e3, horner = (ref[name] for name in ("e1","e2","e3","horner"))
a, b, weight = (ref[name] for name in ("a","b","weight"))

# The new middle-root observable uses H_uu and (H²)_uu.
diagonal_data = []
for node in (-1, 0, 1):
    y = matrix(invariant["phase"](arb(node)))
    h_at_node = (y*y.conjugate().transpose())*(1/unit)
    diagonal_data.append([h_at_node[0,0].real, (h_at_node*h_at_node)[0,0].real])
diagonal_coefficients = arb_mat([[1, t, t*t] for t in (-1,0,1)]).solve(arb_mat(diagonal_data))
h_uu = arb_poly([diagonal_coefficients[i,0] for i in (0,1)])
h2_uu = arb_poly([diagonal_coefficients[i,1] for i in (0,1,2)])

ctx.cap = 3

def project(x):
    c=arb_series([C*x,C],prec=3)
    one, two, three, h, hs = [horner(p, c) for p in (e1, e2, e3, h_uu, h2_uu)]
    def cubic(t):return ((t-one[0])*t+two[0])*t-three[0]
    def der(t):return (3*t-2*one[0])*t+two[0]
    lo,hi=arb('.00034'),arb('.00038')
    interval=lo.union(hi)
    assert cubic(0)<0<cubic(lo) and cubic(hi)<0 and cubic(2)>0 and der(interval)<0
    for _ in range(6):
        m=interval.mid()
        interval=interval.intersection(m-cubic(m)/der(interval))
    first=(one[1]*interval**2-two[1]*interval+three[1])/der(interval)
    t=arb_series([interval,first],prec=3)
    second=-(((t-one)*t+two)*t-three)[2]/der(interval)
    t=arb_series([interval,first,second],prec=3)
    return (hs+h*(t-one)+three/t)/((3*t-2*one)*t+two)

def estimator(q,x):
    a,b=0,0
    for v in q[:0:-1]: a,b=arb(v)/10**17+2*x*a-b,a
    return arb(q[0])/10**17+x*a-b
def errors(q,n):
    rad=arb(1)/n;res=arb(0)
    for i in range(n):
        m=(2*i+1)*rad-1
        xi=m+arb(0,rad)
        a=project(m)-estimator(q,arb_series([m,1],prec=3))
        b=project(xi)-estimator(q,arb_series([xi,1],prec=3))
        res=res.max(abs(a[0])+rad*(abs(a[1])+rad*b[2].abs_upper()))
    return res

def autocorrelation(vector, k):
    return fmpq(sum(x*y for x,y in zip(vector, vector[k:])), sum(x*x for x in vector))


moments = [arb(weight*autocorrelation(a,k) + (1-weight)*autocorrelation(b,k)) for k in range(8)]
for coeffs, count, upper_error in (
    ([2867901074881601, 2244783599553571, -26155755548445], 1024, "3.249e-6"),
    ([2867901074317936, 2244783646089153, -26159596064554, 316974242699], 1024, "3.936e-8"),
    ([2867901074317854, 2244783646095983, -26159596628302, 317020778282, -3841079775, 46535584, -563748, 6828], 8192, "7.1e-15"),
):
    n = len(coeffs)-1
    err = errors(coeffs, count).abs_upper()
    assert err < arb(upper_error)
    val = sum(coef*moment for coef,moment in zip(coeffs,moments))/10**17
    rms = (val+arb(0,err)).sqrt()
    if n in (2,3):
        k = n+1
        odds = [project((i*arb.pi()/k).cos())[0]*(1 if i in (0,k) else 2)/k for i in range(k+1)]
        lower = abs(sum(odds[::2])-sum(odds[1::2]))/2
        assert lower > (arb("3.1702e-6") if n==2 else arb("3.8410e-8"))
    if n>=3:
        assert arb(".22500") < rms < arb(".22502")
    if n==7:
        assert arb(".22500803939640") < rms < arb(".22500803939645")
    print("strange-quark transition, degree", n, "uniform probability error", err.str(9), "RMS", rms.str(16))
