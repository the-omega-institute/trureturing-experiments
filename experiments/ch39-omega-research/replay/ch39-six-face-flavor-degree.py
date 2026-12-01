"""Bound the signed CP mean at degree 113 and exhibit one joint density at degree 114."""
import json
from pathlib import Path
from flint import acb, arb, ctx, fmpq, fmpz_mat
from runpy import run_path
from flint import arb_mat, arb_poly

# Use the same down-quark Yukawa branch and positive-ordinate calibration as Chapter 8.
invariant = run_path(str(Path(__file__).with_name("ch39-flavor-invariants.py")))
ctx.prec = 320
matrix = invariant["flavor"]["reference_matrix"]()
unit = arb(".01401")**2
C = arb(816) / arb(667443).sqrt()
nodes = [arb(i)/5 for i in (-4, -2, 2, 4)]
rhs = []
for c in nodes:
    y = matrix(invariant["phase"](c))
    h = (y*y.conjugate().transpose())*(1/unit)
    rhs.append([(h[0, 1]*h[1, 2]*h[2, 0]).imag / (1-c*c).sqrt()])
# The closed triangle is an odd Laurent combination through sin(4 beta).
P = arb_poly(arb_mat([[c**j for j in range(4)] for c in nodes]).solve(arb_mat(rhs)).entries())
e1, e2, e3 = [p*(1/unit**i) for i, p in enumerate(invariant["invariants"]()[:3], 1)]
D = e1**2*e2**2 - 4*e2**3 - 4*e1**3*e3 - 27*e3**2 + 18*e1*e2*e3


def horner(polynomial, x):
    value = 0
    for coefficient in reversed(polynomial.coeffs()):
        value = value*x + coefficient
    return value


def cp(c):
    return horner(P, c) * ((1-c*c) / horner(D, c)).sqrt()


degree = 114
scale = 10**17
samples = 4096
width = arb(1)/100
cp_bound = arb(29)/100000
for cell in range(64):
    real = C*width.cosh()*(arb(2*cell+1,1)/64-1)
    z = acb(real,arb(0,C*width.sinh()))
    discr = horner(D,z)
    sine_squared = 1-z*z
    assert discr.real > arb("0.00000012")
    assert sine_squared.real > 0
    assert abs(horner(P,z))*(abs(sine_squared)/abs(discr)).sqrt() < cp_bound

alias = 2*cp_bound*(-width*(samples-degree)).exp()/(1-(-width*samples).exp())
assert alias < arb("3.1e-21")
coeffs = [arb(0) for _ in range(degree+1)]
for i in range(samples//2+1):
    x = (2*arb.pi()*i/samples).cos()
    val = cp(C*x)*(1 if i in (0,samples//2) else 2)
    prev, cur = arb(1), x
    coeffs[0] += val
    for k in range(1,degree+1):
        coeffs[k] += val*cur
        prev,cur=cur,2*x*cur-prev

integers=[]
for v in coeffs:
    coeff = v/samples
    rounded = round(float(coeff*scale))
    assert abs(coeff-arb(rounded)/scale) + alias < arb(1)/scale
    integers.append(rounded)
def row(numerators):
    return [fmpq(v,scale if k==0 else 2*scale) for k,v in enumerate(numerators)]+[fmpq(0)]*(degree+1-len(numerators))

J=[fmpq(n,scale) for n in integers]
U=row([91523392902452,-91143526741350,-6115759418,-223792])
B=row([97695580352502,78143873795638,6754972068,396001])
u_err=fmpq(114,10**18)
b_err=fmpq(724,10**19)
j_err=fmpq(degree+1,scale)
# The real tridiagonal path controls the first cosine moment up to degree K.
required = (U[0]-2*abs(U[2])-2*abs(U[3])-u_err-fmpq(3733,10**6)**2)/(-2*U[1])
assert (arb.pi()/20).cos() < arb(required)
sine = [(arb(2)/21).sqrt()*((i+1)*arb.pi()/21).sin() for i in range(20)]
mix = arb(99999)/100000
moments = [mix*sum(x*y for x,y in zip(sine,sine[k:])) for k in (1,2,3)]
for diags, error, low, high in (
    (U,u_err,arb(".003731"),arb(".003733")),
    (B,b_err,arb(".04182"),arb(".04184"))):
    probability=arb(diags[0])+2*sum(arb(diags[k])*moments[k-1] for k in (1,2,3))
    assert low**2 < probability-arb(error) and probability+arb(error) < high**2

lam=fmpq(134793,100000)
umax=fmpq(3733,10**6)**2
jmin=fmpq(3079,10**8)
slack=fmpq(1,10**10)
assert slack > j_err+lam*u_err
t=[lam*u-j for j,u in zip(J,U)]
t[0] += jmin-lam*umax-slack
integer_scale = 2*10**22
first_row = [x*integer_scale for x in t[:degree]]
assert all(x.denominator==1 for x in first_row)
integer_row = [x.numerator for x in first_row]
negative = fmpz_mat([[-integer_row[abs(i-j)] for j in range(degree)] for i in range(degree)])
charpoly = negative.charpoly()
assert len(charpoly.coeffs()) == degree+1 and all(v>0 for v in charpoly.coeffs())
print("det(xI + scaled dual certificate): strictly positive integer coefficients",degree+1,flush=True)
# The dual matrix is real symmetric. Positive coefficients in det(xI+A)
# exclude every nonpositive eigenvalue of A, including zero.
print("degree <=113, CP upper at the up ceiling", arb(jmin-slack+j_err+lam*u_err).str(17))


def quotient(vector,diagonals):
    norm=sum(x*x for x in vector)
    return diagonals[0]+2*sum(v*sum(x*y for x,y in zip(vector,vector[k:])) for k,v in enumerate(diagonals[1:],1))/norm

witness=json.loads(Path(__file__).with_name("ch39-six-face-flavor-degree.json").read_text())
weight=fmpq(witness["mix"],witness["denom"])
a,b=witness["vectors"]
assert len(a)==len(b)==degree+1 and 0<weight<1
for name, diags, err, low, high, rms in (
    ("up",U,u_err,fmpq(3731,10**6)**2,umax,True),
    ("charm",B,b_err,fmpq(4182,10**5)**2,fmpq(4184,10**5)**2,True),
    ("signed CP",J,j_err,jmin,fmpq(3081,10**8),False)):
    value=weight*quotient(a,diags)+(1-weight)*quotient(b,diags)
    assert low<value-err and value+err<high
    lo,hi=arb(value-err),arb(value+err)
    if rms:
        lo,hi=lo.sqrt(),hi.sqrt()
    print(name,lo.str(18),hi.str(18),flush=True)
