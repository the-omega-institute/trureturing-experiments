from flint import arb, arb_series, ctx, fmpq_poly
from math import factorial
ctx.prec=200
ctx.cap=65
J=32
z=arb_series([0,1])
theta=arb_series([0])
for n in range(1,25):
    v=arb.pi()*n*n*(2*z).exp()
    theta+=(4*v*v-6*v)*(-v).exp()
W=(z/2).exp()*theta
A=[16*factorial(j)//factorial(j-4)*W[2*j] for j in range(4,J+1)]
def poly(co,x):
    v=arb(0)
    for c in reversed(co):
        v=v*x+c
    return v
def check_cells(f,a,b,n,lower):
    values=[]
    for i in range(n):
        L=a+(b-a)*i/n
        R=a+(b-a)*(i+1)/n
        v=f(L.union(R))
        assert v>lower, (i,n,v)
        values.append(float(v.lower()))
    return min(values)
# bounded absolute Taylor remainder at j>=33, M=200000 on |z|=1/2;
# the bound at 1/4 exceeds that at all smaller positive r.
# (j+1)^4/(4*j^4) < 1/3 for j>=32.
rem=arb(200000)*16*4**8*(J+1)**4*arb(1)/4**(J+1)*3/2
# inner coefficients from the n>=25 tail: its supremum on |z|<=1/2 is below 10^-80.
# summing the derivative bounds at x<=1/16 adds less than 10^-64.
assert arb.pi()*(-arb(1)).exp()*arb(1).cos() > arb(3)/5
assert arb.pi()*arb(1).exp() < 9
assert 2*1000*25**4*(-arb(3)*25**2/5).exp() < arb("1e-150")
# For n>=25 the successive n^4 exp(-3n^2/5) ratio is <1/2.
assert (arb(26)/25)**4*(-arb(3)*51/5).exp() < arb(1)/2
assert 200000 > 1000*(1+150)
assert arb.pi()*4*(arb(1)/2).exp()>20 and arb.pi()*arb(2).exp()>20
for k in range(1,6):
    # In the n>=25 tail, the absolute error in a Taylor coefficient
    # of degree 2*k is at most 2^(2*k) times the circle supremum.
    val=(-1)**k*factorial(2*k)*W[2*k]
    err=factorial(2*k)*2**(2*k)*arb('1e-150')
    assert val-err>0 if k<=4 else val+err<0
    print(k,val)
print('inner error',rem)
print('inner lower',check_cells(lambda x:poly(A,x)-rem-arb('1e-64'),arb(0),arb(1)/16,64,17360))
# F= r^7 L^4 W after suppressing positive e^(r/2).
# Contributions n>=2 on r>=1/4 are positive, as v>=4*pi*exp(1/2)>20.
x=fmpq_poly([0,1]); P=[4*x*x-6*x]
for j in range(4):
    P.append(P[-1]/2+2*x*(P[-1].derivative()-P[-1]))
for j in range(1,5):
    assert all(c>0 for c in (((-1)**j)*P[j](x+20)).coeffs())
co=[[arb(c) for c in p.coeffs()] for p in P]
def contribution(r,n):
    v=arb.pi()*n*n*(2*r).exp()
    p=[poly(row,v) for row in co]
    return (-v).exp()*(((r*p[4]-6*p[3])*r+15*p[2])*r-15*p[1])
# include n=2 in case n=1 alone is negative
middle=check_cells(lambda r:contribution(r,1)+contribution(r,2),arb(1)/4,arb(1),2048,arb("0.419"))
print("middle lower bound",middle)
# For r>=1, all v>=pi*e^2>20.
