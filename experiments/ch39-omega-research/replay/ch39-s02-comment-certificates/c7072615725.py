from flint import arb,acb,ctx
ctx.prec=192
z=[acb(0,acb.zeta_zero(j).imag*(arb(3)/2).log()).exp() for j in (101,242)]
r=z[0].conjugate()*z[1]
c=r.real;d=c.acos()
p0=1/(2*(1-c));p1=-c/(1-c)
assert arb.pi()/2<d<arb.pi() and p0>0 and p1>0
one_overlap=((1+c)/2).sqrt()
err=(1-(1-one_overlap**2).sqrt())/2
print('separation radians',d.str(22),'cos',c.str(19))
print('zero and twice winding weights',p0.str(20),'one winding weight',p1.str(20))
print('single-call overlap',one_overlap.str(18),'equal-prior minimum error',err.str(18))

from flint import acb,arb,ctx
ctx.prec=192
def cosphase(s):return (-s*s+2*s+3-3/(s+1))/2
def energy(s):return (1-(25+16*cosphase(s)).sqrt())/2-2*s
def bisect(f,a,b):
    assert f(a)<0<f(b)
    for _ in range(164):
        m=(a+b)/2
        if f(m)<0:a=m
        elif f(m)>0:b=m
        else:break
    return a.union(b)
s0=bisect(lambda s:4*s**5+8*s**4-23*s**3-88*s**2-98*s-40,arb(3),arb('3.2'))
e=energy(s0)+arb('.0001')
lo=bisect(lambda s:e-energy(s),arb('3.084'),s0)
hi=bisect(lambda s:energy(s)-e,s0,arb('3.103'))
u,v=cosphase(hi),cosphase(lo)
sin=lambda x:(1-x*x).sqrt()
b=(1/sin(v)-1/sin(u))/(v-u)
a=1/sin(u)-b*u
f=lambda x:sin(x)*(a+b*x)
# The only possible extrema other than endpoints solve b-a*x-2*b*x^2=0.
D=(a*a+8*b*b).sqrt()
roots=sorted([(-a+D)/(4*b),(-a-D)/(4*b)],key=float)
m,q=roots
assert -1<u<m<v<q<1 and f(m)>1 and abs(f(q))<f(m)
M=f(m)
print('cosine interval',u.str(17),v.str(17),'interior maximum',m.str(17))
print('one-query minimax error',((1-sin(u))/2).str(18))
print('two-query minimax error',((1-1/M)/2).str(18))
print('optimal sine coefficients', (a/M).str(18),(b/(2*M)).str(18))
for n in (101,242):
    z=acb(0,acb.zeta_zero(n).imag*(arb(3)/2).log()).exp()
    print(n,'orientation error',((1-f(z.real)/M)/2).str(17))

