from flint import arb, arb_series, ctx
ctx.prec=256
c=arb(1)/2
def xi_series(s0):
    s=arb_series([s0,1],3)
    return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()
central=xi_series(c)
S=central[2]/central[0]
def F(u):
    y=u.sqrt()
    z=xi_series(c+y)
    return z[1]/(2*y*z[0]*S)
l=arb(1910459305792522)/10**12
r=arb(1910459305792523)/10**12
assert F(l)>c and F(r)<c
assert F(4*r)>arb(3308355773584117)/10**16
assert F(4*l)<arb(3308355773584120)/10**16
print('u* was bracketed, calibrated response in (0.3308355773584117,0.3308355773584120)')
