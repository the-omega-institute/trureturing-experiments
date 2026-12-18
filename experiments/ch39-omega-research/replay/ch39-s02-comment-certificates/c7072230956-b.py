from flint import arb,ctx
ctx.prec=192
def bisect(f,l,r):
    assert f(l)<0<f(r)
    for _ in range(175):
        m=(l+r)/2
        if f(m)<0:l=m
        elif f(m)>0:r=m
        else:break
    return l.union(r)
def x(s):return (-s*s+2*s+3-3/(s+1))/2
def energy(s):return (1-(25+16*x(s)).sqrt())/2-2*s
center=bisect(lambda s:4*s**5+8*s**4-23*s**3-88*s**2-98*s-40,arb(3),arb('3.2'))
target=energy(center)+arb('.0001')
lo=bisect(lambda s:target-energy(s),arb('3.084'),center)
hi=bisect(lambda s:energy(s)-target,center,arb('3.103'))
cross=arb('3.09952582697156001418591693 +/- 8.42e-27')
assert lo<cross<hi
def area(s):return (x(s).acos()-x(lo).acos())/arb.pi()
for label,v in [('lo',lo),('hi',hi),('minimum phase',x(lo).acos()),('maximum phase',x(hi).acos()),('critical phase',x(cross).acos()),('energy',area(hi)),('both',area(cross)),('conditional',area(cross)/area(hi)),('rejected conditional',1-area(cross)/area(hi))]:
    print(label,v.str(24))

