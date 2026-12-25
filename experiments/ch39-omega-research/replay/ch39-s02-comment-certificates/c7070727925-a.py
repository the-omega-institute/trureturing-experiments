"""Near-ground occupation of the (+,-) Behrend shell on actual positive zeros."""
from flint import arb,acb,ctx
ctx.prec=160
def cosine_at(s):return (-s*s+2*s+3-3/(s+1))/2
def root(fn,lower,upper):
    lo,hi=arb(lower),arb(upper)
    assert fn(lo)<0<fn(hi)
    for _ in range(118):
        mid=(lo+hi)/2
        f=fn(mid)
        if f<0:lo=mid
        elif f>0:hi=mid
        else:break
    return lo.union(hi)
p=lambda s:4*s**5+8*s**4-23*s**3-88*s**2-98*s-40
s=root(p,3,'3.2');u=cosine_at(s)
F=(1-(25+16*u).sqrt())/2-2*s
der1=1-s+3/(2*(s+1)**2);der2=-1-3/(s+1)**3
spp=-der2/der1**3
curvature=(32/(25+16*u)**(arb(3)/2)-2*spp)*(1-u*u)
C=2/arb.pi()*(2/curvature).sqrt()
print('curvature, coefficient',curvature.str(20),C.str(20),flush=True)
def deficit(x):
    def side(bound):
        return root(lambda s:bound-cosine_at(s),'1.99','3.5')
    h=side(x.lower()).union(side(x.upper()))
    return (1-(25+16*x).sqrt())/2-2*h-F
tol=arb(1)/10**4
thresholds=[]
for left,right,sgn in [(-1,u,-1),(u,1,1)]:
    thresholds.append(root(lambda x:sgn*(deficit(x)-tol),left,right))
low,high=thresholds
density=(low.acos()-high.acos())/arb.pi()
print('cosine interval and density for tolerance 1e-4:',*[z.str(17) for z in (low,high,density)],flush=True)
seen={}
for n in range(1,1001):
    height=acb.zeta_zero(n).imag;phase=height*(arb(3)/2).log()
    c=phase.cos();sgn=1 if phase.sin()>0 else -1
    assert sgn*phase.sin()>0
    if low<c<high:
        if sgn not in seen:
            seen[sgn]=n
            print('first sign, index, h, deficit',sgn,n,height.str(17),deficit(c).str(14),flush=True)
        if len(seen)==2:break
    else:assert c<low or c>high
assert len(seen)==2

for width,lo,hi in [('1e-4','-.574502','-.541975'),('.002','-.630347','-.484943')]:
    assert arb(lo)<u<arb(hi)
    assert deficit(arb(lo))>arb(width) and deficit(arb(hi))>arb(width)
