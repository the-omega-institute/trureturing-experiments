"""All-phase mass test for a fixed allowed cosine range of the shell holonomy."""
from flint import arb,ctx
ctx.prec=128
A=arb(8)/(9*48**2);v=arb(15)/16
eu=(arb(5)/12**3+arb(1)/12**4)/6;ed=(arb(1)/12+arb(26)/12**2)/27
def profile(data,width):
    L,M,H=[arb(c)+arb(0,arb(w)*width) for c,w in data]
    e,l=(M/H)**2,(L/H)**2
    tr=1+e+l
    return (e+l+e*l)/tr**2,e*l/tr**3
upvals=[('.00000615','.00000014'),('.00311','.00005'),('.8616','.0043')]
dnvals=[('.0000135','.0000002'),('.000268','.000003'),('.01401','.00009')]
def accepts(q,p,xi,eps,prof):
    x=q*(1-xi);y=p*(1+xi);a=A*(1-xi)
    tr=a+x+y
    if not (eps*a*x*y).overlaps(prof[1]*tr**3):return False
    h=p*(1+xi)**2+q*(1-xi)**2+eps*(1-xi**2)
    return (x*y+a*h/2).overlaps(prof[0]*tr**2)
def coverage(width,radlo,radhi,maxdepth=88):
    U,D=profile(upvals,width),profile(dnvals,width)
    wave=arb(radlo).union(arb(radhi))
    lo=arb(0);hi=arb(1)
    # alpha/(2*pi) and q are fully independent; the sign of beta is absorbed
    # by alpha -> -alpha, because this certificate only uses masses.
    beta=wave.acos()
    stack=[(lo,hi,lo,hi,0)];leaves=0
    while stack:
        l,h,f,g,n=stack.pop()
        q=l.union(h);p=(1-h).union(1-l);u=f.union(g)*2*arb.pi()
        xu=-v*u.cos();xd=-v*(u+beta).cos()
        if not (accepts(q,p,xu,eu,U) and accepts(q,p,xd,ed,D)):
            leaves+=1;continue
        if n==maxdepth:return None,(float(q.mid()),float(u.mid())),leaves
        # q may be of order 1e-6 or 1-1e-6, so adapt to relative scale.
        rel=(h-l)/max(arb('1e-8'),min(q.mid(),1-q.mid()))
        if rel>12*(g-f):
            m=(l+h)/2;stack.extend([(l,m,f,g,n+1),(m,h,f,g,n+1)])
        else:
            m=(f+g)/2;stack.extend([(l,h,f,m,n+1),(l,h,m,g,n+1)])
    return True,None,leaves

from fractions import Fraction as F
def tiles(a,b,w):
    todo=[(F(a),F(b),0)];total=0;boxes=0
    def coord(z):return arb(z.numerator)/z.denominator
    while todo:
        l,h,dep=todo.pop()
        ok,wit,leaves=coverage(w,coord(l),coord(h),72)
        if ok:
            total+=leaves;boxes+=1;continue
        if dep==10:return None,(float(l),float(h),wit),boxes,total
        mid=(l+h)/2;todo.extend([(l,mid,dep+1),(mid,h,dep+1)])
    return True,None,boxes,total

assert tiles('-.630347','-.484943',1)==(True,None,5,4091)
assert coverage(2,'-.574502','-.541975')==(True,None,975)
