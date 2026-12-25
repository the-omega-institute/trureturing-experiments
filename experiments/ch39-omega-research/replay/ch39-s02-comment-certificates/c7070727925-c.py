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

def potential(c2,c3,c5,q,p):
    G=(c2-c3)**2+(c3-c5)**2+(c5-c2)**2
    return (2*q*p*G**3).overlaps(27*((c2-c3)*(c3-c5)*(c5-c2))**2)
def calculate(which,xl,xh,w,cap=92):
    U,D=profile(upvals,w),profile(dnvals,w)
    zero,one=arb(0),arb(1); beta=arb(xl).union(arb(xh)).acos()
    stack=[((zero,one),(zero,one),(zero,one),0)]; closed=0
    while stack:
        box=stack.pop();n=box[3]
        (ql,qh),(ul,uh),(dl,dh)=box[:3]
        q=ql.union(qh);p=(1-qh).union(1-ql)
        # Other sector cosine is unrestricted; selected sector uses an angle.
        if which==2:
            phi=ul.union(uh)*2*arb.pi();c2=phi.cos()
            c3=2*dl.union(dh)-1
        else:
            phi=dl.union(dh)*2*arb.pi();c3=phi.cos()
            c2=2*ul.union(uh)-1
        if not accepts(q,p,-v*c2,eu,U) or not accepts(q,p,-v*c3,ed,D):
            closed+=1;continue
        c5=(phi+beta).cos()
        if not potential(c2,c3,c5,q,p):
            closed+=1;continue
        if n==cap:return None,[float(x.mid())for x in(q,c2,c3,c5)],closed
        widths=[(qh-ql)/max(arb('1e-9'),min(q.mid(),p.mid())),(uh-ul)*(9 if which==2 else 3),(dh-dl)*(9 if which==3 else 3)]
        dim=max(range(3),key=lambda j:float(widths[j]))
        l,h=box[dim];mid=(l+h)/2
        for pair in [(l,mid),(mid,h)]:
            new=list(box);new[dim]=pair;new[3]=n+1;stack.append(tuple(new))
    return True,None,closed

for sign,expected in [(-1,975),(1,882)]:
    L,H=('-.574502','-.541975') if sign<0 else ('.541975','.574502')
    assert coverage(2,L,H)==(True,None,expected)
for j,L,H,count in [(2,'-.574502','-.541975',8853),(2,'.541975','.574502',5761),
                     (3,'-.574502','-.5582385',13281),(3,'-.5582385','-.541975',11087),
                     (3,'.541975','.574502',8682)]:
    assert calculate(j,L,H,2)==(True,None,count)
print('the six pair-and-origin choices are excluded')
