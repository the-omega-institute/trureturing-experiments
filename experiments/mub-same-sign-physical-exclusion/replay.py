#!/usr/bin/env python3
# Exact same-sign equal-rotor physical two-gate elimination.
import sympy as s
a,b,P,Q,c,d,t,C,e=s.symbols('a b P Q c d t C e',real=True)
def cm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def ca(a,b):return(a[0]+b[0],a[1]+b[1])
def cj(a):return(a[0],-a[1])
def qm(a,b):
    x,y,z,w=a;u,v,p,q=b
    return (x*u-y*v-z*p-w*q,x*v+y*u+z*q-w*p,x*p-y*q+z*u+w*v,x*q+y*p-z*v+w*u)
def red(q):
    return s.rem(s.rem(s.rem(s.expand(q),e*e-3,e),C*C+t*t-1,C),d*d+c*c-1,d).expand()
def normred(q):return s.rem(red(q),P*P+Q*Q-1,P).expand()
x=[a,P*c-Q*d,P*c+Q*d];y=[b,Q*c+P*d,Q*c-P*d]
om=[(1,0),(-s.Rational(1,2),e/2),(-s.Rational(1,2),-e/2)]
alpha=[cm((x[i],t*y[i]),om[2*i*i%3]) for i in range(3)]
def cyc(rows):
    out=(0,0)
    for i in range(3):out=ca(out,cm(rows[i],cj(rows[(i+1)%3])))
    return out
p0=(-a-e*t*b)/2;q0=(e*a-t*b)/2
alpham=[(p0,q0),(x[1],t*y[1]),(x[2],t*y[2])]
ac=cyc(alpham)
assert normred(ac[1]-2*d*(t*c-q0*Q-t*p0*P))==0
assert normred(ac[0]-((1+t*t)*c*c+(t*t-1)*Q*Q-t*t+2*c*(p0*P+t*q0*Q)))==0
assert normred(cyc([(C*y[i],0) for i in range(3)])[0]-C*C*(Q*Q-1+c*c+2*b*Q*c))==0
def gate(j,k):
    aa=(0,0);bb=(0,0)
    for i in range(3):
        aa=ca(aa,cm(alpha[i],om[(i*(k-j))%3]))
        bb=ca(bb,cm((C*y[i],0),om[(-i*(k+j))%3]))
    g=(*aa,*bb)
    nb=(0,C,-t,(1 if j==0 else -1)*e*t)
    nc=(0,C,-t,(-1 if k==0 else 1)*e*t)
    rot=qm(qm(g,nc),(g[0],-g[1],-g[2],-g[3]))
    return s.expand(sum(x*y for x,y in zip(nb,rot)))
Bdif=6*P**2*c*e*t**3+2*P**2*c*e*t+3*P*a*e*t**3+P*a*e*t+9*P*b*t**4+3*P*b*t**2+6*Q**2*c*e*t**3-14*Q**2*c*e*t+15*Q*a*t**2-3*Q*a+3*Q*b*e*t**3-7*Q*b*e*t
assert red(gate(1,2)-gate(2,1)-2*d*Bdif)==0
r,k,X,A,B,p,q=s.symbols('r k X A B p q',real=True)
D=9*k*r**3-3*k*r**2+k*r-k-6*r**3
# After dividing by c e t, use P=p*c,Q=q*c,p=e*r*q/t,
# a=t*A/(e*q), b=B/q, c²=1/(p²+q²), e²=3,t²=k.
val=s.cancel((Bdif/(c*e*t)).subs({P:p*c,Q:q*c})).subs(c**2,1/(p*p+q*q))
val=s.cancel(val.subs({p:e*r*q/t,a:t*A/(e*q),b:B/q},simultaneous=True))
num,den=s.fraction(val)
val=s.cancel(s.rem(s.expand(num),e*e-3,e)/s.rem(s.expand(den),e*e-3,e))
val=s.cancel(val.subs(t**2,k))
E1=((6*k+2)*3*r*r+(6*k-14)*k)/(k+3*r*r)+((3*k+1)*r+5*k-1)*A+((9*k+3)*r+3*k-7)*B
assert s.cancel(val-E1)==0
# Explicit linear system and Cramer's determinant; signs and factors exact.
M=s.Matrix([[0,-2*k,3*r*r],[1-r,-(1+3*r),0],[k-r,-(3*r+k),-(1+3*r*r)]])
rhs=s.Matrix([k,2,-1-k])
assert s.expand(M.det()-2*D)==0
Xmat=M.copy();Xmat[:,2]=rhs
assert s.expand(Xmat.det()-2*k*(3*k+1)*(r-1))==0
As=-3*(6*k*r*r-k*r+k+9*r**3+r*r)/(2*D)
Bs=(3*r-1)*(-2*k*r-k+3*r*r)/(2*D)
Xs=k*(3*k+1)*(r-1)/D
assert all(s.cancel(z)==0 for z in M*s.Matrix([As,Bs,Xs])-rhs)
L=4*k*r*r+k*r+k+3*r**3-r*r
assert s.cancel(k*As*As/3+Bs*Bs-Xs-3*(k+3*r*r)*(3*k+1)*(3*r-1)*L/(4*D*D))==0
N=6*k**3*r*r-k**3*r+k**3+18*k*k*r**4+18*k*k*r**3-2*k*k*r*r+k*k*r-k*k+27*k*r**5-3*k*r**4-6*k*r**3+9*r**5-3*r**4
assert s.cancel(E1.subs({A:As,B:Bs})+12*N/((k+3*r*r)*D))==0
assert s.expand(s.resultant(L,N,r)-576*k**5*(k-1)**2*(3*k+1)**2*(4*k**3+5*k+5))==0
assert s.expand(N.subs(r,s.Rational(1,3))-4*k*(3*k-1)*(3*k+1)/27)==0
print("exact raw mass closures, actual physical B1-C2 minus B2-C1 Hamilton gate, ratio substitution, Cramer determinant, unit factor, L/N resultant and balanced root PASS")
