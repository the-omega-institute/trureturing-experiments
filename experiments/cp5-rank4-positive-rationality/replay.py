#!/usr/bin/env python3
"""Exact limiting Hildebrand controls, no numerical approximations."""
import sympy as s
n=5
h=s.symbols('h',positive=True)
z=s.symbols('z',nonzero=True)
I=s.I
def U(r):
    return (1+I*r*h)/(1-I*r*h)
def simplify(x):
    return s.cancel(s.expand_complex(x))
def real(x):return s.simplify(s.re(simplify(x)))
def imag(x):return s.simplify(s.im(simplify(x)))
def lim(x):return s.limit(s.simplify(x),h,0,dir='+')
def cases(units,d,scales,phase):
    # Lifted signed phase w_i=(-1)^i d_i prod_{a<i} e^(i theta_a).
    zn=simplify(-s.prod(units)); w=[]
    for i in range(5):
        w.append(simplify(phase*d[i]*(-1)**i*s.prod(units[:i])))
    # For both controls use rho=h (a constant positive scaling of the analytical rho).
    k=s.Matrix([lim(real(x)) for x in w])
    u=s.Matrix([lim(imag(x)/h) for x in w])
    tau=lim(-imag(zn)/h)
    assert tau.is_positive and all(x.is_Rational for x in list(k)+list(u)+[tau])
    B=s.zeros(5); Bz=s.zeros(5)
    for j in range(5):
        J=[j-1,j,j+1]
        c=[imag(units[j])/d[(j-1)%5],
           imag(units[(j-1)%5]*units[j])/d[j],
           imag(units[(j-1)%5])/d[(j+1)%5]]
        for i,x in zip(J,c):
            v=lim(scales[j]*x)
            assert v.is_Rational and v>0
            B[i%5,j]=v
            Bz[i%5,j]=v*z**((i%5-i)//5)
        # Exact local first-order relation, using e=(physical-lift)/5.
        for b in [k,u]:
            assert len(b)==5
        assert sum(B[i%5,j]*k[i%5] for i in J)==0
        assert sum(B[i%5,j]*(u[i%5]+tau*((i%5-i)//5)*k[i%5]) for i in J)==0
        coeff=s.Matrix([[k[i%5] for i in J],
                        [u[i%5]/tau+((i%5-i)//5)*k[i%5]for i in J]])
        assert coeff.rank()==2
    A=B*B.T; M=s.expand(Bz*Bz.subs(z,1/z).T)
    Mp=s.simplify(M.diff(z).subs(z,1))
    assert A.rank()==4 and B.rank()==4 and min(A)>0
    assert A*k==s.zeros(5,1)
    assert A*(u/tau)==Mp*k
    assert B.T*(u/tau)+Bz.diff(z).subs(z,1).T*k==s.zeros(5,1)
    assert s.Matrix.hstack(k,u).rank()==2
    for i in range(5):
        for j in range(5):
            assert len(s.Add.make_args(M[i,j]))==1
    print("k",list(k),"tau",tau,"u",list(u),"A",A.tolist())
# One big angle near pi, all d_i bounded away from zero.
# theta_0=pi-2 arctan(11h), others=2 arctan(r h), sum r=10<11.
cases([-1/U(11),U(1),U(2),U(3),U(4)],
      [s.Integer(j)for j in range(1,6)],[1/h]*5,s.Integer(1))
# One zero d_0, split pi over angles adjacent to it.
# theta_0=pi/2, theta_4=pi/2-2 arctan(8h), inner r=1,2,3 sum6<8.
cases([I,U(1),U(2),U(3),I/U(8)],
      [h,s.Integer(2),s.Integer(3),s.Integer(4),s.Integer(5)],
      [1,1,1/h,1/h,1],I)
print("Both exact limiting rank-four charts: all five local rational lines and actual rational Laurent derivative identity.")
