import sympy as s
from fractions import Fraction as F
a,z,T,u,V,W,K=s.symbols("a z T u V W K")
R=s.resultant(T*T-2*u*T+u*u-V,K*K-2*u*K*T+(u*u-W)*T*T,T)
U=s.symbols("U")
Rp=K**4-4*K**3*U-2*K*K*V*W-2*K*K*V*U-2*K*K*W*U+6*K*K*U*U-4*K*V*W*U+4*K*V*U*U+4*K*W*U*U-4*K*U**3+V*V*W*W-2*V*V*W*U+V*V*U*U-2*V*W*W*U+4*V*W*U*U-2*V*U**3+W*W*U*U-2*W*U**3+U**4
assert s.expand(R-Rp.subs(U,u*u))==0
H=[2*a*a*z*z-a*a-2*a*z+1,a**4+4*a**3*z*z-4*a**3*z-4*a**3+4*a*a*z*z+2*a*a-4*a*z+1,(a*a+1)*z-2*a]
L=[H[2],a**4-4*a**3*z+4*a*a*z*z+2*a*a+4*a*z*z-4*a*z-4*a+1,a*a-2*a*z+2*z*z-1]
f=(a+1)**4/(z+1)**2
factors=[[f/a**2,f/(4*a**4),z*f/a**4],[z*f/a**2,f/(4*a**4),f/a**4]]
for i,A in enumerate([a,1/a]):
    for j,(B,C) in enumerate([(a,a),(a,1/a),(1/a,1/a)]):
        P=A*(1+z)/2; UU=A-P; KK=(A+1)**2/(4*P); S=P-A-1+KK
        E=Rp.subs({U:UU,K:KK,V:B-S,W:C-S},simultaneous=True)
        assert s.cancel(E-factors[i][j]*[H,L][i][j])==0
m=a-1;p=a+1
expected=[[-m**3*p**3,4*a*a*m**3*p*p*(a**5+a**4-a**3-5*a*a-4*a-4),4*m**4*p**4],
[m*m*p*p*(a**4-4*a**3-2*a*a+1),16*a*a*m**6*p**6,4*m**3*p*p*(4*a**5+4*a**4+5*a**3+a*a-a-1)],
[0,m*m*p*p*(a**4-2*a*a-4*a+1),m**3*p**3]]
for i,h in enumerate(H):
    for j,l in enumerate(L):
        assert s.expand(s.resultant(h,l,z)-expected[i][j])==0
assert 1-F(44,49)**2/2>F(5,9)>F(1,2)
assert F(5,3)*(F(44,49)-1+F(44,49)**2/2)<1
assert 3*(1-F(44,49)**2/2)/F(5,3)>1
x=s.symbols("x")
assert s.expand((a**5+a**4-a**3-5*a*a-4*a-4).subs(a,1+x))==x**5+6*x**4+13*x**3+8*x**2-8*x-12
q=F(2,3);assert q**5+6*q**4+13*q**3+8*q**2<12
assert F(25,9)-2==F(7,9)
assert (F(35,27)-4)+1<0
print("PASS: first elimination, six exact substitutions, nine exact resultants, rational angular/sign controls")
