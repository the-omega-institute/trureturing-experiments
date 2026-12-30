import sympy as s
X,h,q,W,U,V,R,z=s.symbols('X h q W U V R z')
E=4*h*h*X*X/3-q*h*X+W*h-3*q*q/8
F=E**2-s.Rational(16,3)*h**3*(2*h*X/3-q+1)*(X**3/2-1)
fc=[-8*h**3/3,8*W*h**3/3,h*(-72*W*h*q+128*h**3+27*q**3)/36,W*W*h*h-3*W*h*q*q/4-16*h**3*q/3+16*h**3/3+9*q**4/64]
assert s.expand(F-sum(c*X**(3-i) for i,c in enumerate(fc)))==0
H=(72*W*R-96*U)/(128+27*R**3)
assert s.factor((fc[2]+8*h**3*U/3).subs(q,R*h).subs(h,H))==0
P=(81*U**2-324*V*W+648*W)*R**4+(432*U*V-864*U-1728*W**2)*R**3+5184*U*W*R**2+(-3072*U**2-1536*V*W+3072*W)*R+2048*U*V-4096*U+1024*W**2
G=W*W/h-3*W*R*R/4-16*R*h/3+s.Rational(16,3)+9*R**4*h/64-8*V/3
assert s.factor(G.subs(h,H)*3*(27*R**3+128)*(3*R*W-4*U)-2*P)==0
A=U**3-3*U*V*W+6*U*W-4*W**3;B=U**3-2*U*V*W+4*U*W-2*W**3
coeff=[81*(U*U-4*V*W+8*W),432*A/W,864*U*B/W**2,768*(U**3+2*W**3)*(U*U-V*W+2*W)/W**3,256*(U**3+2*W**3)**2/W**4]
assert s.expand(P.subs(R,z+4*U/(3*W))-sum(c*z**(4-i) for i,c in enumerate(coeff)))==0
assert s.expand(B-A-(U*W*(V-2)+2*W**3))==0
print('Exact cubic, quartic elimination, shifted coefficient and two-root certificate PASS')
