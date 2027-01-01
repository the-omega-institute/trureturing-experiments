import sympy as S
k,v,mu,r,t,V,M,R=S.symbols('k v mu r t V M R')
Hsum=(1+6*k*k+k**4)/8-(1+k*k)*v/2+4*k*mu-v**2/6
Hdiff=-k*(1+k*k-2*v)/2-4*mu
q=S.expand((k*k+r)*(2*Hsum-k*k-r)-Hdiff**2)
F=(r/4*k**4+4*mu*k**3-(r*v+r/2+4*v**2/3)*k*k+(8*mu*r+8*mu*v-4*mu)*k -16*mu**2-r*r-r*v**2/3-r*v+r/4)
assert S.expand(q-F)==0
for sign in [-1,1]:
 assert S.expand(F.subs(k,sign)+(r+v-sign*4*mu)**2+(1+r)*v*v/3)==0
qdiv=R/4*k**4+4*t*M*k**3-(t*t*R*V+R/2+4*t*t*V*V/3)*k*k+(8*t**3*M*R+8*t**3*M*V-4*t*M)*k-16*t**4*M*M-t*t*R*R-t**4*R*V*V/3-t*t*R*V+R/4
assert S.expand(F.subs({v:t*t*V,mu:t**3*M,r:t*t*R})-t*t*qdiv)==0
# Normalize third face quartic by c_A,R with ratios a,b.
c,a,b,eta=S.symbols('c a b eta', nonzero=True);lam=c**(-3);tau=b*eta
W=c*(1+1/a+1/b);U=c*c*(1/a+1/b+1/(a*b));VV=c**3/(a*b)
Rr=c/tau
P=(81*U*U-324*VV*W+648*W)*Rr**4+(432*U*VV-864*U-1728*W*W)*Rr**3+5184*U*W*Rr**2+(-3072*U*U-1536*VV*W+3072*W)*Rr+2048*U*VV-4096*U+1024*W*W
W0=a*b+a+b;U0=a+b+1;uv=a*b
cs=[81*U0**2-324*W0+648*lam*W0*uv,432*U0-lam*(864*U0*uv+1728*W0**2),5184*lam*U0*W0,lam*(-3072*U0**2-1536*W0)+3072*lam**2*W0*uv,2048*lam*U0-4096*lam**2*U0*uv+1024*lam**2*W0**2]
assert S.cancel(P*a*a*b*b*tau**4/c**8-sum(z*tau**i for i,z in enumerate(cs)))==0
h=(72*W*Rr-96*U)/(128+27*Rr**3)
va=c*h
gamma=eta*(72*W0-96*U0*tau)/(a*(27+128*lam*tau**3))
assert S.cancel(va-tau*gamma)==0
E=4*h*h*c*c/3-(h*Rr)*h*c+W*h-3*(h*Rr)**2/8
# sign factor E times positive scalar = eta times stable bracket
assert S.cancel(E/va*tau*tau*a*b - b*b*eta*(gamma*a*(4*tau*tau/3-tau-S.Rational(3,8))+W0*eta))==0
# lambda from span/skew direction
th=S.symbols('th');s=S.symbols('s');l=S.symbols('l')
x=[l,l+th*s,l+s];m=sum(x)/3; vv=sum((x0-m)**2 for x0 in x); mm=S.prod(x0-m for x0 in x)
assert S.factor(vv-2*(th*th-th+1)*s*s/3)==0
assert S.factor(mm-(th+1)*(1-2*th)*(2-th)*s**3/27)==0
assert S.factor((th*(1-th)*s**3)**2/vv**3-S.Rational(27,8)*th**2*(1-th)**2/(th**2-th+1)**3)==0
print('PASS quartic from exact Heron identities; exterior root negativity; divided-t polynomial; compact third shape polynomial; stable scale/mean-sign formulas; centered profile moments')
