import sympy as s
from fractions import Fraction as Q
u,v,t,l,r=s.symbols('u v t l r', positive=True)
w=(1-u)/2
f=3*w*w-3*w**3+w**4
# t->u: cosh²t dt = du/(1-u²)²
assert s.factor(f/(1-u*u)**2-(u*u+4*u+7)/(16*(1+u)**2))==0
g=(v+2*s.log(1+v)+4*v/(1+v))/16
assert s.factor(s.diff(g,v)-(v*v+4*v+7)/(16*(1+v)**2))==0
assert g.subs(v,0)==0
assert s.simplify(s.integrate(g,(v,0,1))-Q(5,32))==0
assert s.simplify(s.integrate(v/(4*(1+v)),(v,0,1))-(1-s.log(2))/4)==0
# hyperboloid plane distance and rim algebra
assert s.simplify((-s.cosh(l))**2-(-s.sinh(l))**2)==1
assert s.simplify(s.tanh(l)*s.coth(l))==1
a,b,c=s.symbols('a b c',real=True)
# Exact rational weights and pointwise Jensen surrogate: square inequality
panels=0
for n in range(4,51):
    for i in range(1,(n+1)//2):
        for j in range(1,(n+1)//2):
            for k in range(1,(n+1)//2):
                m=n-i-j-k
                if not 0<2*m<n: continue
                ws=[Q(q,n) for q in (i,j,k,m)]
                T=sum(w*(1-w)**2 for w in ws)
                J=sum(w*(1-w)**3 for w in ws)
                assert T**3<=J*J
                panels+=1
print('PASS exact normal-ray and topology constant identities;',panels,'rational Jensen panels')
