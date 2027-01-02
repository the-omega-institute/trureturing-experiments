# Exact algebraic checks used in the global variational-volume proof, not an analytic proof.
import sympy as S
a,b,c,d,e,f=S.symbols('a b c d e f')
p=S.symbols('p')
sol=S.linsolve([a+b+c-p,a+e+f-p,b+d+f-p,c+d+e-p],(a,b,c,d,e,f))
print('ideal angle face',sol)
assert sol==S.FiniteSet((d,e,p-d-e,d,e,p-d-e)) or sol==S.FiniteSet((p-e-f,e,f,p-e-f,e,f))
# cot(A+B+C)=infinity => cot C=(1-cot A*cot B)/(cot A+cot B)
u,v=S.symbols('u v'); w=(1-u*v)/(u+v)
assert S.cancel((u+w)*(v+w)-w*w)==1
# N,E,h incidence exact
N,E,h,F=S.symbols('N E h F')
D=S.expand(6*N-6*(N-h))
assert D==6*h
assert S.simplify((2*p*(N-h)/6)/(N-F) - (2*p*F/6)/(N-F) - (p/3-p*h/(3*(N-F))))==0
print('all exact algebraic controls PASS')
