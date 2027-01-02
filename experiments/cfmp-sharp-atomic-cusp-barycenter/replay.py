from fractions import Fraction as Q
from itertools import product
import sympy as s
t,c=s.symbols('t c', real=True)
assert s.factor(27*(1-t)**4-16*(1-2*t))==(3*t-1)**2*(3*t*t-10*t+11)
# cap weight and mean: integrate in z=cos θ on [c,1].
z=s.symbols('z',real=True)
w=(1-c)/2
assert s.simplify(s.integrate(z/2,(z,c,1))-w*(1-w))==0
# exact rational BCG inequality on all integer eigenvalue panels sum n
panels=0
for n in range(3,81):
    for a in range(1,n-1):
        for b in range(1,n-a):
            d=n-a-b
            if d<=0: continue
            h=(Q(a,n),Q(b,n),Q(d,n))
            lhs=64*h[0]*h[1]*h[2]
            rhs=27*((1-h[0])*(1-h[1])*(1-h[2]))**2
            assert lhs<=rhs
            assert (lhs==rhs)==(a==b==d)
            panels+=1
# cap trace and lower deficit: rational simplex partitions all weights <1/2.
caps=0
for n in range(4,61):
    for a in range(1,(n+1)//2):
        for b in range(1,(n+1)//2):
            for d in range(1,(n+1)//2):
                e=n-a-b-d
                if not 0<2*e<n: continue
                ws=[Q(k,n) for k in (a,b,d,e)]
                T=sum(w*(1-w)**2 for w in ws)
                assert 0<T<1 and 1-T>=Q(3,2)*sum(w*w for w in ws)>0
                caps+=1
print('PASS exact BCG determinant symbolic factor and cap integral;',panels,'rank3 eigenvalue panels,',caps,'four-cap rational trace panels')
