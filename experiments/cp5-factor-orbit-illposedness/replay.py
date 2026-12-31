"""Exact symbolic and rational replay for the CP5 reconstruction separation."""
import sympy as S
from itertools import combinations,permutations
t=S.symbols('t');r=S.Rational
s=[r(3,5),2*t/(1+t*t),r(3,5),r(3,5),r(3,5)]
c=[r(4,5),(1-t*t)/(1+t*t),r(4,5),r(4,5),r(4,5)]
T=S.eye(5);V=S.zeros(5)
for j in range(5):
    a,b=(j+1)%5,(j+2)%5
    T[j,a]=T[a,j]=-c[j]
    T[j,b]=T[b,j]=c[j]*c[a]-s[j]*s[a]
    V[j,j]=s[a];V[a,j]=s[j]*c[a]+c[j]*s[a];V[b,j]=s[j]
eq=lambda a,b:S.factor(a-b)==0
assert eq(V.det(),648*t*(24*t-7)**2/(390625*(1+t*t)**2))
cyclic={tuple(sorted((j,(j+1)%5,(j+2)%5)))for j in range(5)}
typeA={(0,1,3),(0,2,3),(0,2,4),(1,3,4)}
typeB={(1,2,4)}
D_A=-4*(3*t-4)*(3*t+4)*(24*t-7)/(625*(1+t*t)**2)
D_B=4*(24*t-7)*(24*t+7)/(625*(1+t*t)**2)
N_A=729*t**4+270*t**3+873*t**2+870*t-31
Q_A=-N_A/((3*t-4)*(3*t+4)*(24*t-7))
Q_B=25*(36*t*t+11)/((24*t-7)*(24*t+7))
for I in combinations(range(5),3):
    M=T.extract(I,I)
    if I in cyclic:
        assert eq(M.det(),0)
        j=next(j for j in range(5)if set(I)=={j,(j+1)%5,(j+2)%5})
        assert all(eq(z,0)for z in M*V.extract(I,[j]))
    elif I in typeA:
        assert eq(M.det(),D_A)
        assert eq(sum(M.inv()*S.ones(3,1)),Q_A)
    else:
        assert I in typeB and eq(M.det(),D_B)
        b=M.inv()*S.ones(3,1)
        assert eq(sum(b),Q_B)
        assert eq(b[2],25*(18*t*t-7)/((24*t-7)*(24*t+7)))
D4=[
-16*t*t*(24*t-7)**2/(625*(1+t*t)**4),
-36*(24*t-7)**2/(15625*(1+t*t)**2),
-36*(3*t+4)**2*(24*t-7)**2/(390625*(1+t*t)**2),
-36*(3*t+4)**2*(24*t-7)**2/(390625*(1+t*t)**2),
-36*(24*t-7)**2/(15625*(1+t*t)**2)]
Q4=[
-(1+t*t)*(81*t*t+30*t+16)/(t*t*(24*t-7)),
-50*(6*t+5)/(24*t-7),
-50*(18*t*t-15*t+38)/((3*t+4)*(24*t-7)),
-50*(18*t*t-15*t+38)/((3*t+4)*(24*t-7)),
-50*(6*t+5)/(24*t-7)]
for I,D,Q in zip(combinations(range(5),4),D4,Q4):
    M=T.extract(I,I);assert eq(M.det(),D)
    assert eq(sum(M.inv()*S.ones(4,1)),Q)
assert eq(T.det(),-16*(3*t+4)**2*(24*t-7)**3/(390625*(1+t*t)**4))
assert eq(sum(T.inv()*S.ones(5,1)),-25*(108*t**3+54*t*t+108*t+79)/((3*t+4)**2*(24*t-7)))
assert N_A.subs(t,r(1,100))<0
alpha=S.diag(r(5,3),r(40,3),10,10,10)
beta=S.diag(r(20,3),r(35,3),10,10,10)
B=V*alpha;C=V*beta
A=B*B.T;E=C*C.T
assert all(eq(z,0)for z in (A-E).subs(t,0))
assert eq(S.trace(A),S.trace(E))
assert eq((A-E)[0,0],-15*(10*t/(3*(1+t*t)))**2)
assert eq(S.trace(A).subs(t,0),r(15562,25))
assert S.trace(A).subs(t,0)>400
count=0
for den in [101,127,199,257,509,1009,10007,100003]:
    x=r(1,den);b=B.subs(t,x);c1=C.subs(t,x);a=b*b.T;e=c1*c1.T
    h=S.trace(a);assert 400<h<800 and h==S.trace(e)
    assert b.det()!=0 and c1.det()!=0
    assert all(z>0 for z in a)and all(z>0 for z in e)
    assert S.trace(T.subs(t,x)*a)==0 and S.trace(T.subs(t,x)*e)==0
    assert 0<sum(z*z for z in a-e)/h**2<4*x*x
    assert sum(b[i,0]**2 for i in range(5))<4
    assert all(sum(c1[i,j]**2 for i in range(5))>25 for j in range(5))
    for p in permutations(range(5)):
        assert sum((b[i,j]-c1[i,p[j]])**2 for i in range(5)for j in range(5))/h>r(1,100)
        count+=1
print("PASS: symbolic determinants/stationarity, 8 rational panels, ",count,"permutation distances; exact trace 15562/25 at t=0")
