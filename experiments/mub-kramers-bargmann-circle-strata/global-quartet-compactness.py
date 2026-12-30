import sympy as S
a,b,c=S.symbols('a b c',real=True)
edges={(0,1):a,(0,2):b,(0,3):c,(2,3):-a,(1,3):-b,(1,2):-c}
def ang(i,j):return edges[tuple(sorted((i,j)))]
from itertools import combinations
Sa,Sb,Sc,Da,Db,Dc=S.symbols('S_ab S_ac S_bc D_ab D_ac D_bc')
replace={S.sin(a+b):Sa,S.sin(a+c):Sb,S.sin(b+c):Sc,S.sin(a-b):Da,S.sin(a-c):Db,S.sin(b-c):Dc}
def width2(F,i):
    j,k=sorted(set(F)-{i})
    x=S.sin(ang(i,j)-ang(j,k))**2*S.sin(ang(i,k)-ang(j,k))**2
    return S.expand(x.xreplace(replace))
expected={(0,1,2):{0:Sb**2*Sc**2,1:Da**2*Sc**2,2:Da**2*Sb**2},
 (0,1,3):{0:Sa**2*Sc**2,1:Db**2*Sc**2,3:Db**2*Sa**2},
 (0,2,3):{0:Sa**2*Sb**2,2:Dc**2*Sb**2,3:Dc**2*Sa**2},
 (1,2,3):{1:Da**2*Db**2,2:Da**2*Dc**2,3:Db**2*Dc**2}}
for F in combinations(range(4),3):
    for i in F:assert S.expand(width2(F,i)-expected[F][i])==0
for j,form in [(1,Sc**4*(Sb**2*Db**2-Sa**2*Da**2)),(2,Sb**4*(Sc**2*Dc**2-Sa**2*Da**2)),(3,Sa**4*(Sc**2*Dc**2-Sb**2*Db**2))]:
    F,Fp=[F for F in expected if {0,j}<=set(F)]
    assert S.expand(expected[F][0]*expected[Fp][j]-expected[Fp][0]*expected[F][j]-form)==0
for x,y in [(a,b),(a,c),(b,c)]:
    assert S.trigsimp(S.sin(x+y)*S.sin(x-y)-(S.sin(x)**2-S.sin(y)**2))==0
x,y,z=S.symbols('x y z')
assert S.expand(-S.Rational(27,4)*(-(2*y*z-x)/9-x/27)-(S.Rational(3,2)*y*z-x/2))==0
print('PASS exact width table, three face coherence factors and quaternion real-product coefficient')
