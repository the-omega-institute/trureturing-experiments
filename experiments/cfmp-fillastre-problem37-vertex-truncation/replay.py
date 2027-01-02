# Exact geometric controls for nested truncations and same-history shape variation.
from itertools import combinations,product
import sympy as S
t,a,b=S.symbols('t a b')
rt=S.sqrt
M=S.Matrix
# x>=0,y>=0,z>=0, x+y+z<=t, x+y+z>=a, x+2y+2z>=a+b.
normals=[M(v) for v in [(-1,0,0),(0,-1,0),(0,0,-1),(1,1,1),(-1,-1,-1),(-1,-2,-2)]]
hs=[0,0,0,t,-a,-a-b]
forms=[]
for I in combinations(range(6),3):
    A=M.vstack(*(normals[i].T for i in I))
    if A.det()!=0:
        forms.append(A.inv()*M([hs[i] for i in I]))
expected=[M(v) for v in [(t,0,0),(0,t,0),(0,0,t),(0,a,0),(0,0,a),(a+b,0,0),(a-b,b,0),(a-b,0,b)]]
def vertices(sub):
    valid=set()
    for v in forms:
        x=v.subs(sub)
        if all(n.dot(x)<=S.sympify(h).subs(sub) for n,h in zip(normals,hs)):
            valid.add(tuple(x))
    return valid
n=0
for ai,bi in product(range(1,20),range(0,20)):
    if bi>ai or ai+bi>20:continue
    sub={t:1,a:S.Rational(ai,20),b:S.Rational(bi,20)}
    assert vertices(sub)=={tuple(v.subs(sub)) for v in expected}
    n+=1
for sub in [{t:1,a:0,b:0},{t:1,a:1,b:0},{t:1,a:S.Rational(1,2),b:S.Rational(1,2)}]:
    assert vertices(sub)=={tuple(v.subs(sub)) for v in expected}
# Each local edge squared from its exact endpoint coordinate difference.
# 6 original, 3 first-cut, 3 second-cut.
pairs=[(0,5,(t-a-b)**2),(1,3,(t-a)**2),(2,4,(t-a)**2),
       (0,1,2*t*t),(0,2,2*t*t),(1,2,2*t*t),
       (3,4,2*a*a),(3,6,2*(a-b)**2),(4,7,2*(a-b)**2),
       (5,6,5*b*b),(5,7,5*b*b),(6,7,2*b*b)]
for i,j,r in pairs:
    v=expected[i]-expected[j]
    assert S.expand(v.dot(v)-r)==0

# Weighted surface area via oriented area vector: ball gives norm, segment [-v,v] gives |v·cross|.
O=M([0,0,0]); x=M([1,0,0]); y=M([0,1,0]); z=M([0,0,1])
def coeff(vertices,kind,v=None):
    def area(inds):
        p,q,r=(vertices[i] for i in inds)
        k=(q-p).cross(r-p)/2
        return S.sqrt(k.dot(k)) if kind=='ball' else abs(v.dot(k))
    base=sum(area(I) for I in combinations(range(4),3))/3
    cut=(sum(area((0,i,j)) for i,j in combinations(range(1,4),2))-area((1,2,3)))/3
    return S.simplify(base),S.simplify(cut)
second=[O,x,M([-1,1,0]),M([-1,0,1])]
A,k1=coeff([O,x,y,z],'ball'); _,k2=coeff(second,'ball')
assert S.simplify(A-(3+rt(3))/6)==0
assert S.simplify(k1-(3-rt(3))/6)==0
assert S.simplify(k2-(rt(3)-1)/6)==0
v=M([1,1,-2])
A1,c1=coeff([O,x,y,z],'seg',v); _,c2=coeff(second,'seg',v)
assert (A1,c1,c2)==(S.Rational(2,3),S.Rational(2,3),S.Rational(1,3))
q=A1*t*t-c1*a*a-c2*b*b
assert q.subs({t:1,a:1,b:0})==0
assert all(q.subs(sub)>0 for sub in [{t:1,a:0,b:0},{t:1,a:S.Rational(1,2),b:S.Rational(1,2)}])
# Independent cuts, same two original vertices, normalized depth fractions x,y:
# 0<=x<=A, 0<=y<=B, x+y<=1. Count corners by exact line intersections.
X,Y=S.symbols('X Y')
def corners(A,B):
    rows=[X,Y,A-X,B-Y,1-X-Y]; vs=set()
    for l,m in combinations(rows,2):
        sol=S.solve([l,m],(X,Y),dict=True)
        if len(sol)==1 and X in sol[0] and Y in sol[0]:
            p=sol[0]
            if all(r.subs(p)>=0 for r in rows):vs.add((p[X],p[Y]))
    return vs
assert len(corners(S.Rational(1),S.Rational(1)))==3
assert len(corners(S.Rational(3,4),S.Rational(3,4)))==5
assert len(corners(S.Rational(1,4),S.Rational(1,4)))==4
print('exact nested closed controls',n+3,'12 edge formulas; ball/segment forms, one actual null and triangle/pentagon/rectangle controls PASS')
