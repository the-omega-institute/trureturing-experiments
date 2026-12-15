# Exact check: dynamics commuting with factor-wise gates and with relabelling the three cells.
import sympy as sp
from sympy.physics.quantum import TensorProduct as TP
I=sp.I; h=sp.Rational(1,2); E2=sp.eye(2)
def su2(a,b,c,d): return sp.Matrix([[a+b*I, c+d*I],[-c+d*I, a-b*I]])
def perm(p):                                  # permutation of the three cells as an 8x8 matrix
    M=sp.zeros(8,8)
    for k in range(8):
        bits=[(k>>2)&1,(k>>1)&1,k&1]; nb=[bits[p[0]],bits[p[1]],bits[p[2]]]
        M[nb[0]*4+nb[1]*2+nb[2],k]=1
    return M
S12,S23,S13=perm((1,0,2)),perm((0,2,1)),perm((2,1,0))
def commutant(ops):
    X=sp.Matrix(8,8,sp.symbols('x0:64')); eqs=[]
    for A in ops: eqs+=list(A*X-X*A)
    M,_=sp.linear_eq_to_matrix(eqs,list(X)); return M.nullspace()
# (a) continuous common gates: Lie algebra generators sigma (x) 1 (x) 1 + ...
sig=[sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-I],[I,0]]),sp.Matrix([[1,0],[0,-1]])]
gens=[TP(s,E2,E2)+TP(E2,s,E2)+TP(E2,E2,s) for s in sig]
ca=commutant(gens); print('commutant of all factor-wise SU(2) gates: dim',len(ca))
cb=commutant(gens+[S12,S23]); print('  ... and of relabelling the cells: dim',len(cb))
H=S12+S23+S13
P32=H/3; P12=sp.eye(8)-P32
assert P32*P32==P32 and P32.rank()==4 and P12.rank()==4
B=sp.Matrix.hstack(*[sp.Matrix(v) for v in cb]); T=sp.Matrix.hstack(sp.Matrix(list(P32)),sp.Matrix(list(P12)))
assert sp.Matrix.hstack(B,T).rank()==2 and T.rank()==2
print('  central algebra = span{P_3/2, P_1/2}, with P_3/2 = (S12+S23+S13)/3')
# (b) only the finite Hurwitz gates g(x)g(x)g, g in 2T (generators i, j, (1+i+j+k)/2)
G=[su2(0,1,0,0),su2(0,0,1,0),su2(h,h,h,h)]
cc=commutant([TP(g,g,g) for g in G]); print('commutant of the finite Hurwitz gates: dim',len(cc))
cd=commutant([TP(g,g,g) for g in G]+[S12,S23]); print('  ... and of relabelling: dim',len(cd))
# (c) the one-parameter law U(phi)=P_3/2+e^{i phi}P_1/2 on the one-flip seed |001>
c=sp.symbols('c',real=True)            # c = cos(phi)
z=sp.symbols('z')                      # z = e^{i phi}
psi=(P32+z*P12)*sp.Matrix([0,1,0,0,0,0,0,0])
a,b=psi[1],psi[2]; assert psi[4]==b and all(psi[k]==0 for k in (0,3,5,6,7))
bb=sp.simplify((b*b.subs(z,1/z)).subs(z+1/z,2*c)); bb=sp.simplify(sp.expand(b*b.subs(z,1/z)).subs({z:sp.exp(I*sp.acos(c))}))
print('|b|^2 =',sp.simplify(bb),' (= (2-2cos phi)/9)')
assert sp.simplify(bb-(2-2*c)/9)==0
print('eta_1 = eta_2 = 2|b|^2 = (4-4cos phi)/9 ; max 8/9 at phi = pi')
print('eta_3 = 1-|1-4|b|^2| = eta_1+eta_2 while 4|b|^2 <= 1, i.e. cos phi >= -1/8 ; at phi = pi it is 2/9')
# (d) real rational beat: K U K = U forces e^{i phi} = +-1; the nontrivial one is U_pi = 2 P_3/2 - 1
Upi = 2*P32 - sp.eye(8)
assert Upi*Upi == sp.eye(8) and Upi.T == Upi and all(x.is_integer for x in 3*Upi)
v = 3*Upi*sp.Matrix([0,1,0,0,0,0,0,0]); print('3 U_pi |001> =', list(v))
assert list(v) == [0,-1,2,0,2,0,0,0]
for g in G: assert TP(g,g,g)*Upi == Upi*TP(g,g,g)
print('U_pi is a rational real involution commuting with the Hurwitz gates; 3 U_pi is an integer matrix')
