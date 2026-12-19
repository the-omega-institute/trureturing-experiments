from itertools import product
import sympy as sp

I, Q = sp.I, sp.Rational
h, t, L = sp.symbols("h t L", real=True)
u = 1 - h
axes = (sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -I], [I, 0]]), sp.diag(1, -1))
X, Y, Z = axes
eye = sp.eye(4)
pairs = tuple(product(range(4), repeat=2))

def zero(M):
    return all(sp.cancel(z) == 0 for z in M)

def E(i, j):
    M = sp.zeros(4)
    M[i, j] = 1
    return M

def vec(M):
    return sp.Matrix([M[o, r] for r, o in pairs])

def comm(U, M):
    return U*M - M*U

left = [sp.kronecker_product(a, sp.eye(2)) for a in axes]
right = [sp.kronecker_product(sp.eye(2), a) for a in axes]
rot = (sp.eye(2) - I*(X+Y+Z))/2
G = sp.kronecker_product(sp.eye(2), rot)
assert zero(rot.H*rot-sp.eye(2))
for a, b in zip(axes, (Y, Z, X)):
    assert zero(rot*a*rot.H-b)
singlet = sp.Matrix([0, 1, -1, 0])/sp.sqrt(2)
frame = sp.Matrix.hstack(singlet, *(a*singlet for a in left))
assert zero(frame.H*frame-eye)

def channel(M, right_axes):
    double = sum((k*comm(a, comm(b, M))
                  for k, a, b in zip((1,1,h), left, right_axes)), sp.zeros(4))
    return sp.trace(M)*eye/4 - t*double/4

def choi(right_axes):
    blocks = {pair: channel(E(*pair), right_axes)/4 for pair in pairs}
    return sp.Matrix(16, 16, lambda a,b:
                     blocks[pairs[a][0], pairs[b][0]][pairs[a][1], pairs[b][1]])

g = sp.Matrix([-2-h, h, h, 2-h])
ones = sp.ones(4, 1)
B = (g*ones.T + ones*g.T)/4
W = sp.zeros(16)
for i, j in pairs:
    W[5*i, 5*j] = B[i, j]
for i, j, k, weight in ((1,2,3,1),(2,1,3,1),(3,1,2,h)):
    symmetric = vec(E(0,i)+E(i,0))
    skew = vec(E(j,k)-E(k,j))
    W += weight*(symmetric*symmetric.T-skew*skew.T)/2

for V, right_axes in ((frame, right), (G*frame, right[1:]+right[:1])):
    lift = sp.Matrix.hstack(*(vec(V*E(o,r)*V.H) for r,o in pairs))
    assert zero(lift.H*lift-sp.eye(16))
    difference = (lift.H*choi(right_axes)*lift-sp.eye(16)/16+t*W/4).applyfunc(lambda v: sp.factor(sp.expand(v)))
    assert difference.is_zero_matrix, [(i, j, difference[i,j]) for i,j in product(range(16), repeat=2) if difference[i,j] != 0][:12]

# The congruence D F D or row reflection U F gives the same diagonal block.
U = sp.diag(-1,1,1,1)
D = sp.diag(I,1,1,1)
Bprime = U*B*U
assert Bprime == sp.Matrix([[-1-h/2,Q(1,2),Q(1,2),h/2],
                            [Q(1,2),h/2,h/2,Q(1,2)],
                            [Q(1,2),h/2,h/2,Q(1,2)],
                            [h/2,Q(1,2),Q(1,2),1-h/2]])
H = sp.Matrix([[L+1+h/2,L-Q(3,2),-h/2],
               [L-Q(3,2),L-h/2,-Q(1,2)],
               [-h/2,-Q(1,2),L-1+h/2]])
P = 8*L**2-(13-4*h+h**2)*L+4-3*h
assert sp.factor(H.det()-P/2) == 0
T = sp.Matrix([[1,0,0],[-1,1,0],[0,0,1]])
M = T.T*H*T
assert M[0,0] == 4
schur = M[1:,1:]-M[1:,0]*M[0,1:]/4
assert zero(schur.diff(L)-sp.eye(2))
assert sp.factor(P.subs(L,1)-(-1+h-h*h)) == 0
assert sp.factor(P.subs(L,Q(5,4))-(1+u/2-5*u*u/4)) == 0
assert sp.factor(P.subs(L,Q(9,8))+(3*u-1)**2/8) == 0

den = 2*L*(u+2)-u*u-4*u-2
r = (4*L*L-4*L-u*u)/den
d = (2+2*u-u*u-2*L*u)/den
f = sp.Matrix([r,1-r,d])
assert zero(H*f-sp.Matrix([2*P/den,0,0]))
assert sp.factor(L*d-L+r-u*(6*L-4*L*L-u)/den) == 0
R411_r = (3-h-2*u/(4*(L-1+h/2)))/(2*(4-u*u/(4*(L-1+h/2))))
assert sp.rem(sp.fraction(sp.factor(R411_r-r))[0], P, L) == 0

indices = [0,1,3]
w_scaled = sp.Matrix([L-1,L,L,(L-r)/d])
N = L*eye-Bprime-sp.diag(*(z**2/L for z in w_scaled))+w_scaled*w_scaled.T/(2*L)
assert zero((N[:,1]-N[:,2]))
Nred = N.extract(indices,indices)
assert zero(Nred*f-H*f)
print('Complex weighted identities passed.', flush=True)
assert sp.factor(Nred[:2,:2].det()-u*(2*L-1)/L-P/(4*L)) == 0

# Real sector relations use s=2(mu-h/2) and h=2mu-s.
s = sp.symbols("s", positive=True)
h_real = 2*L-s
real_relation = s*(2*(L-1)+h_real)-1
real_w_scaled = sp.Matrix([(1+h*s)/2,L,L,L/s])
N_real = L*eye-Bprime-sp.diag(*(z**2/L for z in real_w_scaled))+real_w_scaled*real_w_scaled.T/(2*L)
assert zero(N_real[:,1]-N_real[:,2])
f_real = sp.Matrix([0,1,s])
assert zero((N_real.extract(indices,indices)*f_real).subs(h,h_real)
            -sp.Matrix([0,0,real_relation/2]))

def equal(a,b):
    return sp.simplify(a-b) == 0

F = G*frame
J = choi(right[1:]+right[:1])
h0 = Q(2,3)
L0 = Q(9,8)
assert P.subs({h:h0,L:L0}) == 0
assert r.subs({h:h0,L:L0}) == Q(1,4) and d.subs({h:h0,L:L0}) == 1
mixed = -E(0,0)/4+3*E(1,1)/4+I*sp.sqrt(3)*(E(0,1)+E(1,0))/4+E(3,3)
assert mixed.rank() == 2 and sp.trace(mixed.H*mixed) == 2
mixed_phys = F*mixed*F.H
def unit_pair(A, h_value, t_value):
    v = vec(A).applyfunc(sp.expand)
    J_value = J.subs({h:h_value,t:t_value}).applyfunc(sp.expand)
    return sp.simplify(sp.expand((v.H*J_value*v)[0])/sp.expand((v.H*v)[0]))
assert unit_pair(mixed_phys,h0,Q(2,9)) == 0
assert unit_pair(mixed_phys,h0,Q(7,30)) == -Q(1,320)
assert unit_pair(F*sp.diag(0,1,1,1)*F.H,h0,Q(2,9)) == -Q(5,432)

print('Physical unit Choi controls passed.', flush=True)

# Check the amplification using independently normalized physical columns.
y = F*sp.Matrix([I/2,sp.sqrt(3)/2,0,0])/sp.sqrt(2)
x = F*sp.Matrix([-I/2,sp.sqrt(3)/2,0,0])/sp.sqrt(2)
e3 = F[:,3]/sp.sqrt(2)
inputs, tests = (x,e3), (y,e3)
assert equal(sum((a.H*a)[0] for a in inputs),1)
assert equal(sum((a.H*a)[0] for a in tests),1)
assert zero(y*x.H+e3*e3.H-mixed_phys/2)
amplified = sum((tests[i].H*channel(inputs[i]*inputs[j].H,right[1:]+right[:1])
                 *tests[j])[0] for i,j in product(range(2),repeat=2))
assert sp.simplify(amplified.subs({h:h0,t:Q(7,30)})) == -Q(1,160)

for h_value, L_value in ((0,(13+sp.sqrt(41))/16),(1,(5+sp.sqrt(17))/8)):
    assert equal(P.subs({h:h_value,L:L_value}),0)
assert equal(r.subs({h:1,L:(5+sp.sqrt(17))/8}),Q(1,4))
assert equal(d.subs({h:1,L:(5+sp.sqrt(17))/8}),(sp.sqrt(17)-1)/4)
mu0 = (3+sp.sqrt(10))/6
s0 = 2*(mu0-h0/2)
assert (1-4*Q(7,30)*mu0).is_positive
assert unit_pair(F*sp.diag(0,1,0,s0)*F.H,h0,1/(4*mu0)) == 0
print("32 normalized physical matrix units, both calibrated sectors, continuum identities, and exact rank-two and rank-three controls passed.")

# Exact branch-join and negative-half checks.
def anisotropy(x):
    return 2*x - 2 - 1/(2*x)

def real_piece(a, lam):
    z = 1/(4*(lam-1-a/2))
    u = 3+a-2*z*(1+a)
    c = 4-z*(1+a)**2
    return z-lam-a/2+u*u/(4*c), u/(2*c)

def join_polynomial(x):
    return 16*x**4-32*x**3+4*x**2+8*x+7

lo, hi = Q(49,40), Q(613,500)
assert join_polynomial(lo) > 0 > join_polynomial(hi)
assert anisotropy(hi) < Q(1,20)
assert real_piece(anisotropy(lo), lo)[0] == Q(20923,13957060)
assert real_piece(anisotropy(hi), hi)[0] == -Q(1375044207,12754729909750)
for _ in range(45):
    middle = (lo+hi)/2
    if join_polynomial(middle) > 0:
        lo = middle
    else:
        hi = middle
assert Q(-440130249169,10**13) < -anisotropy(hi) < -anisotropy(lo) < Q(-440130249168,10**13)

assert anisotropy(Q(32,25)) == Q(271,1600) < Q(17,100)
assert real_piece(Q(0), Q(1217,1000))[0] == -Q(866,38625)
assert (Q(1207,1000)-Q(1,2))**2-(Q(129,100)+1)*(Q(250,1207)+Q(1,100)) == Q(3177443,1207000000)
assert 4*Q(32,25)**2*(Q(32,25)-1) > 1
assert Q(1207,1000)**2-Q(1207,1000)-Q(1,4) < 0
assert Q(5,3)**2-3*Q(5,3)/2-Q(1,4) > 0
a = Q(7,198)
def negative_branch_polynomial(lam):
    return 8*lam*lam-(13+4*a+a*a)*lam+4+3*a
assert negative_branch_polynomial(Q(12232466,10**7)) < 0 < negative_branch_polynomial(Q(12232467,10**7))
assert Q(3929,3212) < Q(12232466,10**7)
assert real_piece(a,Q(11,9))[0] == Q(4642,776511)

# Recompute both prior extension endpoints in their physical normalization.
for x,endpoint_h,pairing in (
    (Q(77,50),-Q(1454,1925),-Q(95033,2601000)),
    (Q(12783,10000),-Q(10575089,63915000),-Q(53318640187,15811754450000)),
):
    assert endpoint_h == -anisotropy(x)
    physical = lambda t: (1-4*t*x)*(1+4*x*x)/(4*(1+2*x)**2)
    assert physical(1/(4*x)) == 0
    assert physical(Q(1,5)) == pairing


for x, axial, gain, floor in (
    (Q(49,40), Q(8779,4000), Q(102841,78400000), -Q(2571025,223463089241)),
    (Q(11,9), Q(355,162), Q(18841,3207600), -Q(1526121,29479278400)),
):
    height = -anisotropy(x)
    overlap = Q(1,10)
    assert axial == 2*x*(1-(1-height)*overlap)
    witness = -overlap*E(0,0)+(1-overlap)*E(1,1)+axial*E(3,3)
    witness += I*Q(3,10)*(E(0,1)+E(1,0))
    assert witness.rank() == 2
    assert sp.trace(witness.H*witness) == 1+axial**2
    assert unit_pair(F*witness*F.H,height,1/(4*x)) == floor
    assert -gain/(16*x*(1+axial**2)) == floor
print("Negative-half join and two calibrated rank-two controls passed.")
