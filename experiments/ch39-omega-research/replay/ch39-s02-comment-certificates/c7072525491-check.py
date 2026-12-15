# Independent replay for note 7072525491 (five-node round-trip probability gap).
# The ten coefficients H_ij come from an external comment (not in the note), so S2=sum H^2
# cannot be recomputed. We check: (1) the arithmetic gap = (5/8 - S2)/20 on the stated S2 interval,
# (2) the frame (Gram) bound sum_{i<j} s_ij^2 >= (n^2/d - n)/2 that yields 5/8 (needs d=4),
# (3) the per-pair formula in the standard Lueders sequential +-1 measurement model,
# (4) max >= average step.
from flint import arb, ctx
from fractions import Fraction as Fr
import numpy as np
ctx.prec = 256

# (1) gap interval from the stated S2 bracket
S2lo = arb('0.0681024569720959952501430099350'); S2hi = arb('0.0681024569720959952501430099351')
glo = (arb(5)/8 - S2hi)/20; ghi = (arb(5)/8 - S2lo)/20
print('gap interval from stated S2 bracket:', glo.str(35), ghi.str(35))
assert arb('0.0278448771513952002374928495032') < glo and ghi < arb('0.0278448771513952002374928495033')
assert glo > arb('0.02784487')
print('OK gap > 0.02784487 follows from stated S2 bracket')

# (2) Gram/frame bound: for n unit vectors in R^d, ||G||_F^2 >= (tr G)^2/rank >= n^2/d
def bound(n, d): return (Fr(n*n, d) - n)/2
print('frame bound n=5,d=4:', bound(5,4), ' n=5,d=3:', bound(5,3), ' n=5,d=2:', bound(5,2))
assert bound(5,4) == Fr(5,8)
rng = np.random.default_rng(1)
mn = 1e9
for _ in range(20000):
    V = rng.normal(size=(5,4)); V /= np.linalg.norm(V, axis=1)[:,None]
    G = V@V.T; s = sum(G[i,j]**2 for i in range(5) for j in range(i+1,5))
    mn = min(mn, s)
print('min over 20000 random 5-tuples in R^4 of sum s_ij^2 =', mn)
assert mn >= 5/8 - 1e-12
# tight frame in R^4 attains 5/8: rows of a 5x4 matrix with orthonormal columns scaled
Q,_ = np.linalg.qr(rng.normal(size=(5,5)))
# equal-norm tight frame: simplex vectors of R^4 (5 vectors with pairwise dot -1/4)
E = np.eye(5) - 1/5; U,Sv,_ = np.linalg.svd(E); V = U[:,:4]*np.sqrt(Sv[:4]); V/=np.linalg.norm(V,axis=1)[:,None]
G = V@V.T; s = sum(G[i,j]**2 for i in range(5) for j in range(i+1,5))
print('regular simplex in R^4: sum s_ij^2 =', s)
assert abs(s - 5/8) < 1e-12
# in R^3 the bound would be 5/3 instead
mn3 = 1e9
for _ in range(20000):
    V = rng.normal(size=(5,3)); V /= np.linalg.norm(V, axis=1)[:,None]
    G = V@V.T; mn3 = min(mn3, sum(G[i,j]**2 for i in range(5) for j in range(i+1,5)))
print('min in R^3 (for comparison, bound 5/3):', mn3)
assert mn3 >= 5/3 - 1e-12

# (3) Lueders i->j->i with +-1 outcomes for qubit observables a.sigma, b.sigma: P(first=last) = (1+(a.b)^2)/2
import itertools
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex)
def proj(a, e): return (np.eye(2) + e*(a[0]*sx+a[1]*sy+a[2]*sz))/2
for _ in range(50):
    a=rng.normal(size=3); a/=np.linalg.norm(a); b=rng.normal(size=3); b/=np.linalg.norm(b)
    psi=rng.normal(size=2)+1j*rng.normal(size=2); psi/=np.linalg.norm(psi); rho=np.outer(psi,psi.conj())
    P=0
    for e1,e2 in itertools.product([1,-1],[1,-1]):
        K = proj(a,e1)@proj(b,e2)@proj(a,e1)
        P += np.trace(K@rho@K.conj().T).real
    assert abs(P - (1+np.dot(a,b)**2)/2) < 1e-12
print('OK Lueders model: P(first=last)=(1+s^2)/2, hence mixture minus fixed-H difference = (E s^2 - H^2)/2')

# (4) max over 10 pairs >= mean: max_d >= (sum_E s^2 - sum H^2)/(2*10) >= (5/8 - S2)/20
print('OK (5/8 - S2)/2 /10 = (5/8 - S2)/20 (exact):', (Fr(5,8)-Fr(0))/2/10 == Fr(5,8)/20)
assert (Fr(5,8))/2/10 == Fr(5,8)/20
print('ALL CHECKS PASSED')
