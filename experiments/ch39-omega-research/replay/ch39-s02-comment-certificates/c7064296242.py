from flint import acb,arb,arb_mat,ctx
from scipy.optimize import linprog
import numpy as np
ctx.prec=140
z=[acb.zeta_zero(i).imag for i in range(1,101)]
logs=[arb(2).log(),arb(3).log(),(arb(3)/2).log()]
base=[[(t*u).cos() for u in logs] for t in z]
def mat(n):
 extra=[(arb(n)/k).log() for k in (1,2,3)]
 return [row+[(t*u).cos() for u in extra] for row,t in zip(base[:14],z)]
def check(rows,ids):
 M=arb_mat([[1]+rows[j-1] for j in ids])
 rhs=arb_mat([[1]]+[[0]]*len(rows[0]))
 w=M.transpose().solve(rhs)
 assert all(w[i,0]>0 for i in range(len(ids)))
 return M,w
seps=[]
worst=1.e20
for n in range(4,7087):
 rows=mat(n)
 approx=np.array([[float(x) for x in row] for row in rows])
 sep=next((w for w in reversed(seps) if np.min(approx@w)>0.1),None)
 if sep is None:
    res=linprog(np.zeros(6),A_ub=-approx,b_ub=-np.ones(14),bounds=(None,None))
    assert res.success
    sep=np.rint(res.x*1000).astype(int)
    seps.append(sep)
 values=[sum(int(w)*x for w,x in zip(sep,row)) for row in rows]
 assert all(v>0 for v in values)
 worst=min(worst,min(float(v.lower()) for v in values))
M,w=check(mat(7087),[3,4,7,11,12,13,14])
print('7087 feasible, checked smaller labels',7087-4,'minimum separation',worst,'weights',[w[i,0].str(9) for i in range(7)])
assert all(-7*r[0]-4*r[1]-6*r[2]>0 for r in base[:13])
six=[r+[(t*arb(6).log()).cos()] for r,t in zip(base,z)]
sep=[-26478,-16632,-12929,9236]
assert all(sum(a*b for a,b in zip(r,sep))>499 for r in six[:14])
M,w=check(six,[4,5,8,12,15])
print('6 min band',z[14].str(15),'weights',[w[i,0].str(9) for i in range(5)])
ids=[4,5,8,12,21]
M,w=check(six,ids)
d=M.solve(arb_mat([[z[i-1]**2] for i in ids]))
assert all(z[i]**2>sum(x*d[j,0] for j,x in enumerate([1]+six[i])) for i in range(100) if i+1 not in ids)
assert z[-1]**2>sum(abs(d[j,0]) for j in range(5))
print('6 min rms',d[0,0].sqrt().str(17))
