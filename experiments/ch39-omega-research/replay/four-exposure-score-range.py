"""Certify the optimum four-exposure range and the special geometric progression."""
from flint import arb,arb_mat,ctx
from itertools import product
from math import prod
ctx.prec=192
def awards(x,z):
    S=1+x+z;g=[x/S,arb(1)/S,z/S]
    return [g[k]/(16*prod(g)*prod(g[k]**2-g[i]**2 for i in range(3) if i!=k)) for k in range(3)]
def derivatives(x,z):
    # log(W) = sum m log(v) - log(16), in the branch where gap 3 has the largest negative award.
    terms=[(6,1+x+z,1,1,0),(1,z-x*x,-2*x,1,-2),(-1,x,1,0,0),(-1,z,0,1,0),
           (-1,1-x,-1,0,0),(-1,1+x,1,0,0),(-1,z-x,-1,1,0),(-1,z+x,1,1,0),(-1,z-1,0,1,0)]
    grad=[sum(m*t[j]/t[0] for m,*t in terms) for j in (1,2)]
    jac=[[sum(m*((dxx if i==j==0 else 0)/v-(dx,dz)[i]*(dx,dz)[j]/v**2)
              for m,v,dx,dz,dxx in terms)for j in range(2)]for i in range(2)]
    return arb_mat([[y] for y in grad]),arb_mat(jac)
point=arb_mat([[arb('0.42')],[arb('2.34')]])
for _ in range(6):
    grad,J=derivatives(*point)
    point=arb_mat([[y.mid()]for y in point-J.solve(grad)])
radius=arb('1e-35')
box=[y+arb(0,radius) for y in point]
grad,J=derivatives(*point);inverse=J.inv()
C=arb_mat([[inverse[i,j].mid() for j in range(2)] for i in range(2)])
_,boxJac=derivatives(*box)
E=arb_mat([[1,0],[0,1]])-C*boxJac
assert all(sum(abs(E[i, j]) for j in range(2)) < arb(1) / 4 for i in range(2))
assert all(abs(y) < radius / 4 for y in C * grad)
x,z=box
assert 0<x<1<z and x*z<1
B=awards(x,z);assert B[2]>B[0]>0>B[1];width=B[2]-B[1]
W=(1+x+z)**6*(z-x*x)/(16*x*z*(1-x*x)*(z*z-x*x)*(z-1))
assert W.overlaps(width)
R=prod(arb(p).log()/arb.pi() for p in [2,3,5,7,11,13])
S=1+x+z
print('gaps',[v.str(18) for v in [x/S,1/S,z/S]])
print('rational-coordinate minimizer',x.str(18),z.str(18))
print('scaled width',width.str(18),'physical width',(width/R).str(18))
base=awards(arb(1)/2,arb(2))
comparison=base[0]-base[1]
print('1:2:4 scaled width',comparison.str(18),'ratio',(width/comparison).str(18),
      'ratio squared',((width/comparison)**2).str(18))
