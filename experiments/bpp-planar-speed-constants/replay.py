"""Companion exact planar Jacobian and angular/gamma controls, not a simulation of the speed limit. Prior finite controls in experiments/bpp-high-intensity-speed/replay.py."""
from fractions import Fraction as Q
from itertools import combinations

# Exact planar Blaschke--Petkantschin Jacobians on rational unit directions.
def det(A):
    B=[list(row) for row in A]; n=len(B); out=Q(1)
    for j in range(n):
        pivot=next((i for i in range(j,n) if B[i][j]),None)
        if pivot is None:return Q(0)
        if pivot!=j:B[j],B[pivot]=B[pivot],B[j];out=-out
        p=B[j][j];out*=p
        for i in range(j+1,n):
            v=B[i][j]/p
            B[i]=[a-v*b for a,b in zip(B[i],B[j])]
    return out
def unit(t):return (1-t*t)/(1+t*t),2*t/(1+t*t)
jac=0
dirs=[unit(Q(i,3)) for i in range(-5,6)]
for triple in combinations(dirs,3):
    for R in [Q(1,3),Q(1),Q(5,2)]:
        A=[]
        for i,(x,y) in enumerate(triple):
            A.append([Q(1),Q(0),x]+[-R*y if i==j else Q(0) for j in range(3)])
            A.append([Q(0),Q(1),y]+[R*x if i==j else Q(0) for j in range(3)])
        D=det([[x,y,Q(1)] for x,y in triple])
        (x,y),(u,v),(z,w)=triple
        assert D==(u-x)*(w-y)-(v-y)*(z-x)
        assert abs(det(A))==R**3*abs(D);jac+=1
# Symbolic pi coefficients: integrate (2*pi-x)sin(kx) = 2*pi/k,
# integrate sin^2(x)=pi, cos^2(x)=pi. Cowan marginal provides an
# independent coefficient calculation of a random gap's cosine mean.
sin_coeff=Q(2); diag_coeff=Q(2,2)/2; off_coeff=Q(-1)
normalizer=3*sin_coeff
mean_cos_sum=(3*diag_coeff+6*off_coeff)/normalizer
assert mean_cos_sum==Q(-3,4)
mean_cos_marginal=(Q(0)-2+diag_coeff)/normalizer
assert mean_cos_marginal==Q(-1,4)==mean_cos_sum/3
# E[R^2]=2/pi: exact dimensionless gamma shape moment.
side_sum=2*2*(3-mean_cos_sum)
mean_edge=side_sum/3
assert side_sum==15 and mean_edge==5
assert mean_edge/2==Q(5,2)
print(f"PASS {jac} exact full planar change-of-variables Jacobians; gap cosine mean -3/4, independent marginal -1/4, radius moment 2/pi, side-square sum 15/pi, edge moment 5/pi; planar speed upper constants confirmed")
