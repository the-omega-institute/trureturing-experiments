"""Anonymous complementary Hopf exposures, common zero drift, and RH gap test."""
from itertools import product
from fractions import Fraction as Q
from flint import arb, acb, ctx
ctx.prec=180
root3=arb(3).sqrt()

def mul(p,q):
    a,b,c,d=p
    e,f,g,h=q
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)

def adj(q):
    return (q[0],*(-v for v in q[1:]))

words=[tuple(Q(t,2) for t in (1,*s)) for s in product((-1,1),repeat=3)]
polar=(0,1,0,0)
axes=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
available={}
for a,b in product(range(8),repeat=2):
    net=mul(words[b],words[a])
    available.setdefault(mul(mul(adj(net),polar),net),(a,b))
schedules=[]
for sign in (1,-1):
    group=[]
    for j,k in ((2,1),(0,2),(1,0)):
        l=available[tuple(sign*t for t in axes[j])]
        r=available[axes[k]]
        group.append(tuple(8*u+v for u,v in zip(l,r)))
    schedules+=group
print('three positive and three complementary addresses',schedules)
for q in ((40,1,-3,2),(745,144,0,0),(756,65,0,0)):
    recorded=[]
    for pair in schedules:
        im=q
        for a in pair:
            l,r=divmod(a,8)
            im=mul(mul(words[l],im),adj(words[r]))
        recorded.append(Q(mul(mul(im,polar),adj(im))[1],2*sum(t*t for t in q)))
    assert all(a==-b for a,b in zip(recorded[:3],recorded[3:]))

def signal(r,sign):
    return r*(1-r*r).sqrt()/root3+sign*r*r/3

N=arb(575761).sqrt()
print('actual independent axes, exact half-error',
      ((signal(144/N,-1)-signal(65/N,1))/2).str(20))
ends=[int(arb(h).zeta_nzeros().unique_fmpz()) for h in (500,1000,2000)]
zs=acb.zeta_zeros(ends[0]+1,ends[-1]-ends[0])
ys=[z.imag for z in zs]
lo=[(2*root3*y-1)/(3*(1+4*y*y)) for y in ys]
hi=[(2*root3*y+1)/(3*(1+4*y*y)) for y in ys]
for first,last in ((ends[0],ends[1]),(ends[1],ends[2]),(ends[0],ends[2])):
    a,b=first-ends[0],last-ends[0]
    collisions=[]
    best=None
    for j in range(a,b-1):
        for k in range(j+1,b):
            gap=lo[j]-hi[k]
            d=ys[k]-ys[j]
            threshold=(4*ys[j]*ys[k]-1)*(root3*d-1)-2*(1+d*d)
            if gap<0:
                assert threshold<0
                collisions.append((j,k,d))
            else:
                assert gap>0 and threshold>0
                if best is None or gap<best[0]:
                    best=(gap,j,k)
                else:
                    assert gap>best[0]
                break
    indexes=lambda j:ends[0]+j+1
    adj=sum(k-j==1 for j,k,d in collisions)
    widest=max(collisions,key=lambda pair:float(pair[-1]))
    print('catalogue',b-a,'colliding',len(collisions),'adjacent',adj,
          'widest colliding',indexes(widest[0]),indexes(widest[1]),widest[2].str(12),
          'smallest positive half-error',indexes(best[1]),indexes(best[2]),(best[0]/2).str(15))
