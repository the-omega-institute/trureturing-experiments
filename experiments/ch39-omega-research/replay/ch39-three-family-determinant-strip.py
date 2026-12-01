"""Three families with nonnegative determinant powers and arbitrary even-charge data."""
from flint import arb, acb
from shell_clock_determinants import unsoftened_coefficients, frequencies, N

nodes=256
half_steps=8
width=arb(19)/100
dx=2*arb.pi()/nodes
dy=width/half_steps
odds=arb('1.219')
for q in (1,-3):
    coeff=unsoftened_coefficients(q)
    xroots={h:[acb(0,q*h*j*dx).exp() for j in range(nodes)] for h in range(-6,7)}
    yroots={h:[acb(0,q*h*j*dy).exp() for j in range(-half_steps,half_steps+1)] for h in range(-3,4)}
    lower=arb(10)
    for k in range(N+1):
        center=coeff[0,0][k].real
        assert center>0
        # H = odds * f_k(a+pi,b) - f_k(a,b) at b=a+phi.
        c={(u,v):z[k]*(odds*(-1 if u%2 else 1)-1)/center for (u,v),z in coeff.items()}
        errx=sum(abs(z)*(q*(u+v))**2 for (u,v),z in c.items())*dx**2/8
        erry=sum(abs(z)*(q*v)**2 for (u,v),z in c.items())*dy**2/8
        for s in range(2*half_steps+1):
            line={h:sum(z*yroots[v][s] for (u,v),z in c.items() if u+v==h) for h in range(-6,7)}
            for i in range(nodes):
                val=sum(z*xroots[h][i] for h,z in line.items()).real-errx-erry
                assert val>0, (q,k,s,i,val)
                if val<lower:lower=val
    assert lower > arb('0.00573' if q == 1 else '0.00208')
    print('charge',q,'normalized polynomial slack on strip',lower.str(9))
r=(odds/(1-arb('1e-8'))**19)**24
bound=(r-1)/(r+1)
assert bound>width.cos()
up=(91523392902452-91143526741350*bound-6115759418-223792)/10**17-arb('1.14e-16')
print('paired max cosine',bound.str(12),'three-family lower RMS',up.sqrt().str(12))
assert bound<arb('.982892') and up.sqrt()>arb('.00439666')
# Two families of inverse determinants can concentrate an antipodal pair near flavor zero.
from flint import acb_mat
from shell_clock_determinants import edges, R
def endpoint(charge, other):
    h=acb_mat(N,N)
    for i,j,D,(a,b) in edges:
        w=acb(a,b*arb(R).sqrt())
        z=(w/abs(w))**charge
        if other and D==724:
            z=-z
        h[i,i]+=1
        h[j,j]+=1
        h[i,j]=-z
        h[j,i]=-z.conjugate()
    det=h.det()
    assert det.imag.contains(0) and det.real>0
    return det.real
ratio=(endpoint(1,True)/endpoint(1,False))**12*(endpoint(-3,True)/endpoint(-3,False))**4
inverse_mean=(ratio-1)/(ratio+1)
print('two inverse families at antipodal atoms',inverse_mean.str(12))
assert inverse_mean>arb('.999')
