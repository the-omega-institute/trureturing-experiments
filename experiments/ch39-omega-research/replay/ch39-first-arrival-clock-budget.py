"""Global three-clock obstructions and an eight-Hopf-register witness."""
from pathlib import Path
from runpy import run_path
from flint import arb, acb, arb_mat, arb_series, ctx


def certify(replay_dir):
    angular = run_path(str(replay_dir/"ch39-six-face-angular-action.py"))
    flavor = angular["reference"]["invariant"]["flavor"]
    ctx.prec,ctx.cap=160,3
    coeff=angular["reference"]["C"]
    phase_rate=flavor["geom"]["b"]-flavor["geom"]["a"]
    ev=flavor["reference_readout"]()
    bounds=[(arb(l)**2,arb(r)**2) for l,r in
            ((".003731",".003733"),(".04182",".04184"),(".22500",".22502"))]
    bounds.append((arb(".00003079"),arb(".00003081")))
    mid_u,half_u=(bounds[0][1]+bounds[0][0])/2,(bounds[0][1]-bounds[0][0])/2
    mid_j,half_j=(bounds[3][1]+bounds[3][0])/2,(bounds[3][1]-bounds[3][0])/2
    s=arb_series([arb(1)/2,1],prec=3)
    def xi(z):
        return z*(z-1)/2*(-z*arb.pi().log()/2).exp()*(z/2).gamma()*z.zeta()
    z=xi(s)
    mass=z[2]/z[0]
    t=[]
    for j in (1,2,3):
        z=xi(s+j)
        t.append(1-z[1]/(2*j*mass*z[0]))
    targets=[t[0],4*t[0]-t[1],15*t[0]-6*t[1]+t[2]]
    def clocks(a,h):
        d=a*a/(a*a+h*h)
        return [d,12*d*d/(1+3*d),360*d**3/((1+3*d)*(1+8*d))]
    def flavor_row(h):
        x=(phase_rate*h).cos()
        s12,s23,s13,j=ev(acb(0,(coeff*x).acos()/3).exp())
        return [s13*s13,s23*s23*(1-s13*s13),s12*s12*(1-s13*s13),j]
    heights=[z.imag for z in acb.zeta_zeros(1,2049)]
    measured=[flavor_row(h) for h in heights[:-1]]
    cases=[(8,".53370713",[-43.44720758,362.77213097,-291.27285181]),
           (12,"1",[-164236.95132552,300950.84470367,-127915.31797515]),
           (14,".50301443",[-30.14569456,88.06910649,-26.90870488])]
    for a,p_raw,decimal_coeffs in cases:
        p=arb(p_raw)
        w=[-arb(str(c)) for c in decimal_coeffs]
        def fit(u,j):
            return p*(u-mid_u)/half_u-(1-p)*(j-mid_j)/half_j
        def score(row):
            return sum(x*c/y for x,c,y in zip(row,w,targets,strict=True))
        for i,(h,row) in enumerate(zip(heights[:-1],measured,strict=True),1):
            assert fit(row[0],row[3])+score(clocks(a,h))>1+sum(w), (a,i)
        # Discard the positive radial terms for a lower bound on the remaining tail.
        radial_tail=clocks(a,heights[-1])
        radial_lower=sum(c*x/y for c,x,y in zip(w,radial_tail,targets,strict=True) if c<0)
        def angular_lower(t):
            return fit(angular["up"](t)-angular["up_error"],angular["cp"](t))
        pieces=8192
        radius=arb.pi()/(2*pieces)
        for k in range(pieces):
            t=(2*k+1)*radius
            local=arb_series([t+arb(0,radius),1],prec=2)
            lower=angular_lower(t)-radius*angular_lower(local)[1].abs_upper()
            assert lower+radial_lower>1+sum(w), (a,k,lower,radial_lower,sum(w))
        print("excluded actual scale",a,flush=True)

    ids=[37,93,96,164,5946,6320]
    rows=[]; cols=[]
    for n,i in enumerate(ids):
        h=acb.zeta_zero(i).imag
        rows.append(flavor_row(h))
        cols.append([1,*clocks(16,h),int(n==0),int(n==1)])
    ws=arb_mat(cols).transpose().solve(arb_mat([[x] for x in
            [1,*targets,arb(".00037919940422"),arb(".13307469883")]])).entries()
    assert all(w>0 for w in ws)
    for k,(lo,hi) in enumerate(bounds):
        value=sum(w*r[k] for w,r in zip(ws,rows,strict=True))
        assert lo<value<hi,(k,value)
    print("A=16 weights",ids,[w.str(14) for w in ws])


if __name__=="__main__":
    certify(Path(__file__).parent)
