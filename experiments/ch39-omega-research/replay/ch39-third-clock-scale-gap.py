"""Two feasible clock scales separated by a uniform forbidden interval for three readings."""
from pathlib import Path
from runpy import run_path

from flint import arb, arb_series, arb_mat, acb, ctx


def certify(replay_dir):
    flavor = run_path(str(replay_dir/"ch39-chiral-neutral-flavor-phase.py"))
    ctx.prec,ctx.cap = 176,3
    freq = flavor["geom"]["b"]-flavor["geom"]["a"]
    amplitude = arb(816)/arb(667443).sqrt()
    evaluate = flavor["reference_readout"]()

    def read(height):
        x = (freq*height).cos()
        phase = acb(0,(amplitude*x).acos()/3).exp()
        s12,s23,s13,j = evaluate(phase)
        return (s13**2,s23**2*(1-s13**2),s12**2*(1-s13**2),j)

    def xi(s):
        return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()

    s = arb_series([arb(1)/2,1],prec=3)
    z = xi(s)
    mass = z[2]/z[0]
    targets = []
    for j in (1,2,3):
        z = xi(s+j)
        targets.append(1-z[1]/(2*j*z[0]*mass))
    t1,t2,t3 = targets
    target_v = 4*t1-t2
    target_q = 15*t1-6*t2+t3
    windows = [(arb(l)**2,arb(h)**2) for l,h in (
        (".003731",".003733"),(".04182",".04184"),(".22500",".22502"))]
    windows.append((arb(".00003079"),arb(".00003081")))
    u_max = windows[0][1]
    half = (u_max-windows[0][0])/2

    def quantities(a,h):
        d = a**2/(h**2+a**2)
        return d,12*d**2/(1+3*d),360*d**3/((1+3*d)*(1+8*d))

    first,second,third = -144990/t1,375418/target_v,-215153/target_q
    assert first<0<second and third<0
    target_score = 15275
    heights = [z.imag for z in acb.zeta_zeros(1,257)]
    assert len(heights)==257 and all(l<r for l,r in zip(heights,heights[1:]))
    up = [read(h)[0] for h in heights[:-1]]
    left,right = arb("9.9"),arb("10.1")
    # The positive radial terms increase with scale and decrease with height.
    _,tail_v,_ = quantities(right,heights[-1])
    assert second*tail_v+u_max/half < target_score
    def exclude(l,r,depth):
        a=l.union(r)
        for h,u in zip(heights[:-1],up,strict=True):
            d,v,q=quantities(a,h)
            if not first*d+second*v+third*q-(u-u_max)/half<target_score:
                assert depth<14
                mid=(l+r)/2
                exclude(l,mid,depth+1)
                exclude(mid,r,depth+1)
                return
    exclude(left,right,0)
    print("forbidden scale interval",left.str(6),right.str(6))

    # On the forbidden band the clock targets themselves remain feasible.
    time_heights=[acb.zeta_zero(i).imag for i in (1,42,65,5357)]
    rhs=arb_mat([[1],[t1],[target_v],[target_q]])
    def times_alone(l,r,depth):
        a=l.union(r)
        columns=[[1,*quantities(a,h)] for h in time_heights]
        try:
            weights=arb_mat(columns).transpose().solve(rhs).entries()
        except ZeroDivisionError:
            weights=[]
        if weights and all(w>0 for w in weights):
            return
        assert depth<16
        mid=(l+r)/2
        times_alone(l,mid,depth+1)
        times_alone(mid,r,depth+1)
    times_alone(left,right,0)
    print("three clock targets without flavor: feasible throughout the band")


    for a,ids,fixed in (
        (arb("7.5"),(1,34,37,162,164,396),(".000000718983",".142065784")),
        (arb(30),(164,237,238,396,4607,7714),(".019892699",".045948635"))):
        features,columns=[],[]
        for k,i in enumerate(ids):
            h=acb.zeta_zero(i).imag
            features.append(read(h))
            columns.append([1,*quantities(a,h),int(k==0),int(k==1)])
        system=arb_mat(columns).transpose()
        weights=system.solve(arb_mat([[q] for q in [1,t1,target_v,target_q,*map(arb,fixed)]])).entries()
        assert all(w>0 for w in weights)
        for k,(l,r) in enumerate(windows):
            value=sum(w*f[k] for w,f in zip(weights,features,strict=True))
            assert l<value<r
        print("feasible scale",a.str(6),ids,[w.str(13) for w in weights])


if __name__ == "__main__":
    certify(Path(__file__).parent)
