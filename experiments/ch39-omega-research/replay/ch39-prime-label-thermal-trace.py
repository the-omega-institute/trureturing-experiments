"""Certify short-angle curvature with the prime label inside the finite Gibbs trace."""
import argparse
import json
from flint import arb, ctx


def require(test, description):
    if not test:
        raise ArithmeticError(description)


def curvature_part(part):
    ctx.prec, ctx.threads = 128, 1
    pi=arb.pi()
    variance_cap=arb('0.59')
    leaves=depth_max=0
    for j in range((part-1)*24,part*24):
        phase=(arb(j)/720).union(arb(j+1)/720)
        directions=[(2*pi*(phase+arb(k)/3)).cos() for k in range(3)]
        for k in range(144):
            left,right=arb(k)/16,arb(k+1)/16
            stack=[(left,right,0)]
            while stack:
                lo,hi,depth=stack.pop()
                a=lo.union(hi)
                c=min(lo/2,arb('0.75')).union(min(hi/2,arb('0.75')))
                comparison=sum(m*(a*u).exp()*(variance_cap-(u-c)**2)
                               for m,u in zip((7,6,6),directions))
                if comparison>0:
                    leaves+=1
                    depth_max=max(depth_max,depth)
                    continue
                require(depth<16,'unresolved second-moment box')
                mid=(lo+hi)/2
                stack.extend(((lo,mid,depth+1),(mid,hi,depth+1)))
    return dict(part=part,azimuth_ticks=[24*(part-1),24*part],ticks_per_turn=720,
                amplitude=[0,9],leaves=leaves,max_depth=depth_max)


def analytic_bounds():
    ctx.prec, ctx.threads = 160, 1
    pi=arb.pi()
    lam,near=arb(1)/20_000_000,arb('93.49e-9')
    temp=arb(29)/21
    require(2*pi*near/(temp*lam)<9,'amplitude cover')
    floor=arb('18.2125915802')-4*pi**2*lam-4*pi**2*(arb('0.59')+4*pi*near)/temp
    require(floor>arb('1.34'),'full near-arc curvature')
    require(arb('18.2125915802')*near/2>2*pi*lam and arb('0.0081858')*arb('0.00004')>2*pi*lam,
            'outer arc restoring')
    # Y=sqrt(X). Divide all estimates by sqrt(X)/log(X).
    X=arb(10)**34
    L=X.log()
    height=arb(3)*10**11
    root=X.sqrt()
    # For W >= (integral of x^-1/2 d theta on [Y,X])/log X.
    denom=2*(1-X**(-arb(1)/4))-((1+arb(1)/4)*L**2/(8*pi)+L**3/(48*pi))/root
    require(denom>arb('1.99'),'prime weight denominator')
    main=(1+2*X**(-arb(1)/4)+8/L)/10
    early=2*L*X**(-arb(1)/4)
    error=((3*L/2)/(8*pi)+(height+2)*3*L**2/(64*pi))*L/root
    mean=(main+early+error)/denom
    require(mean<arb('0.067'),'RH twisted normalized mean')
    angle=2*pi*lam*mean/(19*floor)
    require(angle<arb('0.83e-9'),'maximum displacement')
    return dict(curvature_lower=floor.lower().str(16),denominator_lower=denom.lower().str(16),
                phase_mean_upper=mean.upper().str(16),angular_displacement_upper=angle.upper().str(16))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--part',type=int,choices=range(1,31))
    g.add_argument('--bounds',action='store_true')
    args=p.parse_args()
    print(json.dumps(analytic_bounds() if args.bounds else curvature_part(args.part)))
