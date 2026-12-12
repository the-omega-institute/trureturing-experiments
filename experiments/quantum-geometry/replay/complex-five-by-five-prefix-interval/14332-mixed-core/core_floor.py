"""Directed rational latitude floor for the regional mixed-core certificate."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

A,B,S,H,G = F(167,1250),F(27889,93750),F(5427,20000),F(11901,20000),F(25,24)
ZERO,ONE = F(0),F(1)
YL,YU,FU = F(61,200),F(89,250),F(9,2500)
QL,QU = F(1,4),F(490001,10**6)
SCALE, GRID = 10**12, 10**14


@lru_cache(maxsize=32768)
def lo(x):
    assert x >= 0
    return F(isqrt(x.numerator * GRID**2 // x.denominator), GRID)


def hi(x):
    l = lo(x)
    return l if l*l == x else l + F(1, GRID)


def rho(y):
    return F(5,9)/(3+F(7,40)+(B-G*y*y)/F(21,20))


def pos(x):
    return max(ZERO,x)


def clamp(x,a,b):
    return max(a,min(b,x))


def bracket(x):
    return [x*SCALE//1,-(-x*SCALE//1)]


def quadratic(c,d,lower,upper):
    assert c > 0
    x = clamp(d/(2*c), lower, upper)
    return c*x*x-d*x


def allocation(eta, trace, debit, curvature, grip, disk, capacity):
    """Minimize the two surplus terms over one shared axial allocation."""
    if capacity == 0:
        return curvature*pos(lo(trace*eta)-debit)**2
    if disk <= grip:
        return disk+curvature*pos(lo(trace*pos(eta-capacity))-debit)**2
    slope = (disk-grip)/capacity
    if slope >= curvature*trace:
        x = eta
    else:
        x = clamp(curvature**2*trace*debit**2/(curvature*trace-slope)**2,
                  pos(eta-capacity), eta)
    return grip+slope*(eta-x)+curvature*pos(lo(trace*x)-debit)**2


def scalar_base(yl,yu,fl,fu,ql,extra,rholo,rhohi):
    # Minimize the scalar constant over both anchor signs and both mass branches.
    side=(1-A-fu-ql)/2
    coeff=2*fl+rholo*(extra*fl/5+S)
    a0=G
    b0=-2*S-coeff-rholo*S/5
    c0=-B+2*S*H+coeff*(H-fu)+rholo*S*H/5
    values=[]
    zero=2*side
    sign_intervals=((yl,min(yu,zero),H-fu,rholo),
                    (max(yl,zero),yu,H-fl,rhohi))
    for lower,upper,w0,weight in sign_intervals:
        if lower > upper:
            continue
        join=w0-S
        if lower <= join:
            a,b,c=a0,b0-weight*S/2,c0+weight*S*side
            values.append(c+quadratic(a,-b,lower,min(upper,join)))
        if upper >= join:
            a,b,c=a0+weight/2,b0-weight*(w0/2+side),c0+weight*w0*side
            values.append(c+quadratic(a,-b,max(lower,join),upper))
    return min(values)


@lru_cache(maxsize=8192)
def tile(box, cap, delta=None, z=None, spread=None, *, domain=None):
    yl,yu,fl,fu,ql,qu = box
    dl,du = (ZERO,cap) if delta is None else delta
    zl,zu = (ZERO,2*cap) if z is None else z
    sl,su = (ZERO,5*cap/4) if spread is None else spread
    y_min, y_max, f_max, q_min, q_max = (YL, YU, FU, QL, QU) if domain is None else domain
    assert y_min <= yl <= yu <= y_max and 0 <= fl <= fu <= f_max and q_min <= ql <= qu <= q_max
    wl,wu = H-yu-fu,H-yl-fl
    rlo,rhi = wl+dl+zl,wu+min(du+zu,2*cap)
    rholo,rhohi = rho(yl),rho(yu)
    assert 0 < wl <= wu and S+rhi < 1 and 1-du > max(S,rhi)
    bl,bu = ql/(1-fl),qu/(1-fu)
    assert 0 < bl <= bu < 1
    dy = F(2,5)/yl
    t0=(3-A-yu-fu-qu)/2-1
    t1=(3-A-yl-fl-ql)/2-1
    assert t0 <= t1
    extra=1+(2-F(1,20))*S
    weight=rholo*S*wl
    gap=rholo*(1-du)*min(S*(1-rhi),(1-S)*rlo)
    assert gap > 0
    principal_rate=F(1,2)+1/(S+wu)
    q_net=weight*principal_rate-rhohi*min(S,wu)/2
    base=scalar_base(yl,yu,fl,fu,ql,extra,rholo,rhohi)+min(ZERO,q_net*(qu-ql))
    # Charge the positive trace against the mass decrease and the
    # negative trace against the possible mass increase.
    negative_trace=pos(-t0)
    cd=2*(1-rhi)+rholo*S*(1-rhi)-rhohi*(S*pos(t1)+negative_trace)
    cz=2*(S+fl)+rholo*(S+(S+extra*fl)/5)-rhohi*negative_trace
    cs=F(5,6)-rhohi*S*dy/2
    kl,ku,el,eu=lo(fl),hi(fu),lo(ql),hi(qu)
    rt=hi((1-rlo)/rlo)/S
    r0=rt*max(abs(S-wl),abs(S-wu))
    zt=hi(5*yu/4)/S
    top_max=1/S-1
    top_min=(1-du)/S-1
    top_root=hi(2/(1-du))
    shift=ku*eu/S
    actual_gap=rt*max(abs(S-rlo),abs(S-rhi))
    trace_cap=actual_gap+min(top_max*hi(2*du)+zt*hi(zu),
                              hi(cap*(2*top_max**2+2*zt**2)))
    return dict(d=(dl,du), z=(zl,zu), spread=(sl,su), wl=wl,wu=wu,
                rlo=rlo,rhi=rhi,bl=bl,bu=bu,dy=dy,base=base,weight=weight,
                gap=gap,cd=cd,cz=cz,cs=cs,ku=ku,eu=eu,rt=rt,r0=r0,zt=zt,
                top_max=top_max,top_min=top_min,top_root=top_root,shift=shift,
                trace_cap=trace_cap,inv=hi(1/min(S,rlo)),c=1-hi(max(S,rhi)),
                j0=ql*principal_rate,jloss=qu/(S+wl)**2,
                je_hi=ku*eu*(2/(2-du)+1/(S+rlo)),
                je_lo=kl*el*(1+1/(S+rhi)),
                jt_hi=ku*eu*(1/(S+rlo)-F(1,2)),
                jt_lo=kl*el*(1/(S+rhi)-1/(2-du)))


def moment(u,v):
    overlap=pos(u-2)+pos(v-2)+min(ONE,u-1)*min(ONE,v-1)
    return (u*v+overlap)/12


def max_complement_square(u):
    trace=3-u
    return min(ONE,trace)**2+pos(trace-1)**2


def floor(box, deficits, cap, *, slack_lower=ZERO, delta=None, z=None, spread=None, detail=False, domain=None):
    """Normalized deficits are ordered, with 1 denoting saturation."""
    yl,yu,fl,fu,ql,qu = box
    (al,au),(bl,bu) = deficits
    if al > bu:
        return None
    au,bl = min(au,bu),max(bl,al)
    if domain is None:
        t = tile(box, cap, delta, z, spread)
    else:
        t = tile(box, cap, delta, z, spread, domain=domain)
    b_lo,b_hi=t['bl'],t['bu']
    k_lo,k_hi=1-b_hi,1-b_lo
    dl,du=t['d']
    zl,zu=t['z']
    sl,su=t['spread']
    k=t['ku']
    sigma=hi(F(3,5))
    alpha_l,alpha_u=(al,bl),(au,bu)
    x0=2-A-yu-fu+fl*b_lo
    x_min=x0-t['dy']*su
    u0,v0=(x0+k_lo*a for a in alpha_l)
    u,v=(x_min+k_lo*a for a in alpha_l)
    assert 1 < u <= u0 < 3 and 1 < v <= v0 < 3
    hs=moment(u,v)
    h0=moment(u0,v0)
    c0=1-(u0+v0)/3+h0
    cs=1-(u+v)/3+hs
    assert 0 < hs <= h0 and 0 < c0 <= cs
    theta = k*(t['inv']+sigma*t['trace_cap'])
    assert theta <= 1 and theta**2*h0 <= c0
    kernel=pos(lo(h0)-k*t['inv']*hi(c0))
    k_spread=t['dy']*((u0+v0+2)/(24*lo(hs))
                     +k*t['inv']*(8-u-v)/(24*lo(c0)))

    g_l=k_lo*lo((1-au)*(1-bu))
    g_u=k_hi*hi((1-al)*(1-bl))
    defect=hi((fu*b_hi+k_hi*au)*(fu*b_hi+k_hi*bu))
    disk=pos(g_l-t['eu']*defect)/(1-ql)
    modulus=min(ONE,(t['eu']*g_u+defect)/(1-qu))
    bottom=pos(disk-k*t['inv']*min(ONE,b_hi+k_hi*(au+bu)/2))
    loss_e=bottom*k*modulus
    loss_k=6*kernel*k*sigma*hi(cs)
    spread_debit=6*kernel*k_spread

    # Bounds for the signed coefficient vector, with a tangent to the trace square.
    weight=t['weight']
    base=t['base']+weight*(t['j0']+3*kernel**2+bottom**2/2)
    floors=[]
    for ve in (ZERO,min(2*t['je_lo'],t['shift'])):
        e_hi=t['je_hi']-ve/2+loss_e
        e_lo=t['je_lo']-ve/2
        coeff=hi(e_hi**2+loss_k**2)
        top_axis=(t['top_max']*e_hi-t['jt_lo'] if t['top_min']*e_lo >= t['jt_hi']
                  else max(t['jt_hi']-t['top_min']*e_lo,t['top_max']*e_hi-t['jt_lo']))
        assert top_axis >= 0
        top_coeff=hi(top_axis**2+(t['top_max']*loss_k)**2)
        dc=t['cd']-weight*(t['jloss']+coeff*t['rt'])
        zc=t['cz']-weight*(t['jloss']+coeff*t['rt'])
        sc=t['cs']-weight*spread_debit
        assert min(dc,zc,sc)>0
        const=base-weight*(coeff*t['r0']+e_hi*t['shift']+ve**2/4)
        rates=(ZERO,) if not slack_lower else (F(1,2),F(3,4))
        for rate in rates:
            assert min(dc-rate,zc-rate/2,sc-4*rate/5)>0
            value=const+rate*slack_lower
            value+=quadratic(dc-rate,weight*top_coeff*t['top_root'],lo(dl),hi(du))
            value+=quadratic(zc-rate/2,weight*coeff*t['zt'],lo(zl),hi(zu))+(sc-4*rate/5)*sl
            floors.append(value)
    signed=max(floors)

    complement=((3-u)*(3-v)+hi(max_complement_square(u)*max_complement_square(v)))/12
    cancellation=theta*hi(complement)
    disk_amplitude=pos(bottom-k*modulus*(t['trace_cap']+t['shift']))
    curvature=3*weight*t['c']
    disk_surplus=weight*t['c']*disk_amplitude**2/2
    etas=tuple(pos(x_min-1-b_hi*a) for a in alpha_u)
    grips=tuple(t['gap']*b_lo*(1-a)/4 for a in alpha_u)
    capacities=tuple(1-a for a in alpha_l)
    traces=(v/12,u/12)
    args=tuple(zip(etas,traces,grips,capacities))
    gain=sum(allocation(eta,trace,cancellation,curvature,grip,disk_surplus,capacity)
             for eta,trace,grip,capacity in args)
    if detail:
        prior=sum(allocation(eta,trace,cancellation,curvature,ZERO,disk_surplus,capacity)
                  for eta,trace,_,capacity in args)
        mass=sum(allocation(eta,trace,ZERO,ZERO,grip,ZERO,capacity)
                 for eta,trace,grip,capacity in args)
        assert mass == 0
        return dict(signed=bracket(signed), weighted_only=bracket(signed+prior),
                    joint=bracket(signed+gain), gain=bracket(gain),
                    eta=etas, normalized_axis_capacities=capacities)
    return signed+gain


def singleton(*values):
    return tuple(value for coordinate in values for value in (coordinate, coordinate))
