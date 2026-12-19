"""Directed rational upper-covariance certificate for closed R115 parent 129."""

from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
import json

GRID, SCALE, N = 838860800000, 10**12, 16
SHIFT = Q(1, 125)
PARENT = [37785600000, 37888000000, 125337600000, 125542400000, 149401600000, 149504000000]


def emit(x):
    return (json.dumps(x, default=str, separators=(',', ':'), sort_keys=True, allow_nan=False)+'\n').encode()

def lower_sqrt(x):
    assert x >= 0
    tick = isqrt(x.numerator*SCALE*SCALE//x.denominator)
    lo = Q(tick,SCALE)
    assert lo**2 <= x < Q(tick+1,SCALE)**2
    return lo

def upper_sqrt(x):
    lo = lower_sqrt(x)
    return lo if lo*lo == x else lo+Q(1,SCALE)

def bracket(x):
    return [(x*SCALE).__floor__(), (x*SCALE).__ceil__()]

def coordinates(box=PARENT):
    sl, sh, tl, th, rl, rh = (Q(v, GRID) for v in box)
    dl, dh = 1-th, 1-tl
    assert 0<sl<sh and 0<tl<th<rl<rh<min(dl,Q(1,2))
    r_guard = lower_sqrt(dl/rh)+lower_sqrt(tl/(1-rl))
    t_guard = lower_sqrt(rl/dh)+lower_sqrt((1-rh)/th)
    assert min(r_guard,t_guard)>2
    hlo, hhi = Q(3,1000)+3*sl**2, Q(3,1000)+3*sh**2
    Flo = lower_sqrt(dl*rl)-upper_sqrt(th*(1-rl))-rl+th
    Fhi = upper_sqrt(dh*rh)-lower_sqrt(tl*(1-rh))-rh+tl
    alpha = lower_sqrt(dl*rl)
    assert 0<hlo<=hhi<Flo<=Fhi<2*alpha
    eps_hi = Fhi-hlo
    A = 1-(2*tl-rh)-sl**2+SHIFT
    B = 2*th-rl-hlo-sl**2+SHIFT
    assert A>B>0 and B<min(tl,rl,Q(1,2))
    pi_lo,pi_hi = lower_sqrt(1-rh),upper_sqrt(1-rl)
    pb_lo,pb_hi = lower_sqrt(tl),upper_sqrt(th)
    rho_i,rho_b = (rl+1-pi_hi)/2,(dl+1-pb_hi)/2
    gamma_i,gamma_b = pi_lo*(1-pi_hi)/2,pb_lo*(1-pb_hi)/2
    assert min(rho_i,rho_b,gamma_i,gamma_b)>0
    c_lo = lower_sqrt((1-pi_hi*pb_hi+alpha)/2)
    e_hi = upper_sqrt((1-pi_lo*pb_lo-alpha)/2)
    bt_lo,bt_hi = lower_sqrt(tl*dh),upper_sqrt(th*dl)
    delta_hi = upper_sqrt(rh*(1-rh))-bt_lo
    assert delta_hi>=0
    out = locals().copy()
    del out['box']
    return out

def geometry(c, Dhi, flo, fhi):
    R = (1-flo)*c['eps_hi']
    m = fhi*c['eps_hi']/(c['eps_hi']+c['hlo'])
    z2 = fhi*c['eps_hi']/(2*c['alpha'])
    sm,sz,om = upper_sqrt(m),upper_sqrt(z2),lower_sqrt(1-m)
    assert om>0 and c['dh']>c['rl']
    p_min = lower_sqrt(1-Dhi)
    ir,br = upper_sqrt(Dhi*c['rh']),upper_sqrt(Dhi*c['dh'])
    i1 = p_min*c['pi_lo']-ir
    i2 = 1-upper_sqrt((1-Dhi)*(1-c['rl']))-ir
    b1 = p_min*c['pb_lo']-br
    b2 = 1-c['pb_hi']-br
    assert min(i1,i2,b1,b2)>0
    mui,mub = i1*i2,b1*b2
    defects = R*max(1/(4*lower_sqrt(c['rho_i']*c['rho_b'])),
                    1/(4*lower_sqrt(c['gamma_i']*c['gamma_b'])))
    cross = min(R/(2*lower_sqrt(mui*mub)),upper_sqrt(m*R/mub))
    sym = (defects+cross+sm*sz)/om
    T = 1-z2-m-R*max(1/mub,1/(2*c['rho_b']),1/(2*c['gamma_b']))
    assert T>0
    center = c['c_lo']*om-c['e_hi']*sz-((upper_sqrt(c['dh'])-lower_sqrt(c['rl']))*sm+upper_sqrt(c['dh'])*sym)/2
    g = min(center,lower_sqrt(c['dl']*T))-upper_sqrt((c['e_hi']*sz)**2+c['dh']*sym**2)
    assert 0<g<=1
    floor = c['bt_lo']*lower_sqrt(T)-c['delta_hi']*sm-c['bt_hi']*sym
    G = max((1-p_min*c['pi_lo'])/mui,(1-p_min*c['pb_lo'])/mub)
    V = R*(1+(1+G)/g**2)
    assert floor>0 and V>0
    out = locals().copy()
    del out['c']
    return out

def arithmetic():
    c = coordinates()
    A,B = c['A'],c['B']
    M,w = A*B,A-B
    digest_bands = sha256()
    area = Q(0)
    worst = worst_squared = worst_control = None
    failing_controls = 0
    for j in range(N):
        Dlo,Dhi = B*Q(j,N),B*Q(j+1,N)
        mid = (Dlo+Dhi)/2
        determinant_mid = (A+mid)*(B-mid)
        assert determinant_mid>0
        for k in range(N):
            flo,fhi = Q(k,N),Q(k+1,N)
            area += (Dhi-Dlo)*(fhi-flo)
            geo = geometry(c,Dhi,flo,fhi)
            V = geo['V']
            caps = []
            for eta in (V/w,upper_sqrt(V*mid/determinant_mid)):
                assert eta>0
                gamma = 1+eta
                beta = (1+1/eta)*V-gamma*w
                Dstar = min(Dhi,max(Dlo,beta/(2*gamma)))
                cap_sq = gamma*(M-Dstar**2)+beta*Dstar
                assert cap_sq>0
                caps.append(dict(eta=eta,gamma=gamma,beta=beta,argmax=Dstar,cap_sq=cap_sq))
            upper = upper_sqrt(min(x['cap_sq'] for x in caps))
            margin = geo['floor']-upper
            squared = geo['floor']**2-min(x['cap_sq'] for x in caps)
            control = geo['floor']-upper_sqrt(caps[0]['cap_sq'])
            failing_controls += control<=0
            assert margin>Q(1,2000) and squared>0
            band = dict(indices=[j,k],D_band=[Dlo,Dhi],f_band=[flo,fhi],geometry=geo,
                        Young_caps=caps,trace_upper=upper,margin=margin,squared_margin=squared,
                        first_weight_only_margin=control)
            digest_bands.update(emit(band))
            if worst is None or margin<worst['margin']:
                worst = band
            if worst_squared is None or squared<worst_squared['squared_margin']:
                worst_squared = band
            if worst_control is None or control<worst_control['first_weight_only_margin']:
                worst_control = band
    assert area == B
    return dict(shift=SHIFT,root_and_tick_scale=SCALE,coordinate_enclosures=c,number_of_closed_bands=N*N,
                bands_per_axis=N,strict_uniform_margin_gt=Q(1,2000),minimum=worst,
                minimum_margin_ticks=bracket(worst['margin']),
                minimum_squared_margin_ticks=bracket(worst_squared['squared_margin']),
                minimum_squared_margin_band=worst_squared['indices'],
                exact_band_stream_sha256=digest_bands.hexdigest(),
                first_weight_only_control=dict(nonpositive_bands=failing_controls,
                    minimum_band=worst_control['indices'], minimum_margin=worst_control['first_weight_only_margin'],
                    minimum_margin_ticks=bracket(worst_control['first_weight_only_margin'])))
