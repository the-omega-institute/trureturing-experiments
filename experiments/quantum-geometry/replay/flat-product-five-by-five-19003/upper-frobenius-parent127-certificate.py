"""Directed rational certificate on the closed R115 parent 127."""
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
import json

GRID = 838860800000
SCALE = 10**12
PARENT = (37785600000, 37888000000, 124108800000, 124313600000,
          147763200000, 147865600000)
LEAF = (37811200000, 37836800000, 124108800000, 124160000000,
        147840000000, 147865600000)
SHIFT = Q(1, 125)
N = 16
STRICT_MARGIN = Q(1, 2000)


def root_lo(x):
    assert x >= 0
    out = Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)
    assert out**2 <= x < (out + Q(1, SCALE))**2
    return out


def root_hi(x):
    out = root_lo(x)
    return out if out**2 == x else out + Q(1, SCALE)


def ticks(x):
    return [(x*SCALE).__floor__(), (x*SCALE).__ceil__()]


def encode(value):
    return (json.dumps(value, default=str, sort_keys=True,
                       separators=(',', ':'), allow_nan=False)+'\n').encode()


def interval_data():
    sl, sh, tl, th, rl, rh = map(lambda x: Q(x, GRID), PARENT)
    dl, dh = 1-th, 1-tl
    assert 0 < sl < sh and 0 < tl < th < rl < rh < min(dl, Q(1, 2))
    r_guard = root_lo(dl/rh) + root_lo(tl/(1-rl))
    t_guard = root_lo(rl/dh) + root_lo((1-rh)/th)
    assert min(r_guard, t_guard) > 2
    hlo, hhi = Q(3, 1000) + 3*sl**2, Q(3, 1000) + 3*sh**2
    Flo = root_lo(dl*rl) - root_hi(th*(1-rl)) - rl + th
    Fhi = root_hi(dh*rh) - root_lo(tl*(1-rh)) - rh + tl
    alpha = root_lo(dl*rl)
    assert 0 < hlo <= hhi < Flo <= Fhi < 2*alpha
    eps = Fhi - hlo
    A = 1-(2*tl-rh)-sl**2+SHIFT
    B = 2*th-rl-hlo-sl**2+SHIFT
    assert A > B > 0 and B < min(tl, rl, Q(1, 2))
    pi_lo, pi_hi = root_lo(1-rh), root_hi(1-rl)
    pb_lo, pb_hi = root_lo(tl), root_hi(th)
    rho_i, rho_b = (rl+1-pi_hi)/2, (dl+1-pb_hi)/2
    gam_i, gam_b = pi_lo*(1-pi_hi)/2, pb_lo*(1-pb_hi)/2
    assert min(rho_i, rho_b, gam_i, gam_b) > 0
    c = root_lo((1-pi_hi*pb_hi+alpha)/2)
    e = root_hi((1-pi_lo*pb_lo-alpha)/2)
    bt_lo, bt_hi = root_lo(tl*(1-tl)), root_hi(th*(1-th))
    Delta = root_hi(rh*(1-rh))-bt_lo
    assert Delta >= 0
    return locals()


def band(bounds, j, k):
    A, B, dl, dh, rl, rh, eps, hlo, alpha, pi_lo, pi_hi, pb_lo, pb_hi, rho_i, rho_b, gam_i, gam_b, c, e, bt_lo, bt_hi, Delta = (
        bounds[key] for key in ('A','B','dl','dh','rl','rh','eps','hlo','alpha',
                               'pi_lo','pi_hi','pb_lo','pb_hi','rho_i','rho_b',
                               'gam_i','gam_b','c','e','bt_lo','bt_hi','Delta'))
    Dlo, Dhi = B*Q(j, N), B*Q(j+1, N)
    flo, fhi = Q(k, N), Q(k+1, N)
    R = (1-flo)*eps
    m = fhi*eps/(eps+hlo)
    z2 = fhi*eps/(2*alpha)
    z, sqrt_m, omega = root_hi(z2), root_hi(m), root_lo(1-m)
    assert omega > 0
    p_min = root_lo(1-Dhi)
    i1 = p_min*pi_lo - root_hi(Dhi*rh)
    i2 = 1-root_hi((1-Dhi)*(1-rl))-root_hi(Dhi*rh)
    b1 = p_min*pb_lo - root_hi(Dhi*dh)
    b2 = 1-pb_hi-root_hi(Dhi*dh)
    assert min(i1, i2, b1, b2) > 0
    mu_i, mu_b = i1*i2, b1*b2
    defects = R*max(1/(4*root_lo(rho_i*rho_b)), 1/(4*root_lo(gam_i*gam_b)))
    cross = min(R/(2*root_lo(mu_i*mu_b)), root_hi(m*R/mu_b))
    sym = (defects+cross+sqrt_m*z)/omega
    tailsq = 1-z2-m-R*max(1/mu_b, 1/(2*rho_b), 1/(2*gam_b))
    assert tailsq > 0
    minor = c*omega-e*z-((root_hi(dh)-root_lo(rl))*sqrt_m+root_hi(dh)*sym)/2
    g = min(minor, root_lo(dl*tailsq))-root_hi((e*z)**2+dh*sym**2)
    assert 0 < g <= 1
    floor = bt_lo*root_lo(tailsq)-Delta*sqrt_m-bt_hi*sym
    G = max((1-p_min*pi_lo)/mu_i, (1-p_min*pb_lo)/mu_b)
    V = R*(1+(1+G)/g**2)
    assert V > 0
    M, w = A*B, A-B
    stationary = M*V/(w*(w+V))
    at = min(Dhi, max(Dlo, stationary))
    cap = root_hi(M-w*at)+root_hi(V*at)
    # The separate endpoint bound is a control on the same bands.
    uncoupled = root_hi((A+Dlo)*(B-Dlo))+root_hi(V*Dhi)
    return dict(j=j, k=k, Dlo=Dlo, Dhi=Dhi, flo=flo, fhi=fhi, R_hi=R,
                m_hi=m, zsq_hi=z2, mu_i_lo=mu_i, mu_b_lo=mu_b, tailsq_lo=tailsq,
                g_lo=g, G_hi=G, V_hi=V, tail_trace_lo=floor, D_stationary=stationary,
                D_maximizer=at, combined_trace_hi=cap, uncoupled_trace_hi=uncoupled,
                margin=floor-cap, uncoupled_margin=floor-uncoupled)


def witness():
    s = Q(2955,65536)
    ui, ub = Q(1087391,10**7), Q(3027561,10**7)
    def circle(u):
        v, w = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        assert v*v+w*w == 1 and min(v, w) > 0
        return v, w, v*v-w*w, 2*v*w
    vi, wi, pi, sr = circle(ui)
    vb, wb, pb, sd = circle(ub)
    r, t = sr**2, pb**2
    assert 1-r == pi**2 and 1-t == sd**2 and 0 < pi < 1 and 0 < pb < 1
    assert all(Q(LEAF[k], GRID) < v < Q(LEAF[k+1], GRID)
               for k, v in zip((0, 2, 4), (s, t, r), strict=True))
    a, b = Q(720549,10**6), Q(923049,10**6)
    c = wi*vb+wb*vi
    assert 0 < a < c and 0 < b < sd
    # The two simultaneous signs of the circle pencil reduce to I minus the
    # pencil by changing the signs of both circle coefficients.
    disc = (pi+pb)**2-4*(pi*pb+a*a)*(1-a*a)
    assert pi*pb+a*a > 0 and disc < 0 and t+b*b < 1
    q, w2, C = 3+2*t-r, 2+2*a*a+b*b, pb*b
    Lambda = 4-s*s
    h = Q(3,1000)+3*s*s
    x0 = q+w2-7-h
    assert x0 > 0
    d1, d2 = Lambda+SHIFT-q, Lambda+SHIFT-w2
    determinant = d1*d2-C*C
    assert min(d1,d2) > 0 and determinant < 0
    p2, H22 = Q(1023,1025), -Q(64,1025)
    assert p2*p2+H22*H22 == 1
    d1_2, d2_2 = Lambda-(q-H22**2), Lambda-(w2+H22**2)
    determinant_2 = d1_2*d2_2-(C+p2*H22)**2
    cap_violation = 1+H22**2
    assert min(d1_2,d2_2,determinant_2) > 0 and cap_violation > 1
    return dict(s=s, t=t, r=r, u_i=ui, u_B=ub, p_i=pi, p_B=pb,
                sqrt_r=sr, sqrt_d=sd, H34=a, H55=b, L34=a/c, L55=b/sd,
                q=q, w2=w2, C=C, x0=x0, discriminant_ticks=ticks(disc),
                shifted_diagonal_deficits=(d1,d2), shifted_determinant=determinant,
                shifted_determinant_ticks=ticks(determinant), p2_second=p2,
                H22_second=H22, second_diagonal_deficits=(d1_2,d2_2),
                second_determinant=determinant_2,
                second_determinant_ticks=ticks(determinant_2), second_cap_violation=cap_violation)


def certify():
    bounds = interval_data()
    rows = [band(bounds, j, k) for j in range(N) for k in range(N)]
    assert all(row['margin'] > STRICT_MARGIN for row in rows)
    assert all(row['tail_trace_lo'] > row['combined_trace_hi'] > 0 for row in rows)
    assert sum((row['Dhi']-row['Dlo'])*(row['fhi']-row['flo']) for row in rows) == bounds['B']
    minimum = min(rows, key=lambda row: row['margin'])
    control = min(rows, key=lambda row: row['uncoupled_margin'])
    assert control['uncoupled_margin'] < 0
    ledger = sha256()
    for row in rows:
        ledger.update(encode(row))
    return dict(grid=GRID, parent=list(PARENT), leaf=list(LEAF), shift=SHIFT,
                coordinate_enclosures=bounds, bands=len(rows), bands_per_axis=N,
                strict_margin_gt=STRICT_MARGIN, minimum_band=minimum,
                minimum_ticks=ticks(minimum['margin']), band_sha256=ledger.hexdigest(),
                uncoupled_control_minimum_ticks=ticks(control['uncoupled_margin']),
                uncoupled_control_band=[control['j'],control['k']], witnesses=witness())


if __name__ == '__main__':
    print(encode(certify()).decode(), end='')
