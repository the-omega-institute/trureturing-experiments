"""Independent cusp-depth algebra, inherited-scale checks and sign certificates.

The complete BBLS cusp and physical graph are written inputs, not Lean facts.
The affine examples concern incomplete source/forcing assumptions only.
"""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import sympy as sp
from flint import arb, ctx

ctx.prec = 240
COUNT = 0


def check(proposition):
    global COUNT
    assert proposition
    COUNT += 1


def run():
    h, q, C, S, D = sp.symbols('h q C S D', positive=True)
    ap, am, gp, gm, Rp, Rm = sp.symbols('ap am gp gm Rp Rm')
    cusp_p = h * sp.log(h) / q + ap*h - h*h/2 + Rp
    cusp_m = h * sp.log(h) / q + am*h - h*h/2 + Rm
    # d=-E(r)=Delta g - Delta Phi at a root, with reflected Delta g.
    check(sp.simplify((h*gp-cusp_p) -
          (h*(sp.log(1/h)/q+gp-ap+h/2)-Rp)) == 0)
    check(sp.simplify((-h*gm-cusp_m) -
          (h*(sp.log(1/h)/q-gm-am+h/2)-Rm)) == 0)
    beta = S-D-C/q-1/(2*q*q)
    Lambda = q*(S-D)-C-1/(2*q)
    check(sp.simplify(q*beta-Lambda) == 0)
    t = sp.symbols('t', real=True)
    scale = sp.exp(-q*beta-1)
    value = h*(sp.log(1/h)/q-beta)
    check(sp.simplify(sp.diff(value, h) -
                     (sp.log(1/h)/q-beta-1/q)) == 0)
    check(sp.simplify(sp.diff(value, h, 2) + 1/(q*h)) == 0)
    # At h=exp(-q beta-1), the unique unrestricted maximum is scale/q.
    check(sp.simplify(value.subs(h, scale)-scale/q) == 0)
    # Normalized curve (1+t)e^-t has unique maximum1 for t>-1.
    check(sp.simplify(sp.diff((1+t)*sp.exp(-t), t)+t*sp.exp(-t)) == 0)
    # The BBLS complete functional equation is valid for all h>0.
    # Its signed kernel annihilates constants. Centering Phi in [m,M]
    # costs W/2, rather than an unsigned Delta cost W.
    u = sp.symbols('u', positive=True)
    kernel = u*(3*u-h)
    signed_mass = h**3-2*sp.integrate(kernel,(u,0,h))
    absolute_mass = h**3+2*(-sp.integrate(kernel,(u,0,h/3))+
                           sp.integrate(kernel,(u,h/3,h)))
    check(sp.simplify(signed_mass) == 0)
    check(sp.simplify(absolute_mass-56*h**3/27) == 0)
    check(sp.simplify(sp.pi**2/48*56/27-7*sp.pi**2/162) == 0)
    for qq in range(1, 100):
        for den in (1, 2, 7, 100):
            hh = F(1, qq*qq*den)
            check(hh <= F(1, qq*qq))
            check(hh/2 <= F(1, 2*qq*qq))
            check(qq**3*hh**2 <= F(1, qq))

    root = Path(__file__).resolve().parents[2]
    original_bytes = (root/'r504'/'farey_strip.json').read_bytes()
    original = json.loads(original_bytes)
    lo, hi = (F(int(a), int(b)) for a,b in original['corridor'])
    p0, q0 = map(int, original['mediant'])
    r = F(p0, q0)
    check(lo < r < hi)
    left_radius = (r-lo)*q0*q0
    right_radius = (hi-r)*q0*q0
    check(left_radius < 1)
    check(right_radius > 1)
    check(right_radius < F(6,5))
    check(hi-r < 1)
    # The actual-pair r504 separation supplier is far below q^-2.
    logA = arb(original['log10_Astar'])
    Astar = (logA*arb(10).log()).exp()
    B0 = arb(97)/32
    W = arb.pi()**2/24
    CC = 7*arb.pi()**2/162
    DD = 2*(1+arb(q0).log())+(2*arb(q0).log()+1)/q0
    SS = Astar-B0*W
    LL = q0*(SS-DD)-CC-arb(1)/(2*q0)
    right_slope = SS-DD-CC/q0
    check(SS > 0)
    check(right_slope > 0)
    check(LL > 2*arb(q0).log())
    log_rot_radius = arb(original['log10_negative_log_rotation_bound'])
    check(log_rot_radius > (2*arb(q0).log()).log()/arb(10).log())
    # dcap=exp(-LL-1)/q0. Keep the enormous exponential symbolic.
    negative_log_dcap = LL+1+arb(q0).log()
    logw = arb(original['log10_straddling_width'])*arb(10).log()
    # w=W/(q0^3 Q(r)^3); this retains the actual Q(r)^3 scaling.
    physical_scaling_offset = -3*arb(q0).log()+W.log()-logw
    negative_log_Fcap = negative_log_dcap+physical_scaling_offset
    # Cancel the shared Lambda algebraically before comparing huge balls.
    check(physical_scaling_offset > 0)
    log10negF = negative_log_Fcap.log()/arb(10).log()
    check(abs(log10negF-log_rot_radius) < arb('1e-44'))
    # The all-h remainder permits actual asymmetric corridor radii directly;
    # no prior actual-pair separation estimate is required by this variant.
    rhoL = arb((r-lo).numerator)/(r-lo).denominator
    rhoR = arb((hi-r).numerator)/(hi-r).denominator
    local_debit = q0*rhoL/2+CC*q0**4*rhoL**2
    Lambda_asymmetric = q0*(SS-DD)-local_debit
    right_slope_asymmetric = SS-DD-CC*q0**3*rhoR**2
    check(right_slope_asymmetric > 0)
    # Compare only the exactly cancelled correction, not huge common balls.
    gain_over_symmetric = CC+arb(1)/(2*q0)-local_debit
    check(gain_over_symmetric > 0)
    check(gain_over_symmetric < 1)
    asym_log_Fcap = Lambda_asymmetric+1-2*arb(q0).log()+W.log()-logw
    asym_readout = asym_log_Fcap.log()/arb(10).log()
    check(abs(asym_readout-log_rot_radius) < arb('1e-44'))

    # All-real, literal-source cusp gives IVT sign certificates for a fitted
    # affine graph. These are NOT claims about the original physical graph.
    aa = (2*arb.pi()).log()-arb.const_euler()-1
    check(abs(aa) < 3)
    examples = []
    for slope in (10, 20, 40, 100, 1000):
        HH = (-(arb(slope)+aa)).exp()
        h0 = HH/arb(1).exp()
        depth = h0/2
        check(0 < h0 < HH < 1)
        # E(-H)=-depth+H^2/2-R(H).
        e_left_upper = -depth+HH**2/2+CC*HH**3
        # E(-h0)=h0-depth+h0^2/2-R(h0).
        e_middle_lower = h0-depth+h0**2/2-CC*h0**3
        # E(+h0)=(2s+1)h0-depth+h0^2/2-R(h0).
        e_right_lower = (2*slope+1)*h0-depth+h0**2/2-CC*h0**3
        check(e_left_upper < 0)
        check(e_middle_lower > 0)
        check(e_right_lower > 0)
        check(depth > 0)
        # B=1 and Acal=slope-E, |E|<1 on [-H,h0].
        uniform_E = slope*HH+depth+W
        check(uniform_E < 1)
        check(arb(slope)-uniform_E > slope-1)
        examples.append({'slope': slope, 'minus_H_upper': str(e_left_upper),
                         'minus_h0_lower': str(e_middle_lower),
                         'plus_h0_lower': str(e_right_lower),
                         'uniform_E_bound': str(uniform_E)})

    result = {
        'scope': 'independent supporting written checks, not Lean acceptance',
        'input_r504_sha256': hashlib.sha256(original_bytes).hexdigest(),
        'anchor_reduced': [str(p0),str(q0)],
        'left_corridor_distance_times_q_squared': str(left_radius),
        'right_corridor_distance_times_q_squared': str(right_radius),
        'whole_right_corridor_in_cusp_radius': False,
        'global_complete_cusp_remainder_used': True,
        'centered_complete_kernel_mass': '56*h^3/27; Phi centered radius pi^2/48',
        'asymmetric_depth_uses_r504_separation_supplier': False,
        'symmetric_variant_uses_r504_separation_supplier': True,
        'Lambda_symmetric': 'q*(Astar-B0*W-Dq)-C-1/(2*q)',
        'Lambda_asymmetric': 'q*(Astar-B0*W-Dq)-q*rhoL/2-C*q^4*rhoL^2',
        'right_slope_asymmetric': 'Astar-B0*W-Dq-C*q^3*rhoR^2',
        'necessary_signed_anchor_depth': '0 < -E(r) < exp(-Lambda-1)/q',
        'log10_negative_log_graph_depthcap': str(negative_log_dcap.log()/arb(10).log()),
        'log10_negative_log_physical_depthcap': str(log10negF),
        'log10_negative_log_asymmetric_physical_depthcap': str(asym_readout),
        'asymmetric_Lambda_gain_over_symmetric': str(gain_over_symmetric),
        'original_height_changed': False,
        'original_anchor_depth_acquired': False,
        'original_uniqueness_claimed': False,
        'fitted_affine_sign_certificates': examples,
        'supporting_assertions': COUNT,
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='fitted_affine_sign_certificates'}))


if __name__ == '__main__':
    run()
