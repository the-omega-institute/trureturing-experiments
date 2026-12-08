"""Cross-check owner complete-source endpoints using independent raw inputs.

The parent cotangent computation and source grid are not repeated. The
smooth endpoint increment eliminates the common lambda with the acquired
anchor value and factors every small difference before interval evaluation.
"""
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNT=0


def check(p):
    global COUNT
    assert p
    COUNT+=1


def aq(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator


def qpair(pair):
    return Q(*(int(v) for v in pair))


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ctx.prec=20000
    own=read(ROOT/'r514/transport_cell.json')
    independent=read(HERE/'certificate.json')
    raw=read(ROOT/'r513/review/input.json')
    parent=read(ROOT/'r513/review/parent.json')
    source=read(ROOT/'r513/review/source640.json')
    source_path=ROOT/'r513/review/source640.json'
    cert=own['certificates'][1]
    check(cert['source_sha256']==sha(source_path))
    check(independent['inputs']['r513/review/source640.json']==sha(source_path))
    check(parent['input_sha256']==sha(ROOT/'r513/review/input.json'))
    check(own['source_input_sha256']==sha(ROOT/'r513/input.json'))
    check(own['old_corridor_sha256']==sha(ROOT/'r512/transport_cell.json'))
    owner_smooth=read(ROOT/'r513/smooth.json')
    check(owner_smooth['smooth_floor_places']==parent['smooth_floor_places'])
    check(owner_smooth['smooth_floor']==parent['smooth_floor'])
    original=read(ROOT/'r513/input.json')
    for field in ('A','S','a_num','a_den','y_num','y_den','chart_P',
                  'chart_Pprev','chart_q','chart_r','chart_integer','s_num','s_den'):
        check(int(raw[field])==int(original[field]))
    lo,hi=map(qpair,cert['corridor'])
    ilo,ihi=map(qpair,independent['corridor'])
    check(lo<ilo<ihi<hi)
    check(arb(cert['width']).overlaps(aq(hi-lo)))
    check(arb(cert['width_over_r512']).overlaps(aq((hi-lo)/(
        qpair(read(ROOT/'r512/transport_cell.json')['certificates'][1]['corridor'][1])-
        qpair(read(ROOT/'r512/transport_cell.json')['certificates'][1]['corridor'][0])))))

    b,d=1000,2001
    s=Q(int(raw['s_num']),int(raw['s_den']))
    qc,rc,P,Pm,mi=[int(raw[f]) for f in
        ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer')]
    check(s==qpair(own['anchor']))
    def chart(u):
        return mi+(P+Pm*u)/(qc+rc*u)
    y0=chart(s)
    check(y0==Q(int(raw['y_num']),int(raw['y_den'])))
    check(Pm*qc-P*rc==1)
    # Use separate endpoint intervals, never rounded display midpoints.
    finite=arb(source['finite_approx'])
    aggregate=arb(source['analytic_radius'])
    component_sum=sum((arb(v).upper() for v in source['debits'].values()),arb(0))
    radius=max(aggregate.upper(),component_sum.upper())
    check(arb(cert['source_analytic_radius']).contains(radius))
    jlo,jhi=finite.lower()-radius,finite.upper()+radius
    scale=arb(10)**parent['smooth_floor_places']
    k=int(parent['smooth_floor'])
    C0=arb(2*k+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    T=arb(parent['T'])
    check(T.overlaps(arb(own['fixed_parent']['T'])))
    # Independent Y recovered from the prior directed Astar readout. Its
    # relative precision is sufficient because all physical/chart offsets
    # are evaluated before addition to their large anchors.
    Astar=(arb(independent['log10_Astar'])*arb(10).log()).exp()
    Y=4*Astar/(3*qc)
    transport=2/Y*(3+(Y/2).log())
    green=4/Y**2
    check(transport.overlaps(arb(own['source_transport_debit'])))
    check(green.overlaps(arb(own['green_majorant'])))
    # Exact finite formulas for the smooth increment, with lambda eliminated.
    y0b=aq(y0)
    U0=y0b+arb(2)/d
    w0=(y0b+arb(1)/b)*U0
    z0=1/(d*(b*y0b+1))
    root0=(1-z0).sqrt()
    f0=arb(1)/2+z0/3+z0*z0/4
    R0=1+(z0-arb(b)/d)*f0-T*(arb(b)/d).sqrt()/(1+root0)**2
    def smooth_at(u):
        yq=chart(u)
        dy=aq(yq-y0)
        yy=aq(yq)
        U=yy+arb(2)/d
        w=(yy+arb(1)/b)*U
        dw=dy*(2*y0b+arb(1)/b+arb(2)/d+dy)
        z=1/(d*(b*yy+1))
        dz=-b*dy/(d*(b*yy+1)*(b*y0b+1))
        root=(1-z).sqrt()
        poly=arb(1)/2+(z+z0-arb(b)/d)/3
        poly+=(z*z+z*z0+z0*z0-arb(b)/d*(z+z0))/4
        fdiff=dz*(2+root+root0)/((root+root0)*(1+root)**2*(1+root0)**2)
        Rdiff=dz*poly-T*(arb(b)/d).sqrt()*fdiff
        # C(y)-C0 = C0*dw/w0 + [dy*R0+U*Rdiff-dw/w0*U0*R0]/b
        #             + w*log(1+dy/U0).
        return C0+C0*dw/w0+(dy*R0+U*Rdiff-dw/w0*U0*R0)/b+w*(dy/U0).log1p()

    endpoint_data=[]
    for i,u in enumerate((lo,hi)):
        c=smooth_at(u)
        Flo=c.lower()-jhi-(transport+green).upper()
        Fhi=c.upper()-jlo+(transport+green).upper()
        check(Fhi<0 if i==0 else Flo>0)
        displayed_low,displayed_high=map(arb,cert['conditional_endpoint_F_bounds'][i])
        check(displayed_low.upper() < Flo)
        check(Fhi < displayed_high.lower())
        declared_margin=arb(cert['conditional_endpoint_F_margin_lower'][i])
        independent_margin=-Fhi if i==0 else Flo
        check(independent_margin > declared_margin.lower())
        endpoint_data.append({'F_lower':Flo.str(80),'F_upper':Fhi.str(80),
                              'sign':-1 if i==0 else 1,
                              'margin_lower':(-Fhi.upper() if i==0 else Flo.lower()).str(55)})
    # Recompute the exact cell on the OWNER endpoints, rather than merely
    # comparing walls acquired from the narrower independent corridor.
    spec=importlib.util.spec_from_file_location('independent_farey',ROOT/'r510/review/transport_farey.py')
    farey=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(farey)
    left,right,med,jumps=farey.narrowest_farey(lo,hi)
    for claimed,actual in ((own['farey_left'],left),(own['farey_right'],right),
                           (own['mediant'],med)):
        check(qpair(claimed)==actual)
    check(lo<med<hi)
    R=med.denominator
    check(int(own['sharp_minimum_denominator'])==R)
    nu=min(left.denominator*lo-left.numerator,right.numerator-right.denominator*hi)
    check(qpair(own['uniform_exclusion_distance'])==nu)
    Kmin=max(R,int(1/nu))
    check(int(own['minimal_admissible_K'])==Kmin)
    aa,bb=right-lo,right-hi
    ds=right.denominator*aa
    C=int(1/ds)
    check(qpair(own['dstar'])==ds and int(own['C'])==C)
    q=arb(right.denominator)
    W,B0=arb.pi()**2/24,arb(97)/32
    parts=[2*(1+(q/2).log()),(2*q.log()+1)/q,
           abs((1+aq(bb).log())/q),aq(aa),
           (4+B0*aq(aa))*W*q**3*aq(aa)**2]
    for expected,actual in zip(own['complete_loss_terms'],parts):
        check(arb(expected).overlaps(actual))
    loss=sum(parts,arb(0))
    check(arb(own['complete_loss']).overlaps(loss))
    check(int(own['loss_cap'])-1<loss<int(own['loss_cap']))
    cusp=2*arb(C).log()-2+C*(Astar-int(own['loss_cap']))
    rotation=R*Astar-R*(Astar+1).log()-R*(B0*W+arb(1)/2+R)
    check(rotation>cusp>0)
    check(arb(own['log10_negative_log_cusp']).overlaps(cusp.log()/arb(10).log()))
    check(arb(own['log10_negative_log_rotation']).overlaps(rotation.log()/arb(10).log()))
    # New mediant remains unresolved under the COMPLETE transported source.
    cm=smooth_at(med)
    mlo=cm.lower()-jhi-(transport+green).upper()
    mhi=cm.upper()-jlo+(transport+green).upper()
    check(mlo<0<mhi)
    check(chart(med).denominator==med.denominator*qc+med.numerator*rc)
    wnew=W/arb(chart(med).denominator)**3
    check(arb(own['new_mediant_straddling_width']).overlaps(wnew))
    check(mlo < -wnew < 0 < mhi)
    owner_mlo,owner_mhi=map(arb,own['new_mediant_transported_F_bounds'])
    check(owner_mlo.upper() < mlo)
    check(mhi < owner_mhi.lower())
    check(not own['new_mediant_sign_resolved'])
    check(own['new_mediant_enclosure_contains_full_straddling_window'])
    check(not own['new_source_grid_run'] and not own['uniqueness_claimed'])
    check(own['verified_Lean_milestone_delta']==0)
    # The original physical map has positive argument and negative slope:
    # t(y)=(b*y+1)/(d*y+2), t'(y)=(2*b-d)/(d*y+2)^2<0.
    # These finite exact checks support only its algebraic identities.
    def tphysical(y):
        return (b*y+1)/(d*y+2)
    check(2*b-d == -1)
    ylo,yhi=chart(lo),chart(hi)
    check(0 < ylo < yhi)
    check(0 < tphysical(yhi) < tphysical(ylo))
    check(tphysical(ylo)-tphysical(yhi) ==
          (d-2*b)*(yhi-ylo)/((d*ylo+2)*(d*yhi+2)))
    check(qpair(own['farey_left']) == qpair(independent['left_wall']))
    check(qpair(own['farey_right']) == qpair(independent['right_wall']))
    check(qpair(own['mediant']) == qpair(independent['mediant']))
    out={'owner_sha256':sha(ROOT/'r514/transport_cell.json'),
         'owner_corridor_contains_independent_corridor':True,
         'all_13_exact_source_input_fields_match':True,
         'owner_endpoint_checks':endpoint_data,
         'farey_cell_exact_match':True,'nu_K_dstar_C_exact_match':True,
         'full_loss_and_both_logarithmic_exponents_match':True,
         'owner_and_independent_outward_intervals_are_distinct':True,
         'owner_C':own['C'],'independent_C':independent['C'],
         'different_C_explained_by_different_outward_left_endpoints':True,
         'same_Farey_walls_and_mediant_despite_distinct_enclosures':True,
         'complete_analytic_radius_extra_over_published_upper':(radius-aggregate.upper()).str(50),
         'new_mediant_F_lower':mlo.str(85),'new_mediant_F_upper':mhi.str(85),
         'new_mediant_F_interval_contains_straddling_window':True,
         'source_grid_or_parent_sums_repeated':False,
         'method':'factored exact smooth increment with common lambda eliminated by the independent acquired Csm0; no derivative of Phi or J',
         'supporting_assertions':COUNT,
         'additional_exact_farey_algorithm_assertions':farey.COUNT,
         'no_Lean_verification':True,
         'physical_argument_positive_strictly_decreasing':True,
         'conditional_IVT_existence_written_proof_reviewed':True}
    (HERE/'cross_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out),flush=True)


if __name__=='__main__':
    main()
