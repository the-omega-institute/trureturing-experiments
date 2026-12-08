"""Independent complete-source reference and original smooth threshold checks.

Requires Python >=3.12 and python-flint==0.8.0; paths are explicit.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
spec = importlib.util.spec_from_file_location('evaluator', Path(__file__).with_name('flattened_laplace.py'))
ev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ev)


def small_reference():
    ctx.prec = 768
    checks = 0
    maximum_ratio = arb(0)
    for A, S in [(0,1), (1,3), (2,5), (3,7), (8,13)]:
        for a0 in [-1, 0, 1]:
            a = arb(a0)
            K,h,M,R,errors,_ = ev.schedule(A,S,a,16)
            evaluator = ev.Evaluator(K+1,A,S)
            found = arb(0)
            for j in range(-M,R+1):
                t = (j*h).exp()
                found += h*t**3*ev.extract(evaluator.flattened(t),a)/2
            actual = arb(0)
            for r in range(1,S+1):
                u = arb((A*r) % S)/S
                b2 = u*u-u+arb(1)/6
                b3 = u**3-3*u*u/2+u/2
                actual += b2*arb(2).zeta(arb(r)/S)/S**2-a*b3*arb(3).zeta(arb(r)/S)/(3*S**3)
            radius = sum(errors.values(),arb(0))+found.rad()+actual.rad()
            assert abs(found-actual) < radius
            assert radius < arb(2)**(-16)
            ratio = abs(found-actual)/radius
            if ratio.upper() > maximum_ratio.upper(): maximum_ratio = ratio
            checks += 1
    return {'complete_Hurwitz_comparisons':checks, 'p':16, 'bits':ctx.prec,
            'maximum_error_to_certificate_ratio':maximum_ratio.str(12)}


def smooth(input_path, source_path):
    ctx.prec = 36000
    d = json.loads(Path(input_path).read_text())
    b,dd,sigma = 1000,1999,-1
    pi = arb.pi()
    kap = (2*pi).log()-arb.const_euler()
    def V(a,q):
        return sum(((arb(2*(a*j % q))/q-1)*(pi*j/q).cot()
                    for j in range(1,(q-1)//2+1)),arb(0))
    vb,vd = V(dd,b),V(b,dd)
    p = arb(dd)/b
    T = ((1-p)*p.log()/2+(p+1)*kap/2-pi*(vb+vd)/(2*b))/p.sqrt()
    lam = -1+(1-sigma*b)*kap/2+sigma*(b+dd)*p.log()/2-sigma*pi*(vb-vd)/2
    y = arb(int(d['y_num']))/arb(int(d['y_den']))
    v = 1/y
    c,Q = b+v,dd+2*v
    B = b*dd/(c*Q)
    zeta0 = sigma*v/(dd*c)
    s0 = (1-zeta0).sqrt()
    a = -4*v+(4/Q+2/c)*v*v
    stored_a = arb(int(d['a_num']))/arb(int(d['a_den']))
    assert a.overlaps(stored_a)
    A2 = (2*v/dd).log1p()+v/c*(1+(zeta0-arb(b)/dd)*(arb(1)/2+zeta0/3+zeta0*zeta0/4)
                                    -T*(arb(b)/dd).sqrt()/(1+s0)**2)
    Csm = (y.log()-lam+A2)/(B*v*v)
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = 1/arb(4*b*(2*b-1))
    EA = v**4/(5*arb(b)**4*dd**3*(1-rho))
    Esm = EA/(B*v*v)+CI*v*v+C3*v**3/b
    assert Esm < arb(10)**(-4550)
    scaled_floor = Csm*arb(10)**3512
    index = ev.exact_int(scaled_floor.floor())
    digest = hashlib.sha256(str(index).encode()).hexdigest()
    assert digest == '39dc17cfe20ce6dcb99b69bbc848ced33baa8db1f872cd043b98f33543445043'
    result = {'smooth_floor_3512':str(index), 'smooth_floor_sha256':digest,
              'smooth_analytic_error':Esm.str(20),
              'smooth_actual_arithmetic_radius':Csm.rad().str(20), 'bits':ctx.prec}
    if source_path:
        source = json.loads(Path(source_path).read_text())
        approximation = arb(source['approximation'])
        analytic = arb(source['analytic_radius'])
        residual = Csm-approximation+arb(0,analytic.upper())+arb(0,Esm.upper())
        result['residual_enclosure'] = residual.str(20)
        result['residual_contains_zero'] = residual.contains(0)
        result['residual_sign'] = -1 if residual < 0 else 1 if residual > 0 else 0
    return result


def compare(smooth_path, source_path, second_source_path, wall_path=None):
    ctx.prec = 18000
    smooth_data = json.loads(Path(smooth_path).read_text())
    index = int(smooth_data['smooth_floor_3512'])
    threshold = arb(2*index+1)/(2*arb(10)**3512)+arb(0,arb(10)**(-3512)/2)
    source_data = json.loads(Path(source_path).read_text())
    second_data = json.loads(Path(second_source_path).read_text())
    first = arb(source_data.get('approximation',source_data.get('finite_approx')))
    second = arb(second_data.get('approximation',second_data.get('finite_approx')))
    first_error = arb(source_data['analytic_radius'])
    second_error = arb(second_data['analytic_radius'])
    first_interval = first+arb(0,first_error.upper())
    second_interval = second+arb(0,second_error.upper())
    assert first_interval.overlaps(second_interval)
    assert not first_interval.contains(threshold)
    assert not second_interval.contains(threshold)
    residual = threshold-second+arb(0,second_error.upper())+arb(0,arb(smooth_data['smooth_analytic_error']).upper())
    lo,hi = '-9.24089864927838114e-65','-9.24089864927838095e-65'
    assert residual > arb(lo) and residual < arb(hi)
    assert residual < arb('-1e-3507')
    result = {'source_intervals_overlap':True,
            'source_intervals_exclude_original_smooth_threshold':True,
            'finite_approximation_difference':(first-second).str(18),
            'smooth_minus_independent_finite':(threshold-second).str(18),
            'conditional_actual_residual_enclosure':residual.str(18),
            'strict_residual_lower':lo,'strict_residual_upper':hi,
            'source_radius_improvement':(arb('2.860729e-42')/second_error).str(18),
            'original_pair_window_excluded_under_inherited_supplier':True}
    if wall_path:
        wall = json.loads(Path(wall_path).read_text())
        S = arb(int(wall['S']))
        w = arb.pi()**2/(24*S**3)
        y = arb(int(wall['y_num']))/arb(int(wall['y_den']))
        height = -residual/(2*((1000*y+1)*(1999*y+2))**(arb(3)/2))
        assert residual < -w and height > 0
        result.update({'pair_window':w.str(20),
                       'negative_residual_over_window':(-residual/w).str(20),
                       'conditional_original_height_difference':height.str(20)})
    return result


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['reference','smooth','compare'])
    ap.add_argument('--input')
    ap.add_argument('--source')
    ap.add_argument('--second-source')
    ap.add_argument('--wall')
    ap.add_argument('--output',required=True)
    args=ap.parse_args()
    if args.mode=='reference':
        result = small_reference()
    elif args.mode=='smooth':
        result = smooth(args.input,args.source)
    else:
        result = compare(args.input,args.source,args.second_source,args.wall)
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='smooth_floor_3512'}))
