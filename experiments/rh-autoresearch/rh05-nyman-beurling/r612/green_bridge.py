"""Finite algebra and directed controls for the written PLUS-parent Green bridge.

Requires Python >=3.12, sympy, python-flint. These controls do not prove the
cited infinite BBLS identities and are not Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, key):
    assert value, key
    COUNT[key] += 1


def eq(lhs, rhs, key):
    ck(sp.cancel(lhs-rhs) == 0, key)


def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator


def algebra():
    u, h, v, theta = sp.symbols('u h v theta', positive=True)
    V = u+h
    ia = 1/V-h/(2*V**2)-1/(v+h)+h/(2*(v+h)**2)
    ib = 1/(2*V**2)-1/(2*(v+h)**2)
    raw = (6*u**3/v**4-2*u**2/v**3
           -2*h*V**2*u*(1/(v**2*(v+h)**3)-6*ia/v**4+2*ib/v**3))
    kernel = 2*u*V/h*(u/v**3-V/(v+h)**3)
    eq(raw, kernel, 'complete_Fubini_kernel')
    eq(kernel.subs(v, u), 2*(1/u+1/V), 'literal_moving_coefficient')
    primitive = u*V/h*(-u/v**2+V/(v+h)**2)
    eq(sp.diff(primitive, v), kernel, 'kernel_mass_primitive')
    eq(-primitive.subs(v, u), 1, 'kernel_mass_one')
    eq(sp.diff(kernel, v).subs(v, u),
       -6*(u*u+u*V+V*V)/(u*u*V*V), 'complete_endpoint_derivative')
    a = u+theta
    base = 6*a**3/(v+theta)**4-2*a**2/(v+theta)**3
    anti = 2*u*V*(-(u+theta)/(v+theta)**3)/h
    eq(sp.diff(anti, theta), u*V*base/(h*a*a), 'translated_base_mixture')
    eq(anti.subs(theta, h)-anti.subs(theta, 0), kernel, 'mixture_endpoints')
    eq(u*V/h*(1/(3*u**3)-1/(3*V**3)),
       (u*u+u*V+V*V)/(3*u*u*V*V), 'mixture_error_factor')
    eq(sp.Rational(36)+sp.Rational(12,3125),
       sp.Rational(112512,3125), 'base_absolute_derivative_norm')
    eq(sp.Rational(112512,3125)/384, sp.Rational(293,3125),
       'inherited_exact_Green_constant')
    s = sp.symbols('s', real=True)
    B2 = s*s-s+sp.Rational(1,6)
    B3 = s**3-sp.Rational(3,2)*s*s+s/2
    B4 = s**4-2*s**3+s*s-sp.Rational(1,30)
    eq(sp.diff(B3,s)/3,B2,'B3_primitive_normalization')
    eq(sp.diff(B4,s)/12,B3/3,'B4_primitive_normalization')
    eq(B4, s*s*(1-s)**2-sp.Rational(1,30),'B4_range_factorization')
    ck(Q(-1,30)/12+Q(1,5760)==-Q(1,384),'centered_B4_lower')
    ck(Q(7,240)/12+Q(1,5760)==Q(1,384),'centered_B4_upper')
    t,r,c=sp.symbols('t r c',positive=True)
    L=sp.log(1+t/r)
    J=((t*t*(sp.log(t)+c)/(2*r*(r+t)**2)
        -(L+r/(r+t)-1)/(2*r))
       -(L+2*r/(r+t)-r*r/(2*(r+t)**2)-sp.Rational(3,2))/2)
    eq(sp.diff(J,t), (t*(sp.log(t)+c)-t*t/2)/(r+t)**3,
       'elementary_increment_primitive_d_one')
    # The two elementary pieces carry different d weights.
    d=sp.symbols('d',positive=True)
    J=(t*t*(sp.log(t)+c)/(2*r*(r+t)**2)
       -(L+r/(r+t)-1)/(2*r))/d
    J-=(L+2*r/(r+t)-r*r/(2*(r+t)**2)-sp.Rational(3,2))/2
    eq(sp.diff(J,t), (t*(sp.log(t)+c)/d-t*t/2)/(r+t)**3,
       'full_elementary_increment_primitive')
    for b in range(1,25):
        d=2*b+1
        for x in [Q(1,100),Q(1,3),Q(1),Q(19,7),Q(10**80)]:
            U=x+Q(2,d);V=x+Q(1,b);h=Q(1,b*d)
            ck(V-U==h,'same_physical_shifts')
            factor=(U*U+U*V+V*V)/(3*U*U*V*V)
            ck(factor<=1/U**2<1/x**2,'stronger_error_denominator')
            z=h/V;rho=Q(1,4*b*(2*b-1))
            ck(0<z<Q(b,d) and z<1,'smooth_series_domain')
            if x>=4:ck(z<rho,'inherited_global_series_domain')
            exact_front=(U/b)*(Q(b,d)-z)*z**3/(5*(1-z))
            vv=1/x;scaled=Q(b*d)/((b+vv)*(d+2*vv))
            oldfront=vv**4/(5*b**4*d**3*(1-rho))/(scaled*vv*vv)
            ck(exact_front<oldfront,'old_front_allowance_covers_exact_smooth_tail')


def parent(b):
    d=2*b+1;pi=arb.pi();kap=(2*pi).log()-arb.const_euler();r=arb(b)/d
    def vc(a,q):
        return sum(((arb(2*(a*j%q))/q-1)*(pi*j/q).cot()
                    for j in range(1,(q-1)//2+1)),arb(0))
    vb,vd=vc(b,d),vc(d,b)
    Ar=(1-r)*r.log()/2+(1+r)*kap/2-pi*(vb+vd)/(2*d)
    T=Ar/r.sqrt()
    cp=pi*vb+2*arb(d).log()+kap-1
    J0=(r.log()+1+kap)/(2*r)-Ar/r
    lam=-1+(1-b)*kap/2+(b+d)*(arb(d)/b).log()/2-pi*(vd-vb)/2
    return d,r,Ar,T,cp,J0,lam


def smooth(x,b,p):
    d,r,Ar,T,cp,J0,lam=p
    U=x+arb(2)/d;V=x+arb(1)/b;B=b*x+1;D=d*x+2
    t=1/(d*D);w=B/D;L=(t/r).log1p();E=t*(t.log()+cp)/d-t*t/2
    JE=(t*t*(t.log()+cp)/(2*r*w*w)-(L+r/w-1)/(2*r))/d
    JE-=(L+2*r/w-r*r/(2*w*w)-arb(3)/2)/2
    direct=(2*(B*D)**arb('1.5')*T-2*B*D**2*Ar-B*D**2*L
            +2*B*D**2*t*J0-D**3*E-2*B**2*D*JE)
    z=1/(d*B);g=(-(-z).log1p()-z)/z**2
    term=T*r.sqrt()/(1+(1-z).sqrt())**2
    exact=U*V*(U.log()-lam)+U/b*(1+(z-r)*g-term)
    truncated=U*V*(U.log()-lam)+U/b*(1+(z-r)*(arb(1)/2+z/3+z*z/4)-term)
    ck(direct.overlaps(exact),'BBLS92_exact_smooth_dictionary')
    front=(U/b)*(r-z)*z**3/(5*(1-z))
    ck(exact<truncated and abs(exact-truncated)<front,'signed_smooth_truncation')
    return exact,truncated,front


def main():
    algebra()
    ctx.prec=1024
    for b in [1,2,5,1000]:
        p=parent(b)
        for x in [arb(1)/3,arb(1),arb(10),arb(10)**30]:smooth(x,b,p)
    ctx.prec=60000
    ip=ROOT/'r519/input.json';inp=json.loads(ip.read_text())
    sm=json.loads((ROOT/'r519/smooth.json').read_text())
    ck(hashlib.sha256(ip.read_bytes()).hexdigest()==sm['input_sha256'],
       'unchanged_literal_input')
    x=ab(Q(int(inp['y_num']),int(inp['y_den'])))
    p=parent(1000);exact,truncated,front=smooth(x,1000,p)
    scale=arb(10)**sm['smooth_floor_places'];floor=int(sm['smooth_floor'])
    ck(arb(floor)/scale<truncated<(arb(floor)+1)/scale,
       'same_4037_place_smooth_floor')
    parts=[arb(q) for q in sm['Green_error_components']]
    ck(front<parts[0], 'retained_front_error_suffices')
    U=x+arb(2)/2001;V=x+arb(1)/1000
    CI=293*arb(4).zeta()/3125
    source_error=CI*(U*U+U*V+V*V)/(3*U*U*V*V)
    ck(source_error<CI/x**2, 'exact_original_second_error_suffices')
    ck(parts[1].contains(CI/x**2), 'serialized_second_error_covers_exact_value')
    ck(source_error<parts[1].upper(), 'retained_second_error_suffices')
    ck(parts[2]>0,'retained_third_allowance_unchanged')
    ck(abs(exact-truncated)+source_error<sum((q.upper() for q in parts),arb(0)),
       'original_complete_Green_budget_covers_bridge')
    out={'scope':'written complete physical bridge with exact algebra and Arb supporting checks; not Lean',
         'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
         'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'primary_source':'https://arxiv.org/pdf/math/0306251v1',
         'primary_source_sha256':'4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9',
         'source_locators':'printed pp35,38-41; Propositions77,85,87,89,90,92',
         'complete_kernel':'K(v)=2UV/h*(U/v^3-V/(v+h)^3)',
         'source_constant':'293*zeta(4)/3125',
         'source_error':source_error.str(100,more=True),
         'smooth_front_error':front.str(100,more=True),
         'smooth_signed_difference':(exact-truncated).str(100,more=True),
         'old_complete_error_retained':sm['complete_Green_error'],
         'smooth_floor_unchanged':True,
         'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
         'new_finite_source_nodes':0,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'green_bridge.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
