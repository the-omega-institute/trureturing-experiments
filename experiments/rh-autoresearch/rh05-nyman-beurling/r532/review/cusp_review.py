"""Independent exact cusp regrouping checks; no Lean or physical-root acceptance."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, floor, ceil
from pathlib import Path
import json
import sys

from flint import arb, ctx

ctx.prec = 192

assert sys.version_info >= (3, 12)
COUNTS = Counter()


def check(value, name):
    assert value, name
    COUNTS[name] += 1


def b(value):
    v = F(value) - floor(value)
    return v*v-v+F(1, 6)


def pvalue(q, delta, n, r, s):
    h = q*delta
    return h*h/2*(b((s-n*delta)/h-F(r, q))-b(-F(r, q)))


def cusp_direct(a, q, delta, n, c, upper):
    """Original residue/cusp sum over A<s<=upper."""
    aa = n*delta
    total = F(0)
    locations = []
    for r in range(1, q+1):
        u = F(a*(n+r), q)
        lo, hi = sorted([u+c*aa, u+c*upper])
        for k in range(floor(lo)-1, ceil(hi)+2):
            s = (k-u)/c
            if aa < s <= upper:
                total += F(2, q)*abs(c)*pvalue(q, delta, n, r, s)/(s*s)
                locations.append((s, r))
    return total, sorted(locations)


def cusp_inverse(a, q, delta, n, c, upper):
    aa, t = n*delta, abs(c)
    sigma = 1 if c > 0 else -1
    inv = pow(a, -1, q) if q > 1 else 0
    xi = 1/(q*q*t*delta)+F(sigma*inv, q)
    first, last = floor(q*t*aa)+1, floor(q*t*upper)
    total = q**3*delta**2*t**3*sum(
        ((b(j*xi)-b(F(sigma*inv*j+n, q)))/(j*j)
         for j in range(first, last+1)), F(0))
    locations = [(F(j, q)/t, ((-n-sigma*inv*j-1) % q)+1)
                 for j in range(first, last+1)]
    return total, locations


def run_regrouping():
    cases = 0
    for q in range(1, 10):
        for a in [-q-1, -1, 1, 2, q+1]:
            if gcd(a, q) != 1:
                continue
            for n in [1, 2, 7]:
                for delta in [F(1, 2*n), F(2, 7)]:
                    for c in [F(-3, 2), F(-1, 2), F(1, 3), F(1), F(5, 2)]:
                        aa = n*delta
                        upper = aa+F(5, 3)
                        original, old_locations = cusp_direct(a, q, delta, n, c, upper)
                        transformed, new_locations = cusp_inverse(a, q, delta, n, c, upper)
                        check(original == transformed, 'finite_original_vs_inverse_cusp_sum')
                        check(old_locations == new_locations, 'exact_cusp_location_bijection')
                        for s, r in new_locations:
                            u = F(a*(n+r), q)
                            check((u+c*s).denominator == 1, 'inverse_location_is_literal_cusp')
                        cases += 1
    return cases


def run_boundary():
    for q in range(1, 13):
        for a in range(1, q+1):
            if gcd(a, q) != 1:
                continue
            for n in [1, 2, 11]:
                delta = F(1, 2*n)
                for c in [F(-2), F(2)]:
                    aa = n*delta
                    # qtA=q is integral. Its residue's P vanishes exactly.
                    sigma = 1 if c > 0 else -1
                    inv = pow(a, -1, q) if q > 1 else 0
                    j = q
                    r = ((-n-sigma*inv*j-1) % q)+1
                    check(pvalue(q, delta, n, r, aa) == 0, 'excluded_initial_cusp_has_zero_P')
                    xi = 1/(q*q*abs(c)*delta)+F(sigma*inv, q)
                    check(b(j*xi) == b(F(sigma*inv*j+n, q)),
                          'transformed_initial_cusp_has_zero_contribution')
    for n in [1, 3, 20]:
        for c in [F(-3, 2), F(-1, 3), F(1, 2), F(2)]:
            delta = F(1, 2*n)
            value, _ = cusp_inverse(1, 1, delta, n, c, F(20))
            check(value <= 0, 'q_one_nonpositive_finite_cusp_sum')


def finite_atom(a, q, n, delta, c, cutoff):
    t = abs(c)
    sigma = 1 if c > 0 else -1
    inv = pow(a, -1, q) if q > 1 else 0
    xi = 1/(q*q*t*delta)+F(sigma*inv, q)
    scale = q**3*delta**2*t**3
    value = scale*sum(((b(j*xi)-b(F(sigma*inv*j+n, q)))/(j*j)
                      for j in range(floor(q*t*n*delta)+1, cutoff+1)), F(0))
    # Every difference is in [-1/4,1/4], sum_{j>cutoff}j^-2<1/cutoff.
    radius = scale/(4*cutoff)
    return value, radius


def sign_fixtures():
    # Preselected small parameters cover both signs; all signs use a full tail cap.
    out = []
    for a, q, n, c in [(1, 2, 1, F(-1)), (1, 1, 1, F(3)),
                        (1, 3, 100, F(1, 2)), (1, 3, 100, F(-1, 2)),
                        (2, 3, 100, F(1, 2)), (2, 3, 100, F(-1, 2))]:
        delta = F(1, 2*n)
        center, radius = finite_atom(a, q, n, delta, c, 12000)
        sign = 1 if center > radius else -1 if center < -radius else 0
        out.append({'a':a,'q':q,'N':n,'c':str(c),
                    'center_float':float(center),'radius':str(radius),
                    'certified_sign':sign})
        check(sign != 0, 'complete_cusp_sign_fixture')
    check({row['certified_sign'] for row in out} == {-1, 1}, 'both_signed_cusp_values_exist')
    return out


def ball(value):
    value = F(value)
    return arb(value.numerator)/value.denominator


def original_cusps(u, c, aa, upper):
    if not c:
        return []
    lo, hi = sorted([u+c*aa, u+c*upper])
    return [(F(k)-u)/c for k in range(floor(lo)-1, ceil(hi)+2)
            if aa < (F(k)-u)/c <= upper]


def ac_integral_residue(a, q, n, delta, theta, r, upper):
    """Integrate P*g''_ac by exact cell polynomials and certified logarithms."""
    aa, h, u = n*delta, q*delta, F(a*(n+r), q)
    alpha, beta = theta+1, theta
    points = {aa, upper}
    points.update(original_cusps(u, alpha, aa, upper))
    points.update(original_cusps(u, beta, aa, upper))
    base = F(n+r, q)
    for k in range(floor(aa/h-base)-1, ceil(upper/h-base)+2):
        node = h*(k+base)
        if aa < node < upper:
            points.add(node)
    points = sorted(points)
    value = arb(0)
    for left, right in zip(points, points[1:]):
        mid = (left+right)/2
        offa, offb = u-floor(u+alpha*mid), u-floor(u+beta*mid)
        d1 = (2*offa-1)*alpha-(2*offb-1)*beta
        d0 = offa*offa-offa-offb*offb+offb
        kk = base+floor(mid/h-base)
        p2, p1 = F(1, 2), -h*(kk+F(1, 2))
        p0 = h*h/2*(kk*kk+kk+F(1, 6)-b(-F(r, q)))
        # P(s)*g''_ac(s)=c1/s+c2/s²+c3/s³+c4/s⁴.
        coeff = [2*p2*d1, 6*p2*d0+2*p1*d1,
                 6*p1*d0+2*p0*d1, 6*p0*d0]
        value += ball(coeff[0])*ball(right/left).log()
        value += ball(coeff[1]*(1/left-1/right))
        value += ball(coeff[2]/2*(1/left**2-1/right**2))
        value += ball(coeff[3]/3*(1/left**3-1/right**3))
        # Direct polynomial checks at three interior points avoid testing only
        # a single coincidental value of the rational representation.
        for weight in [F(1, 4), F(1, 2), F(3, 4)]:
            point = (1-weight)*left+weight*right
            pp = p2*point**2+p1*point+p0
            check(pp == pvalue(q, delta, n, r, point), 'literal_P_cell_polynomial')
            ra = b(u+alpha*point)-b(u+beta*point)
            d2 = alpha*alpha-beta*beta
            check(ra == d2*point**2+d1*point+d0, 'literal_source_cell_polynomial')
    return value, len(points)-1


def variation(aa, theta):
    return (2*(abs(2*theta+1)+theta*theta+(theta+1)**2)/aa
            +4*(abs(theta)+abs(theta+1))/aa**2+F(1, 2)/aa**3)


def complete_tail(x, n):
    q = x.denominator
    return sum((ball(b((n+r)*x))*arb(2).zeta(ball(F(n+r,q)))
                for r in range(1,q+1)), arb(0))/q**2


def joint_fixture():
    a, q, n, delta, theta, upper = 1, 3, 100, F(1, 200), F(-1, 2), F(20)
    aa = n*delta
    eac, cells = arb(0), 0
    for r in range(1,q+1):
        integral, count = ac_integral_residue(a,q,n,delta,theta,r,upper)
        eac -= integral/q
        cells += count
    apos, _ = cusp_direct(a,q,delta,n,theta+1,upper)
    aneg, _ = cusp_direct(a,q,delta,n,theta,upper)
    atom = apos-aneg
    joint = eac+ball(atom)
    radius = q*q*delta*delta*variation(upper,theta)/8
    check(joint+ball(radius) < 0, 'complete_joint_negative_certificate')
    # Independent complete source via rational residue/Hurwitz regrouping.
    x = F(a,q)+theta*delta
    dd = (complete_tail(x+delta,n)-complete_tail(x,n))/ball(delta)
    kk = delta/aa**2*sum(((F(1,2)-F(r,q))*(
        b(F(a*(n+r),q)+(theta+1)*aa)-b(F(a*(n+r),q)+theta*aa))
        for r in range(1,q+1)), F(0))
    # Here theta=-1/2, hence I=0 by evenness of periodic B2.
    full = dd-ball(kk)
    check(abs(full-joint) < ball(radius), 'complete_source_matches_joint_with_full_tail')
    # Acquire the WHOLE atom contribution with its separate omitted-tail cap.
    apos_full, rp = finite_atom(a,q,n,delta,theta+1,12000)
    aneg_full, rn = finite_atom(a,q,n,delta,theta,12000)
    paired = apos_full-aneg_full
    check(paired > rp+rn, 'complete_paired_atoms_positive_certificate')
    check(full < 0, 'complete_total_remainder_negative')
    return {'parameters':{'a':a,'q':q,'N':n,'delta':str(delta),'theta':str(theta),'S':str(upper)},
            'cells':cells,'ac_through_S':eac.str(28),'atom_through_S':str(atom),
            'atom_through_S_float':float(atom),'joint_through_S':joint.str(28),
            'complete_joint_tail_radius':str(radius),
            'complete_source_remainder':full.str(28),
            'complete_atom_center_float':float(paired),'complete_atom_radius':str(rp+rn)}


def main():
    cases = run_regrouping()
    run_boundary()
    fixtures = sign_fixtures()
    joint = joint_fixture()
    result = {'scope':'independent exact finite regrouping and full-tail cusp signs; no Lean',
              'cases':cases,'counts':dict(COUNTS),'assertions':sum(COUNTS.values()),
              'fixtures':fixtures,'joint_fixture':joint,'physical_root_acquisition':False}
    (Path(__file__).with_suffix('.json')).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
