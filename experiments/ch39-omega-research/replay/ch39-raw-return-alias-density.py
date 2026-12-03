"""Bound joint Haar areas for five raw shell readings by exact rational polygon clipping."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import json
from flint import acb, arb, ctx

here = Path(__file__).resolve().parent
native = run_path(str(here/"ch39-shell-clock-transfer-map.py"))


def clip(poly, a, b, c):
    out = []
    for left,right in zip(poly, poly[1:]+poly[:1]):
        f = a*left[0]+b*left[1]-c
        g = a*right[0]+b*right[1]-c
        if f<=0:
            out.append(left)
        if (f<0<g) or (g<0<f):
            w = f/(f-g)
            out.append(tuple(l+w*(r-l) for l,r in zip(left,right)))
    return out


def polygon(rows, tolerance, bound):
    poly = [(-bound,-bound),(bound,-bound),(bound,bound),(-bound,bound)]
    for a,b in rows:
        poly = clip(clip(poly,a,b,tolerance),-a,-b,tolerance)
    return poly


def area(poly):
    return abs(sum((x*v-y*u for (x,y),(u,v) in zip(poly,poly[1:]+poly[:1])), F(0)))/2


def angle_band(poly, band_lo, band_hi, d_lo, d_hi, outer):
    total = F(0)
    for lo,hi in [(band_lo,band_hi),(-band_hi,-band_lo)]:
        bottom,top = (lo-d_hi,hi-d_lo) if outer else (lo-d_lo,hi-d_hi)
        if bottom<top:
            total += area(clip(clip(poly,0,-1,-bottom),0,1,top))
    return total


def ball(q):
    return arb(q.numerator)/q.denominator


def ceil_on_grid(x, denominator):
    return F(int((x.upper()*denominator).ceil().unique_fmpz()),denominator)


def short(x):
    return ball(x).str(17)

def approx(x, grid):
    value=F(int((x.mid()*grid).floor().unique_fmpz()),grid)
    assert abs(x-ball(value))<arb(1)/grid
    return value

def local_areas(outer, coefficients, tau, eps, curvature, bands):
    qlo,qhi=min(y for x,y in outer),max(y for x,y in outer)
    totals=[F(0)]*4
    for n in range(48):
        a,b=[qlo+(qhi-qlo)*i/48 for i in (n,n+1)]
        slab=clip(clip(outer,0,-1,-a),0,1,b)
        if not slab:
            continue
        xmin,xmax=min(x for x,y in slab),max(x for x,y in slab)
        x0,y0=(xmin+xmax)/2,(a+b)/2
        h=max(xmax-xmin,b-a)/2
        error=curvature*h*h+2*h/10**12+F(1,10**18)
        lower,upper=slab,slab
        for A,B,C in coefficients:
            factors=[acb(0,tau*ball(v)).exp() for v in (x0,x0-y0,y0)]
            a1,b1,c1=[z*f for z,f in zip((A,B,C),factors)]
            value=approx(2*((a1-A)+(b1-B)+(c1-C)).real,10**18)
            j0,j1=[approx(x,10**12) for x in (-2*tau*(a1+b1).imag,-2*tau*(c1-b1).imag)]
            offset=value-j0*x0-j1*y0
            def cut(region,width):
                return clip(clip(region,j0,j1,width-offset),-j0,-j1,width+offset)
            lower,upper=cut(lower,eps-error),cut(upper,eps+error)
        for i,value in enumerate((area(lower),area(upper),angle_band(lower,*bands,False),
                                  angle_band(upper,*bands,True))):
            totals[i]+=value
    return totals


def certificate():
    ctx.prec = 192
    previous=json.loads((here/"ch39-raw-moment-zero-id.json").read_bytes())
    assert previous["torus_cover_leaves"]==2399 and previous["retained_phase_radius"]=="1/20000"
    ref=previous["ordinal"]
    height=acb.zeta_zero(ref).imag
    tau=2*arb.pi()
    def theta(d):
        return (1-arb(d)/1734).acos()
    first=height*(theta(724)-theta(244))/tau
    difference=height*(theta(724)-theta(804))/tau
    difference-= (difference+arb(1)/2).floor()
    assert 0<difference<arb("1e-6")
    d_lo=-ceil_on_grid(-difference,10**20)
    d_hi=ceil_on_grid(difference,10**20)
    U, V, D = [acb(0,tau*x).exp() for x in (first,first-difference,difference)]
    grid=10**12
    rows=[]
    coefficients=[]
    second_bound=F(0)
    for a,b,c in native["coefficients"](arb(0),arb(0)).values():
        a,b,c=a*U,b*V,c*D
        coefficients.append((a,b,c))
        jac=[-2*tau*(a+b).imag,-2*tau*(c-b).imag]
        coeff=[F(int((x*grid).mid().floor().unique_fmpz()),grid) for x in jac]
        assert all(abs(x-ball(q))<arb(1)/grid for x,q in zip(jac,coeff))
        rows.append(coeff)
        second_bound=max(second_bound,ceil_on_grid(tau**2*(abs(a)+4*abs(b)+abs(c)),10**8))

    results={}
    band_lo,band_hi=F(93405,10**12),F(93423,10**12)
    for eps in (F(1,100000),F(2,100000)):
        bound=F(1,20000)
        assert eps<=F(previous["raw_search_radius"])
        for step in range(3):
            error=second_bound*bound**2+2*bound/grid
            outer=polygon(rows,eps+error,bound)
            assert outer
            bound=F((max(abs(q) for p in outer for q in p)*10**13).__ceil__(),10**13)
        error=second_bound*bound**2+2*bound/grid
        assert error<eps
        candidate=polygon(rows,eps+error,bound)
        lo,hi,band_low,band_high=local_areas(candidate,coefficients,tau,eps,second_bound,
                                            (band_lo,band_hi,d_lo,d_hi))
        assert 0<band_low<=band_high<lo<=hi and hi/lo < F(1001,1000)
        results[str(eps)]=dict(local_box_halfwidth_turns=str(bound),max_linear_error=short(error),
                               density=[short(lo),short(hi)],in_angle_band_density=[short(band_low),short(band_high)],
                               outside_angle_band_fraction=[short(1-band_high/lo),short(1-band_low/hi)])
    return dict(ordinal=ref,sites=native["sites"],angle_band_nanoturns=["93.405","93.423"],
                reference_difference_turns=difference.str(20),rounded_jacobian=[[str(q) for q in row] for row in rows],
                jacobian_entry_error="1e-12",absolute_remainder_quadratic_coefficient=str(second_bound),
                statistics=results)


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
