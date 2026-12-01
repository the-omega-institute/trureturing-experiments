"""Enclose the optimal one-pole fits with a freely calibrated readout scale."""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_series, ctx


def bracket(function, left, right):
    """Keep opposite signs at exact binary subdivision endpoints."""
    a, b = arb(left), arb(right)
    f_a, f_b = function(a), function(b)
    assert f_a*f_b < 0
    for _ in range(125):
        m = (a+b)/2
        f_m = function(m)
        if f_m*f_a > 0:
            a, f_a = m, f_m
        else:
            assert f_m*f_b > 0
            b, f_b = m, f_m
    return a.union(b)


def certify(replay):
    ctx.prec, ctx.cap = 256, 3
    xi = run_path(str(replay/'ch39-six-of-seven-arrival-times.py'))['xi']
    s = arb_series([arb(1)/2,1],prec=3)
    v = xi(s)
    Z = v[2]/v[0]
    N = 512
    target = {}
    for j in range(1,N+1):
        v = xi(s+j)
        target[j] = v[1]/(2*j*Z*v[0])

    for n,i,j,k,lo,hi in [(7,3,6,7,269,270),(None,18,105,None,1529,1530)]:
        x,y = i*i,j*j
        def weight(c):
            if k is None:
                # Equal signed residual at i and the point at infinity.
                return target[i]*(c+x)/c
            z = k*k
            return (target[i]-target[k])*(c+x)*(c+z)/(c*(z-x))

        def residual(m,c,p):
            return (1-target[m])-p*m*m/(c+m*m)
        def alternation(c):
            p = weight(c)
            return residual(i,c,p)+residual(j,c,p)
        c = bracket(alternation,lo,hi)
        p = weight(c)
        e = residual(i,c,p)
        assert 0 < p < 1 and e > 0
        assert (residual(j, c, p) + e).contains(0)
        if k is not None:
            assert (residual(k, c, p) - e).contains(0)
            assert arb(".0000137211936786945") < e < arb(".0000137211936786947")
        else:
            assert arb(".09146124714286499") < e < arb(".09146124714286500")
        assert all(abs(residual(h,c,p)) < e for h in range(1, (n or N)+1)
                   if h not in (i,j,k))
        if n is None:
            assert N*N*target[N] > p*c
            assert target[N] < 2*(1-p)
            assert (1-p).overlaps(e)
        scale = acb.zeta_zero(1).imag/c.sqrt()
        print('active', i,j,k, 'p',p.str(19),'c',c.str(19),'scale',scale.str(19),'error',e.str(19),flush=True)

if __name__=='__main__':
    certify(Path(__file__).resolve().parent)
