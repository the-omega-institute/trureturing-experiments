"""Strong compactness at fixed local clock energy and proper linewidths."""

from decimal import Decimal as D, localcontext

from shell_transfer_overlap import junction, mixed, response, transfer


def gap_limits(y):
    w = max(1 - D(24)*y/25, D(1)/5)
    x = max(D(1)/5, max(D(0), 1-D(4)/(5*y)).sqrt())
    return 1/w, 1/(x*w), x


def two_shells(y, eps):
    _, _, floor = gap_limits(y)
    x = floor + (1-floor)*eps
    a = (1-y+y*x*x).sqrt()
    outside = a - eps*(a - 1/(5*a))/2
    return (D(1), 1/y), (1-x, (a-outside)/y)


def replay(y, eps):
    radii, masses = two_shells(y, eps)
    layers = junction(masses, radii)
    rates, weights = response(masses, radii)
    x, a, b = layers[0][2], layers[1][1], layers[1][2]
    inner = rates[0]
    assert rates[0] < rates[1] and x > D(1)/5 and a*b > D(1)/5
    kernel = 1/radii[0] - 1/radii[1]
    exact_e = inner**2 * weights[0] / kernel
    exact_l = inner * weights[0] / kernel
    assert abs(exact_e - b/a**3) < D('1e-75')
    assert abs(exact_l - 1/(x*a*a)) < D('1e-75')
    cap_e, cap_l, _ = gap_limits(y)
    assert exact_e < cap_e and exact_l < cap_l

    # Each logical bit moves a unit of local energy at shell 1; shell 2 is compensated.
    direction = [inner*v for v in transfer(rates, 0, 1)]
    h = eps**4 * D('1e-7')
    four = []
    for left, right in ((0,0), (1,0), (0,1), (1,1)):
        loaded = [m+h*(left+right)*v for m,v in zip(masses, direction)]
        four.append(junction(loaded, radii)[-1][0])
    measured = -mixed(four)/(kernel*h*h)
    assert abs(measured-exact_e) < 100*h
    assert abs(measured/inner-exact_l) < 1000*h
    return exact_e, exact_l, abs(measured-exact_e)


def marginal_slope(f):
    return (1-f)*(1+2*f+3*f*f)/(4*f*f*(1+3*f))


def main():
    with localcontext() as ctx:
        ctx.prec = 100
        for y in (D(1)/2, D(5)/6, D(9)/10):
            cap_e, cap_l, _ = gap_limits(y)
            prev_e = prev_l = 0
            for eps in map(D, ('0.01','0.0001','0.000001')):
                e, l, err = replay(y, eps)
                assert prev_e < e and prev_l < l
                prev_e, prev_l = e, l
            print(f"R2/R1={1/y:.6f}: energy {e:.8f} -> {cap_e:.8f},"
                  f" linewidth {l:.8f} -> {cap_l:.8f}, four-level error {err:.2E}")
        assert marginal_slope(D('.2')) == D('4.75')
        lo, hi = D('.2'), D(1)
        for _ in range(100):
            mid = (lo+hi)/2
            if marginal_slope(mid) > 1:
                lo = mid
            else:
                hi = mid
        print(f"causal radial stability of the flat-core shell requires F+ > {mid:.11f}")


if __name__ == "__main__":
    main()
