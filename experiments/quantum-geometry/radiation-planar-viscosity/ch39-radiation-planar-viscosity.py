"""Periodic monotone Godunov trace for curved planar standing-wave data."""

from math import cos, exp, pi, sin, sqrt


def constitutive(k):
    z = k*(2+k)+k/(1+k)
    energy = 9+12*k+3*k*(2+k)/(1+k)**2
    return z, energy


def energy_from_slope(a, slope):
    z = a*slope*slope
    lower, upper = 0.0, max(1.0, sqrt(z))
    for _ in range(52):
        mid = (lower+upper)/2
        if constitutive(mid)[0] < z:
            lower = mid
        else:
            upper = mid
    return constitutive((lower+upper)/2)[1]


def solve(x, shape, momentum, cells):
    h = 2*pi/cells
    v, r, a = [], [], []
    for j in range(cells):
        c, s = cos(j*h), sin(j*h)
        u = shape*c
        p = momentum*c
        curvature = x*exp(-2*u)*(-2*u-3.5*shape*shape*s*s)
        v.append(p*p-1.5*curvature)
        # J=∫₀^θ p u′=−A B sin²θ/2.
        r.append(p+0.75*shape*momentum*s*s)
        a.append(x*exp(-2*u)/36)
    assert min(9+item for item in v) > 0
    barrier = [ri-sqrt(9+vi) for ri, vi in zip(r,v)]
    values = barrier.copy()

    remaining = 0.0
    for sweep in range(1, 2*cells+1):
        remaining = 0.0
        for indices in (range(cells), range(cells-1,-1,-1)):
            for j in indices:
                neighbor = min(values[(j-1)%cells],values[(j+1)%cells])
                if neighbor >= barrier[j]:
                    updated = barrier[j]
                else:
                    def evaluation(k):
                        z, energy = constitutive(k)
                        value = r[j]-sqrt(v[j]+energy)
                        return value-neighbor-h*sqrt(z/a[j]), value
                    low, high = 0.0, 1.0
                    while evaluation(high)[0] > 0:
                        high *= 2
                    for _ in range(50):
                        middle = (low+high)/2
                        if evaluation(middle)[0] > 0:
                            low = middle
                        else:
                            high = middle
                    updated = evaluation((low+high)/2)[1]
                remaining = max(remaining, abs(updated-values[j]))
                values[j] = updated
        if remaining < 2e-13:
            break
    else:
        raise RuntimeError("monotone sweeps did not settle on this grid")
    max_residual = 0.0
    y = [ri-wi for ri,wi in zip(r,values)]
    for j in range(cells):
        slope = max(0.0,(values[j]-values[(j-1)%cells])/h,
                    (values[j]-values[(j+1)%cells])/h)
        max_residual = max(max_residual,
                           abs(energy_from_slope(a[j],slope)+v[j]-y[j]**2))
        assert values[j] <= barrier[j]+1e-12
        assert abs(values[j]-values[-j%cells]) < 1e-9
    return values, y, min(9+item for item in v), max_residual, sweep


def main():
    for x, shape, momentum in ((1.0,0.1,0.5),(3.0,0.08,0.75),(2.0,-0.12,0.55)):
        print(f"X={x}, A={shape}, B={momentum}")
        previous = None
        for cells in (128,256,512,1024):
            values, y, lower, residual, sweeps = solve(x,shape,momentum,cells)
            difference = (max(abs(a-b) for a,b in zip(values[::2],previous))
                          if previous is not None else float("nan"))
            assert residual < 1e-8
            print(f"  N={cells:4d} lower={lower:.8f} mean y={sum(y)/cells:.8f} "
                  f"residual={residual:.3g} shared-grid diff={difference:.5g} sweeps={sweeps}")
            previous = values


if __name__ == "__main__":
    main()
