"""Monotone periodic Godunov trace for the exact marked radiation equation."""

from math import cos, pi, sqrt


def constitutive(k):
    # lambda=(1-u)^(-1/3)=1+k. Stable formulas at zero momentum.
    z = k * (2 + k) + k / (1 + k)
    energy = 9 + 12*k + 3*k*(2 + k)/(1 + k)**2
    return z, energy


def solve(x, delta, cells):
    """Return the half-cycle starting at theta=pi, with explicit symmetry."""
    step = pi/cells
    values = [-delta-sqrt(9+delta*delta)]
    max_residual = 0.0
    for index in range(1, cells+1):
        c = delta*cos(pi-index*step)
        old = values[-1]

        def evaluated(k):
            z, energy = constitutive(k)
            slope = 6*sqrt(z/x)
            value = c-sqrt(c*c+energy)
            return old+step*slope-value, value, energy, slope

        lower, upper = 0.0, 1.0
        while evaluated(upper)[0] < 0:
            upper *= 2
        for _ in range(58):
            mid = (lower+upper)/2
            if evaluated(mid)[0] < 0:
                lower = mid
            else:
                upper = mid
        _, value, energy, slope = evaluated((lower+upper)/2)
        assert old <= value+2e-12
        assert value <= c-sqrt(c*c+9)+2e-12
        equation_residual = abs(value-old-step*slope)/step
        max_residual = max(max_residual, equation_residual)
        values.append(value)
    gap = (delta-sqrt(9+delta*delta))-values[-1]
    end_slope = (values[-1]-values[-2])/step
    return values, max_residual, gap, end_slope


def main():
    for x, delta in ((1.0, 0.5), (4.5, sqrt(3)), (10.0, sqrt(3))):
        print(f"X={x:g}, delta={delta:.9f}")
        previous = None
        for cells in (128, 256, 512, 1024, 2048, 4096):
            values, residual, gap, end_slope = solve(x, delta, cells)
            change = (max(abs(a-b) for a, b in zip(values[::2], previous))
                      if previous is not None else float("nan"))
            assert residual < 1e-10
            print(f"  cells={cells:4d}: gap={gap:.9g}, end slope={end_slope:.9g}, "
                  f"refinement={change:.4g}, step residual={residual:.3g}")
            previous = values
        if x == 10:
            assert gap > 0.01 and end_slope > 0.1


if __name__ == "__main__":
    main()
