"""Sharp event rate for a common Brownian/Poisson phase on eight clock levels."""
from fractions import Fraction as Q
from math import acos, cos, exp, pi


def cubic(x):
    return 7*x**3+12*x**2-6*x-8


def bracketed_root(left, right):
    left, right = Q(left), Q(right)
    assert cubic(left)*cubic(right) < 0
    for _ in range(60):
        mid = (left+right)/2
        if cubic(left)*cubic(mid) < 0:
            right = mid
        else:
            left = mid
    return float((left+right)/2)


def multiply_by_x(poly):
    # Reduce x³ = (-12x²+6x+8)/7 in the root algebra of the jump support.
    a,b,c = poly
    return (8*c/7, a+6*c/7, b-12*c/7)


def main():
    diffusion, total = Q(1,84), Q(65,84)
    moments = (total, -Q(36,84), Q(100,84))  # Integrals of 1,x,x² with x=2cos θ.
    previous = (Q(1),Q(0),Q(0))
    current = (Q(0),Q(1,2),Q(0))
    for k in range(1,8):
        cosine_moment = sum(a*b for a,b in zip(current,moments))
        assert k*k*diffusion + total-cosine_moment == 1
        previous,current = current,tuple(a-b for a,b in zip(multiply_by_x(current),previous))

    roots = [bracketed_root(*bounds) for bounds in
             ((".85",".86"),("-.73","-.72"),("-1.85","-1.84"))]
    angles = [acos(x/2) for x in roots]
    weights = []
    for i,x in enumerate(roots):
        y,z = [root for j,root in enumerate(roots) if i != j]
        weight = (float(moments[2])-(y+z)*float(moments[1])+y*z*float(total))/((x-y)*(x-z))
        assert weight > 0
        weights.append(weight)
        print(f"Jump pair ±{angles[i]:.12f} rad, combined rate {weight:.12f} λ")
    assert abs(sum(weights)-float(total)) < 1e-14

    for k in range(1,8):
        gaussian_jumps = k*k*float(diffusion)+sum(w*(1-cos(k*t)) for t,w in zip(angles,weights))
        monotone_jumps = sum((1-cos(2*pi*k*j/8))/8 for j in range(1,8))
        for rate in (gaussian_jumps,monotone_jumps):
            for time in (.125,1,3):
                assert abs(exp(-rate*time)-exp(-time)) < 1e-14
    print("All seven rates equal λ; verified at λt = 0.125, 1, 3.")
    print(f"Minimum rates: diffusion allowed {total} λ, pure jumps {Q(7,8)} λ.")


if __name__ == "__main__":
    main()
