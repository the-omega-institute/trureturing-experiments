"""Replay the exact trace-distance fit from three-branch oscillator overlaps."""

from cmath import exp as cexp
from math import acos, cos, exp, factorial, fsum, pi, sin, sqrt


def residual_distance(rho, eta, phases):
    delta = [[rho[i][j] - ((eta if i == j else 0)
              + (1-eta)*cexp(1j*(phases[i]-phases[j])))/3
              for j in range(3)] for i in range(3)]
    # A traceless Hermitian 3x3 matrix has three real cubic roots. Its trace
    # distance to zero is its largest absolute eigenvalue in this dimension.
    scale = sqrt(fsum(abs(z)**2 for row in delta for z in row)/6)
    if scale < 1e-15:
        return 0.0
    a,b,c = delta[0]
    d,e,f = delta[1]
    g,h,k = delta[2]
    det = (a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)).real
    angle = acos(max(-1.0, min(1.0, det/(2*scale**3))))/3
    return max(abs(2*scale*cos(angle - 2*pi*n/3)) for n in range(3))


def replay(mean):
    alpha = [sqrt(mean)*cexp(2j*pi*j/3) for j in range(3)]
    rho = [[cexp(-mean + a*b.conjugate())/3 for b in alpha] for a in alpha]
    vis, angle = exp(-1.5*mean), sqrt(3)*mean/2
    ports = [(1+2*vis*cos(angle-2*pi*k/3))/3 for k in range(3)]
    poisson = [fsum(exp(-mean)*mean**n/factorial(n) for n in range(k,90,3))
               for k in range(3)]
    assert max(abs(p-q) for p,q in zip(ports,poisson)) < 3e-15

    purity = sum(abs(z)**2 for row in rho for z in row)
    cubic = sum(rho[i][j]*rho[j][k]*rho[k][i]
                for i in range(3) for j in range(3) for k in range(3)).real
    scalar_cubic = (1+6*vis**2+2*vis**3)/9
    assert abs(purity-(1+2*vis**2)/3) < 2e-15
    assert abs(scalar_cubic-cubic-2*vis**3*(1-cos(3*angle))/9) < 2e-15

    high, middle, low = sorted(ports, reverse=True)
    minimum = (middle-low)/2
    fit_eta = 1.5*(1-high)
    aligned = [2*pi*ports.index(high)*j/3 for j in range(3)]
    assert abs(residual_distance(rho, fit_eta, aligned) - minimum) < 2e-8
    for i in range(9):
        for j in range(9):
            for eta in (0, fit_eta, 1-vis, 1):
                assert residual_distance(rho, eta, (0,i*2*pi/9,j*2*pi/9))+2e-8 >= minimum
    print(f"mean={mean:.9f}  visibility={vis:.9f}  ports={tuple(round(p,9) for p in ports)}  "
          f"fitted eta={fit_eta:.9f}  min distance={minimum:.9f}  "
          f"matched-purity cubic gap={scalar_cubic-cubic:.9f}")


if __name__ == "__main__":
    for nbar in (0.0, 2*pi/(9*sqrt(3)), pi/(3*sqrt(3)), 1.0, 4*pi/(3*sqrt(3))):
        replay(nbar)
