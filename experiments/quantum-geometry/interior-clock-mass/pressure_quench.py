"""Pressure-balanced shell curvatures and a sudden two-branch radial quench."""
from decimal import Decimal as D, localcontext
from math import cos, pi, sin, sqrt


R = D(10)
M = D("1.3875")


def branch(mu, slope):
    f = (1-2*M/R).sqrt()
    z = f-mu/R
    w = (1/(f*z)-1)/4
    prime = -2*mu*w/R
    second = 2*mu*(2*slope*(1+w)-w)/R**2
    fp = M/(R**2*f)
    fpp = -2*M/(R**3*f)-M**2/(R**4*f**3)
    assert abs(z*prime+mu*fp+mu**2/(2*R**2)) < D("1e-65")
    stiffness = z*second + 2*prime*fp - prime**2/R + 2*mu*prime/R**2 + mu*fpp - mu**2/R**3
    return mu/(f*z**2), stiffness, w


def junction(radius, mu, slope, w, proper_speed=D(0)):
    # Integrate p-p* = h(σ-σ*) before solving the full moving energy constraint.
    x = radius/R
    local_mu = mu*x**2*((slope-w)+(1+w)*x**(-2*(1+slope)))/(1+slope)
    mass = M + local_mu*(1-2*M/radius+proper_speed**2).sqrt() - local_mu**2/(2*radius)
    outer = 1-2*mass/radius
    exterior_speed = proper_speed*outer/(outer+proper_speed**2).sqrt()
    return mass, exterior_speed


def verify_branch(mu, slope):
    inertia, stiffness, w = branch(mu,slope)
    step = D("1e-12")
    base, _ = junction(R,mu,slope,w)
    up, _ = junction(R+step,mu,slope,w)
    down, _ = junction(R-step,mu,slope,w)
    moving, speed = junction(R,mu,slope,w,step)
    assert abs((up+down-2*base)/step**2-stiffness) < D("1e-23")
    assert abs(2*(moving-base)/speed**2-inertia) < D("1e-22")
    return (inertia*stiffness).sqrt()


def signals(z0, z1, angle):
    # Dimensionless Gaussian width measured in units of the initial impedance.
    ratio = z1/z0
    c,s = cos(angle),sin(angle)
    width = (c+1j*ratio*s)/(c+1j*s/ratio)
    variance = 1/width.real
    visibility = sqrt(2*sqrt(width.real)/abs(1+width))

    # Independent expansion of the initial vacuum in branch 1's even number states.
    weight = 2*sqrt(ratio)/(1+ratio)
    tanh_squared = ((ratio-1)/(ratio+1))**2
    amplitude = 0j
    for n in range(40):
        amplitude += weight*complex(cos(2*n*angle),-sin(2*n*angle))
        weight *= tanh_squared*(2*n+1)/(2*n+2)
    assert abs(abs(amplitude)-visibility) < 1e-13 and weight < 1e-25
    assert abs(variance-(c*c+(s/ratio)**2)) < 1e-13
    return variance,visibility


def main():
    h0 = D(1)/3
    mu0,mu1 = D(".5"),D(".7")
    z0 = verify_branch(mu0,h0)
    z1 = verify_branch(mu1,h0)
    i1,k_constant,_ = branch(mu1,D(0))
    _,k_at_one,_ = branch(mu1,D(1))
    matching = (z0**2/i1-k_constant)/(k_at_one-k_constant)
    matched = verify_branch(mu1,matching)
    assert abs(z0-matched) < D("1e-65")
    for mu,h in ((mu0,h0),(mu1,h0),(mu1,matching)):
        inertia,k,w = branch(mu,h)
        print(f"μ={mu}, h={h:.10f}: p/σ={w:.9f}, I={inertia:.9f}, K={k:.11f}, "
              f"ω={(k/inertia).sqrt():.9f}")
    for n in range(17):
        angle = pi*n/16
        var,visibility = signals(float(z0),float(z1),angle)
        null_var,null_vis = signals(float(z0),float(matched),angle)
        assert abs(null_var-1)+abs(null_vis-1) < 1e-13
        if n in (4,8,16):
            print(f"ω₁t/π={n/16:g}: Var/Var₀={var:.10f}, |coherence|={visibility:.10f}")
    var,minimum = signals(float(z0),float(z1),pi/2)
    assert abs(minimum-.9801258676) < 1e-10 and abs(var-.565223) < 1e-6
    rms = (1/(2*z0)).sqrt()
    print(f"Matched h₁={matching:.12f}; rms width {rms:.7f} Planck lengths")
    # L=1000 Planck lengths. Convert ±4 absolute rms to model radius coordinates.
    dr = 4*rms/1000
    for mu,h in ((mu0,h0),(mu1,h0),(mu1,matching)):
        _,k,w = branch(mu,h)
        base,_ = junction(R,mu,h,w)
        deviations = []
        for delta in (-dr,dr):
            energy,_ = junction(R+delta,mu,h,w)
            deviations.append(abs((energy-base)/(k*delta**2/2)-1))
        assert max(deviations) < D(".01")
        print(f"μ={mu}, h={h:.8f}, ±4 rms endpoint relative potential error {max(deviations):.7f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 72
        main()
