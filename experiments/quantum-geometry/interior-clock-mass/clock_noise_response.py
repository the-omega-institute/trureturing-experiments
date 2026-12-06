"""Equally spaced visibility and conditional-phase tests for passive harmonic modes."""
from cmath import exp as phase
from math import cos, exp, log, pi, sin, sqrt, tan


def holds(modes, size, direct):
    loss, angle = [], []
    for k in range(size+1):
        loss.append(sum(a*(2*n+1)*(1-cos(k*w))/2 for w,a,n in modes))
        angle.append(direct*k+sum(a*(k*w-sin(k*w)) for w,a,n in modes))
    return loss, angle


def moments(loss, angle):
    seq = [2*(loss[1]-loss[0])]
    for k in range(1,len(loss)-1):
        real = loss[k+1]-2*loss[k]+loss[k-1]
        imag = (angle[k+1]-2*angle[k]+angle[k-1])/2
        seq.append(real+1j*imag)
    return seq


def eigenmode_score(seq, w):
    n = len(seq)
    return seq[0]+2*sum((1-k/n)*(seq[k]*phase(-1j*w*k)).real for k in range(1,n))


def extremal_modes(n, ell, curvature):
    modes = []
    for j in range(n):
        w = (2*j+1)*pi/n
        eig = 2*ell+curvature/(2*tan(w/2))
        weight = eig/(n*(1-cos(w)))
        assert weight >= -1e-12
        modes.append((w,max(0,weight),0))
    return modes


def main():
    ell = -log(3/8)
    for n in range(2,19):
        boundary = 4*ell*tan(pi/(2*n))
        for d in (-boundary,-0.41*boundary,0,boundary):
            modes = extremal_modes(n,ell,d)
            loss, angle = holds(modes,n,-0.237)
            seq = moments(loss,angle)
            assert max(abs(v-j*ell) for j,v in enumerate(loss)) < 2e-12
            assert max(abs(v-1j*d/2) for v in seq[1:]) < 3e-12
            for w,_,_ in modes:
                eig = 2*ell+d/(2*tan(w/2))
                assert abs(eigenmode_score(seq,w)-eig) < 3e-12
    modes = [(0.29,2.1,0.3),(1.04,0.7,2.5),(4.6,0.6,0)]
    seq = moments(*holds(modes,9,0.43))
    for k,entry in enumerate(seq):
        spectral = sum(a*(1-cos(w))*((n+1)*phase(1j*k*w)+n*phase(-1j*k*w))
                       for w,a,n in modes)
        assert abs(spectral-entry) < 1e-13

    n, d = 7, 1.0
    seq = [2*ell]+[1j*d/2]*(n-1)
    eigenvalue = eigenmode_score(seq,(2*n-1)*pi/n)
    log_error = phase_error = 0.005
    perturbation = 2*log_error+(n-1)*(4*log_error+2*phase_error)
    assert eigenvalue+perturbation < 0
    assert 2*pi-d-4*phase_error > 4*(ell+log_error)
    first, last = 6, 7
    print("68 vacuum spectra, including both sharp signs at N=2..18; thermal moment check passed")
    for size in (first,last):
        print(f"N={size}: largest constant second phase difference {4*ell*tan(pi/(2*size)):.9f} rad")
    print(f"N=7 at one radian: eigenvalue {eigenvalue:.9f}, simultaneous error bound {perturbation:.6f}")
    print(f"last normalized visibility {exp(-7*ell):.9f}")


if __name__ == "__main__":
    main()
