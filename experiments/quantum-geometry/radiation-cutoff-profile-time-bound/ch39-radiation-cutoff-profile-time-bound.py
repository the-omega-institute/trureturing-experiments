"""Replay finite energy drift and chronological record moment bounds."""
import numpy as np
from scipy.integrate import solve_ivp


def energy_fixture():
    rng = np.random.default_rng(432)
    n = 12
    w = np.arange(1, n+1)/n
    a = np.diag(.3*w**2).astype(complex)
    for j in range(n-1):
        a[j,j+1] = (.07+.09j)*w[j]**2
        a[j+1,j] = a[j,j+1].conjugate()
    d = np.diag(.8*w**2)
    c0 = .7
    c = .8
    c1 = .8
    weights = np.diag(w**2)
    assert np.linalg.eigvalsh(c0*weights-a).min()>0
    assert np.linalg.eigvalsh(c0*weights+a).min()>0

    def propagate(start,end,v):
        def rhs(t,state):
            vector = state[:n]
            integral = np.vdot(vector,d@vector).real
            return np.r_[(-1j*n**2*(a+t*d))@vector,integral]
        sol = solve_ivp(rhs,(start,end),np.r_[v,0j],rtol=3e-11,atol=3e-13)
        assert sol.success
        return sol.y[:n,-1],sol.y[-1,-1].real

    def energy(t,v):
        return np.vdot(v,(a+t*d)@v).real

    initial = rng.normal(size=n)+1j*rng.normal(size=n)
    initial /= np.linalg.norm(initial)
    t0,t1,t2 = -.1,0.,.15
    v1,drift1 = propagate(t0,t1,initial)
    e0,e1 = energy(t0,initial),energy(t1,v1)
    assert abs(e1-e0-drift1)<1e-9
    jump = np.zeros(n,complex); jump[0]=.3+.1j
    v1p = v1+jump
    jump_energy = 2*np.vdot(jump,(a+t1*d)@v1).real+energy(t1,jump)
    assert abs(energy(t1,v1p)-e1-jump_energy)<1e-12
    v2,drift2 = propagate(t1,t2,v1p)
    e2 = energy(t2,v2)
    assert abs(e2-e0-drift1-jump_energy-drift2)<1e-9
    assert e2>=np.exp((c/c0)*(t2-t1))*energy(t1,v1p)-1e-9
    assert e2-energy(t1,v1p)<=c1*(t2-t1)*np.linalg.norm(v1p)**2+1e-9
    print("noncommuting energy drift",drift1,drift2,"jump",jump_energy)


def record_fixture():
    rng = np.random.default_rng(108)
    for k in (10,100,1000):
        ages = (np.arange(k)+.5)/k
        energy = .4*ages
        # Each time bin has two outgoing channels and a positive scalar measure
        # supported at 0 and twice its first moment.
        vector = rng.normal(size=(k,2))+1j*rng.normal(size=(k,2))
        vector /= np.linalg.norm(vector)
        mass = np.sum(abs(vector)**2,axis=1)
        assert np.dot(mass,energy)<=.4*np.dot(mass,ages)+1e-12
        late = ages < min(1.,2/k)
        eps = ages[late].max()
        for lam in (.1,1.,10.):
            laplace = .5*(1+np.exp(-4*lam*energy))
            assert np.min(laplace[late])>=np.exp(-2*lam*.4*eps)-1e-14
        eta = .1
        tail = .5*(2*energy>=eta)
        assert np.all(tail[late]<=.4*eps/eta+1e-14)
        print("record time bins",k,"youngest energy",energy.min(),
              "late Laplace minimum at lambda=10",laplace[late].min())


if __name__ == "__main__":
    energy_fixture()
    record_fixture()
