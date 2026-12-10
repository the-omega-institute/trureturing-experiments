"""Finite vertical factorization and moving-record spectral profile fixtures."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


def segment(a, d, source, target):
    size = len(a)
    span = target-source

    def rhs(t, state):
        matrix = a+(source+t*span)*d
        return (-1j*span*matrix@state.reshape(size,size)).ravel()

    result = solve_ivp(rhs,(0,1),np.eye(size,dtype=complex).ravel(),
                       rtol=2e-11,atol=2e-13)
    assert result.success
    return result.y[:,-1].reshape(size,size)


def vertical_fixture():
    start, end = .1, .23
    lam = .8
    for size in (8,14,20):
        w = np.arange(1,size+1,dtype=float)
        a = np.diag(.22*w**2).astype(complex)
        for i in range(size-1):
            a[i,i+1] = (.09+.07j)*w[i]**2
            a[i+1,i] = a[i,i+1].conjugate()
        d = np.diag(.6*w**2)
        delta = lam/size**2
        u = segment(a,d,start,end)
        source = segment(a,d,start,start-1j*delta)
        terminal = segment(a,d,end,end-1j*delta)
        shifted = segment(a,d,start-1j*delta,end-1j*delta)
        factor_error = np.linalg.norm(shifted-terminal@u@np.linalg.inv(source),2)
        assert factor_error < 3e-9
        assert np.linalg.norm(shifted,2) <= 1+1e-9
        frozen = expm(-delta*(a+end*d))
        frozen_error = np.linalg.norm(terminal-frozen,2)
        bound = delta**2*np.linalg.norm(d,2)*np.exp(
            delta*(2*np.linalg.norm(a+end*d,2)+delta*np.linalg.norm(d,2)))
        assert frozen_error < bound+1e-10
        print("vertical size",size,"factorization error",factor_error,
              "frozen error",frozen_error,"bound",bound)


def record_fixture():
    rng = np.random.default_rng(393)
    dim = 3
    q = np.array([.23,.52,.81])
    bulk = np.diag(np.sqrt(q))
    outgoing = np.diag(np.sqrt(1-q))
    record_rotation, _ = np.linalg.qr(rng.normal(size=(dim,dim))+
                                      1j*rng.normal(size=(dim,dim)))
    energies = np.array([0.,.35,1.1])
    inputs = rng.normal(size=(dim,4))+1j*rng.normal(size=(dim,4))
    for size in (12,24,48):
        embed = np.eye(size,dtype=complex)[:,:dim]
        j = np.eye(size,dtype=complex)[:,-dim:]@record_rotation
        unitary = np.eye(size,dtype=complex)
        unitary -= embed@embed.conj().T+j@j.conj().T
        unitary += (embed@bulk@embed.conj().T+j@outgoing@embed.conj().T
                    -embed@outgoing@j.conj().T+j@bulk@j.conj().T)
        assert np.linalg.norm(unitary.conj().T@unitary-np.eye(size),2)<1e-12
        h = np.zeros((size,size))
        h[dim,dim] = -.4  # an unused negative spectral direction
        h[-dim:,-dim:] = np.diag(energies)
        defects = j@outgoing@inputs
        residual = unitary@embed@inputs-embed@bulk@inputs
        assert np.linalg.norm(residual-defects)<1e-12
        previous = np.full(inputs.shape[1],np.inf)
        for lam in (0.,.2,1.,4.,20.):
            f = expm(-lam*h)
            shifted = f@unitary@embed@inputs
            norm2 = np.sum(abs(shifted)**2,axis=0)
            record_povm_laplace = j.conj().T@(f@f)@j
            record = outgoing@inputs
            bulk_norm = np.sum(abs(bulk@inputs)**2,axis=0)
            record_norm = np.sum(abs(record)**2,axis=0)
            profile = bulk_norm+np.sum(record.conj()*(record_povm_laplace@record),axis=0).real
            assert np.max(abs(profile-norm2))<1e-11
            assert np.all(norm2<=previous+1e-11)
            assert np.all(norm2>=bulk_norm+np.exp(-2*lam*energies.max())*record_norm-1e-11)
            previous = norm2
        print("moving record dimension",size,"norm window verified",
              "zero energy weights",np.round(abs((record_rotation@outgoing@inputs)[0])**2,6))


if __name__ == "__main__":
    vertical_fixture()
    record_fixture()
