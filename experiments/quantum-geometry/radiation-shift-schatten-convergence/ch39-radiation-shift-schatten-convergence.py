"""Test the shifted radiation observable identity and uniform weighted form bounds."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polymul, polypow, polyroots
from scipy.linalg import eigvalsh, svdvals

FROZEN_SHA = "7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975"
DRIFT_SHA = "7a71f87d1ea22320973cd2bc44a96c5b74ac0fe870f762c19265826f39bb0ed8"
COMPACT_SHA = "527dadaf594223c41b5a410a46bc98c7e415aad1d7d0303157e6a439e17d1a01"
SHIFT_SHA = "dd76ac23b2e9e537e266bcad35995d6e2e69935ccbf5f37c626b40b24040548e"


def analytic_generator(z, parity, size, frozen, drift, shift):
    """Same reparameterized quartic coefficients as the common-shift fixture."""
    c, tc, scalar = shift["C"], shift["TC"], shift["SCALAR"]
    omega, rows = frozen["OMEGA"], frozen["ROWS"]
    t = tc+np.log1p(c*z)/c
    b = 1/(omega*t)
    a = np.array([-2*b-1j, -2*b+1j])/np.sqrt(2)
    w = 3*np.array([b+1j, b-1j])/np.sqrt(2)
    x = t*t
    raw = rows@np.array([1, x, x*x, x*x*x])
    coefficients = sum(raw[l]*polymul(polypow(a, 4-l), polypow(w, l))
                       for l in range(5))
    cutoff = 2*(size-1)+parity
    full = drift["matrix"](coefficients, cutoff, 1, omega)
    return full[parity::2, parity::2]/(1+c*z)+scalar*z*np.eye(size)


def physical_primitive(physical_t, frozen, compact):
    normal = frozen["wick_coefficients"](physical_t)
    alpha = 4*normal[::-1]
    roots = [np.angle(z) for z in polyroots(normal[::-1])
             if abs(abs(z)-1)<1e-7]
    assert len(roots)==2
    pprime = compact["derivative"](alpha)
    outgoing = max(roots,key=lambda t:compact["evaluate"](pprime,t).real)
    incoming = min(roots,key=lambda t:compact["evaluate"](pprime,t).real)
    _, f, _, _ = compact["weight_and_primitive"](alpha,outgoing,incoming)
    return f


def operator_norm(matrix):
    return svdvals(matrix)[0]


def finite_observable(f, size, radius, compact):
    k = np.arange(size)
    # This bounded profile parameter tests the form bound, which holds for any
    # fixed bounded lambda. The positivity estimate selects its smaller value.
    radial = 1+0.125*compact["radial"](k/radius)[0]
    shifts = k[None,:]-k[:,None]
    toeplitz = f[len(f)//2+shifts]
    assert np.max(abs(toeplitz-toeplitz.conj().T)) < 1e-12
    result = (radial[:,None]+radial[None,:])*toeplitz/2
    return result


def check_case(physical_t, parity, size, frozen, drift, compact, shift, f):
    z = np.expm1(shift["C"]*(physical_t-shift["TC"]))/shift["C"]
    weights = 1+2*np.arange(size)+parity
    scale_down = lambda matrix: matrix/weights[:,None]/weights[None,:]
    actual = analytic_generator(z,parity,size,frozen,drift,shift)
    assert np.allclose(actual,actual.conj().T,atol=1e-9)
    # Use the Hermitian part to suppress the coefficient roundoff at the real point.
    actual = (actual+actual.conj().T)/2
    max_m = 0.
    delta_values = (1e-6, 1e-7, 1e-8)
    max_real_error = np.zeros(len(delta_values))
    max_imag_error = np.zeros(len(delta_values))
    generator_parts = []
    rng = np.random.default_rng(1234+parity)
    u = rng.normal(size=size)+1j*rng.normal(size=size)
    u /= np.linalg.norm(u)
    for delta in delta_values:
        generator = analytic_generator(z-1j*delta,parity,size,frozen,drift,shift)
        upper = analytic_generator(z+1j*delta,parity,size,frozen,drift,shift)
        assert np.allclose(generator.conj().T,upper,atol=1e-9)
        real = (generator+generator.conj().T)/2
        imag = (generator-generator.conj().T)/(2j)
        imag_normal = scale_down(imag)/delta
        real_error = scale_down(real-actual)/delta**2
        normalized_loss_min = eigvalsh(-imag_normal,subset_by_index=[0,0])[0]
        assert normalized_loss_min>0
        generator_parts.append((generator,real,imag,operator_norm(real_error),
                                operator_norm(imag_normal),normalized_loss_min))
    for radius in (8,32,128):
        observable = finite_observable(f,size,radius,compact)
        normalized_m = weights[:,None]*observable/weights[None,:]
        m_norm = operator_norm(normalized_m)
        max_m=max(max_m,m_norm)
        # Frobenius product-rule check with independently formed real and
        # imaginary generator parts, and exact weighted form operator norms.
        for index, (delta, parts) in enumerate(zip(delta_values,generator_parts)):
            generator,real,imag,real_norm,imag_norm,_=parts
            real_difference=real-actual
            real_comm=1j*(real_difference@observable-observable@real_difference)
            imag_anti=imag@observable+observable@imag
            real_error=operator_norm(scale_down(real_comm))/delta**2
            imag_error=operator_norm(scale_down(imag_anti))/delta
            max_real_error[index]=max(max_real_error[index],real_error)
            max_imag_error[index]=max(max_imag_error[index],imag_error)
            assert real_error <= 2*real_norm*m_norm*(1+1e-8)
            assert imag_error <= 2*imag_norm*m_norm*(1+1e-8)
            u_dot=-1j*generator@u
            direct=np.vdot(u_dot,observable@u)+np.vdot(u,observable@u_dot)
            rhs=np.vdot(u,1j*(real@observable-observable@real)@u+imag_anti@u)
            assert np.allclose(direct,rhs,atol=1e-10,rtol=1e-8)
    # The scaled Taylor discrepancies stabilize as the common shift decreases.
    assert max_real_error.max() < 2*max_real_error.min()
    assert max_imag_error.max() < 1.01*max_imag_error.min()
    print(f"t={physical_t:.5f}, parity={parity}, size={size}: "
          f"weighted M <= {max_m:.5g}; "
          f"scaled real error {max_real_error}; "
          f"scaled imaginary error {max_imag_error}; "
          f"loss min {min(x[-1] for x in generator_parts):.7g}")


def main():
    sibling=Path(__file__).resolve().parent.parent
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--frozen",type=Path,default=sibling/
        "radiation-frozen-resolvent-average/ch39-radiation-frozen-resolvent-average.py")
    parser.add_argument("--drift",type=Path,default=sibling/
        "radiation-energy-drift/ch39-radiation-energy-drift.py")
    parser.add_argument("--compact",type=Path,default=sibling/
        "radiation-compact-outgoing-evolution/ch39-radiation-compact-outgoing-evolution.py")
    parser.add_argument("--shift",type=Path,default=sibling/
        "radiation-complex-shift-uniqueness/ch39-radiation-complex-shift-uniqueness.py")
    args=parser.parse_args()
    sources=[]
    for path,digest in ((args.frozen,FROZEN_SHA),(args.drift,DRIFT_SHA),
                        (args.compact,COMPACT_SHA),(args.shift,SHIFT_SHA)):
        assert sha256(path.read_bytes()).hexdigest()==digest
        sources.append(run_path(str(path)))
    frozen,drift,compact,shift=sources
    for physical_t in (0.3317,0.3320):
        f=physical_primitive(physical_t,frozen,compact)
        for parity in (0,1):
            for size in (64,128):
                check_case(physical_t,parity,size,frozen,drift,compact,shift,f)
    print("shifted radiation form-multiplier and observable-derivative checks passed")


if __name__=="__main__":
    main()
