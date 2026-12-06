# Source compatibility for a periodic linearized spin-two stencil

A centered comparison stencil for the linearized Einstein tensor gives an exact finite test for stress sources. For non-null discrete momentum, every conserved symmetric source is in its image. At nonzero null momentum, only sources with zero transverse trace-free part are in the image. At zero discrete momentum the source must vanish. [Research issue #1272](https://github.com/the-omega-institute/trureturing-experiments/issues/1272) · [Continuum linearized equations](https://arxiv.org/abs/gr-qc/9712019)

## Model and momentum symbol

Take a periodic four-dimensional grid with unit steps and the supplied flat reference form \(\eta=\operatorname{diag}(-1,1,1,1)\). Centered differences \(D_\mu=(S_\mu-S_\mu^{-1})/2\), with \(S_\mu\) the forward shift, commute and are skew adjoint. Substitute \(D_\mu\) into the flat linearized Einstein tensor on the trace-reversed perturbation \(H_{\mu\nu}=h_{\mu\nu}-\eta_{\mu\nu}\operatorname{tr}_\eta h/2\). Use twice the Einstein tensor as the operator and absorb any overall coupling into the supplied source \(T\).

On a Fourier mode of lattice angle \(\theta_\mu\), the derivative symbol is \(i p_\mu\) with \(p_\mu=\sin\theta_\mu\). Set \(k=p^\sharp\), \(s=p(k)\), \(w=Hk\). The source equation on that mode is \(\mathcal E_p(H)=T\), with
\[
\mathcal E_p(H)=sH-p\otimes w-w\otimes p+\eta\,w(k).
\]
Contraction with \(k\) vanishes. Under a linearized coordinate change of covector amplitude \(\xi\), the trace-reversed change is \(p\otimes\xi+\xi\otimes p-\eta\,\xi(k)\), up to a common \(i\). Its contraction is \(s\xi\) and the symbol sends it to zero. These identities verify the discrete conservation law and gauge symmetry for this stipulated stencil.

## Image and polarization

For \(s\neq0\), a symmetric source with \(Tk=0\) has a preimage \(H=T/s\). For every nonzero \(p\), contraction \(H\mapsto Hk\) on symmetric tensors is onto the four covector coordinates. For any \(w\), choose \(q\) with \(q(k)=1\). The symmetric tensor
\[
H=w\otimes q+q\otimes w-w(k)q\otimes q
\]
has contraction \(w\). Thus the conserved source space has dimension six.

For nonzero \(p\) and \(s=0\), choose a positive orthonormal screen complementary to the null line within \(k^\perp\). The restriction of \(\mathcal E_p(H)\) to that screen is \(w(k)\) times the identity. Consequently its two transverse trace-free coordinates vanish. This restriction on a conserved tensor is intrinsic to \(k^\perp/\mathbb Rk\), since changing a screen representative by a multiple of \(k\) preserves the pairings. The map \(w\mapsto-p\otimes w-w\otimes p+\eta w(k)\) is injective. If it vanishes, the screen restriction gives \(w(k)=0\). Evaluating \(p\otimes w+w\otimes p=0\) on any vector where \(p\) is one first gives zero for \(w\) on that vector, and then on every vector. The image therefore has dimension four. The transverse trace-free map on the conserved space has rank two, since arbitrary trace-free tensors supported on the screen are conserved. Its kernel has dimension four and equals the symbol image. At \(p=0\) every term vanishes.

The classification applies to the algebraic equation over all periodic spacetime cells. An initial-value problem can instead allow time dependence beyond a single periodic Fourier mode. The comparison grid, difference stencil, operator and stress are supplied here.

## Exact four-period replay

Use period four in each direction. The mode \(\cos(\pi(x^0+x^1)/2)\) has real rational values and discrete null covector \(p=(1,1,0,0)\). Multiply it by the spatial stress with entries \(T_{22}=1\), \(T_{33}=-1\), all others zero. This gives a conserved real source whose transverse trace-free screen component violates the image criterion. Taking instead \(H_{00}=1\) as the only nonzero perturbation amplitude produces a nonzero compatible source at the same momentum. The replay applies the real centered differences cell by cell and checks both conservation identities.

A checkerboard source proportional to \((-1)^{x^0}\) has a zero discrete covector and is conserved even with nonzero amplitude and zero cell average. It is outside the image. The replay also computes the exact symbol ranks at all possible centered momenta on this grid.

~~~sh
python3 experiments/quantum-geometry/periodic-spin2-source/ch39-periodic-spin2-source.py
~~~
