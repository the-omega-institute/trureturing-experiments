# An acceleration mediator with a scalar stability threshold

The fixed-band obstruction for the curl-derivative bath uses the factor \(K^2\) in its inverse cut. We examine a different covariant coupling that yields a transverse inverse contribution at rest. In the flat Einstein–æther fixture, the metric lapse then imposes an additional stability condition on the longitudinal mediator. [Fixed-band obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1675) · [Research issue #1676](https://github.com/the-omega-institute/trureturing-experiments/issues/1676)

## The transverse action

Use the direct Einstein–æther theory with \(c_{13}=0\), \(0<c_{14}<2\), and \(c_2>0\), metric signature \((-+++)\), \(M_P^2/2>0\) as gravitational action prefactor, flat metric and constant æther \(u^\mu\). Introduce a polar covector \(X_\mu\) orthogonal to \(u^\mu\), with zero background value. Give it the covariant canonical kinetic terms built from its projected time and spatial derivatives, with mass \(M>0\) and speed \(0<c_X\le1\). Add
\[
S_{\rm acc}=\int \sqrt{-g}\,\beta M_P\sqrt{c_{14}}\,
X^\mu u^\nu\nabla_\nu u_\mu\,d^4x ,
\]
with real \(\beta\). The vanishing background \(X\) and æther acceleration make the coupling quadratic at the specified vacuum. At first order \(X_0=0\).

In the transverse sector the acceleration is \(\dot a_i\), where \(a_i=\delta u_i\) is the æther covector perturbation, including its metric shift component. At \(c_{13}=0\) the transverse shift has its separate Einstein square, and the acceleration coupling is independent of the shift at fixed \(a\). For the canonical amplitude \(A=M_P\sqrt{c_{14}}\,a\), the new quadratic term is \(\beta X_T\cdot\dot A\). The transverse Hamiltonian has kinetic squares \(\tfrac12(|P_A-\beta X_T|^2+|P_{X_T}|^2)\), with the positive mass and gradient squares of the two vectors. Denote the bare transverse æther speed by \(c_A\), where \(c_A^2=c_1/c_{14}\). The scalar inverse for a transverse polarization after eliminating the mediator is
\[
S_T(z,K)=c_A^2K^2-z^2-\frac{\beta^2 z^2}{M^2+c_X^2K^2-z^2}.
\]
At \(K=0\), put \(w=z^2\). The inverse cut \(-2\operatorname{Im}S_T\) is \(2\pi\beta^2M^2\delta(w-M^2)\). The canonical wave propagator has a separate gapped pole at \(w=M^2+\beta^2\), with positive spectral weight \(\beta^2/(M^2+\beta^2)\) when \(\beta\ne0\). The two curls in the local twist response give a factor \(K^2\), so its literal rest response vanishes.

The transverse equations contain opposite velocity couplings with no mixed space derivatives. Their source-free energy current is the sum of the two wave currents because the two velocity terms cancel pointwise in the energy balance. For \(0<c_A,c_X\le1\) the shrinking-cone estimate gives metric-causal retarded twist support. A local curl source excites only transverse fields and keeps the transverse shift equation homogeneous. The finite propagation proof may use the two-vector equations with both vectors treated as unrestricted local vectors and with transverse initial data equal to zero before the source. The physical output is a local curl of this solution.

## Scalar lapse and shift

For a scalar perturbation use the time gauge \(u_i=0\), so the æther is the unit normal to the slices in this sector. Set \(N=1+n\), \(N_i=\partial_i B\), and \(\gamma_{ij}=e^{2\psi}\delta_{ij}\) using the spatial scalar gauge. Write \(X_i=\partial_i\sigma\) in this sector. The acceleration at first order is \(\partial_i n\). The æther modifies the Einstein ADM kinetic density to \(K_{ij}K^{ij}-(1+c_2)K^2\) and adds \(c_{14}|\nabla n|^2\) at quadratic order. With \(K_{ij}^{(1)}=\dot\psi\,\delta_{ij}-\partial_i\partial_jB\), spatial integration gives the kinetic terms within the gravitational prefactor
\[
-(6+9c_2)\dot\psi^2+(4+6c_2)\dot\psi\,\Delta B-c_2(\Delta B)^2.
\]
Eliminating the shift for nonzero spatial momentum sets \(\Delta B=(2+3c_2)\dot\psi/c_2\) and gives the wave kinetic coefficient
\[
\mathcal K=\frac{2(2+3c_2)}{c_2}>0 .
\]

The spatial curvature term contributes \(2|\nabla\psi|^2+4\nabla n\cdot\nabla\psi\). Together with the acceleration term and its new coupling, the lapse-dependent coefficient at fixed \(K>0\) is
\[
\tfrac12 M_P^2 K^2\left[c_{14}n^2+4n\psi
       +2\beta\frac{\sqrt{c_{14}}}{M_P}n\sigma\right].
\]
Thus the lapse is \(n=-(2\psi+\beta\sqrt{c_{14}}\,\sigma/M_P)/c_{14}\). Its elimination subtracts the square
\[
\frac{M_P^2K^2}{2c_{14}}
\left(2\psi+\beta\frac{\sqrt{c_{14}}}{M_P}\sigma\right)^2
\]
from the Lagrangian. The induced shift of the longitudinal mediator mass squared is \(+\beta^2\).

In canonical variables \(M_P\sqrt{\mathcal K}\,\psi\) and \(K\sigma\), the squared frequency matrix is real symmetric with diagonal entries \(c_S^2K^2\) and \(c_X^2K^2+M^2+\beta^2\), and off-diagonal entry \(2\beta K/\sqrt{\mathcal K c_{14}}\). Here
\[
c_S^2=\frac{2(2-c_{14})}{\mathcal K c_{14}}
     =\frac{c_2(2-c_{14})}{c_{14}(2+3c_2)} .
\]
This recovers the unmodified scalar speed when \(\beta=0\). The kinetic matrix is the identity. The stiffness determinant is
\[
c_S^2 K^2\left(c_X^2K^2+M^2-\frac{c_{14}}{2-c_{14}}\beta^2\right).
\]
Therefore the reduced scalar Hamiltonian is positive at every \(K>0\) exactly if
\[
M^2\ge\frac{c_{14}}{2-c_{14}}\beta^2 .
\]
Below the bound, sufficiently small positive \(K\) has a negative squared frequency. At equality the soft branch starts at order \(K^4\) in squared frequency. The off-diagonal stiffness is proportional to \(K\), and the principal squared scalar speeds are \(c_S^2\) and \(c_X^2\). The tensor block is unaffected by the added term. In the book fixture \(c_{14}=1/2,\ c_2=1/4,\ c_A^2=1/2\), this gives \(c_S^2=3/11\), \(M^2\ge\beta^2/3\), and tensor speed one. [Uncoupled æther modes](https://arxiv.org/pdf/gr-qc/0402005#page=4)

The acceleration mediator supplies a rest inverse cut and has a flat regime with positive quadratic energy. The metric-cone result here applies to the transverse twist response. Causality of general constrained observables, extension to other backgrounds and reconstruction of the original continuum remain open.

## Replay

The rational replay checks the constrained scalar squares, determinant, allowed and unstable masses, and the transverse inverse at rest.

```text
python3 ch39-aether-spin-one-acceleration-mediator.py
```
