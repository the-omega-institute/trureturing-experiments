# Compact quantum recoil of the marked material reference

In the identity-winding marked chart of the positive-pressure torus, the classical mean shift constraint is the sum of the constant label charge and the centered translation momentum. Quantizing the constant label mode as a torus rotor and the reduced linear modes in a translation-equivariant Fock representation gives an exact compact-group reduction of this row. The constrained space contains every centered Fock momentum sector, with the opposite charge carried by the reference. Fixing the reference charge to zero recovers the centered zero-momentum sector. Self-adjoint Wick observables referred to the marking descend with their strong resolvent cutoffs. [Research issue #1991](https://github.com/the-omega-institute/trureturing-experiments/issues/1991) · [Classical marked recoil](https://github.com/the-omega-institute/trureturing-experiments/tree/f7ec487f742a777d9cbdb833de61746d37c90a87/experiments/quantum-geometry/marked-taub-recoil)

## The actual label zero mode in the mean shift row

Set the periods to \(2\pi\) and \(\hbar=1\). In the identity-winding chart write the material labels as \(Z(x)=x+\pi(x)\). The displacement has a periodic real lift, unique up to an additive target lattice vector. Write its coordinate mean as \(X\), viewed modulo the target lattice, and its mean-free lift as \(\widetilde\pi\). Let \(Q=\int\Pi\,dx\) and express \(\Pi=Q/V+\widetilde\Pi\) with \(V\) the coordinate volume. The exact material canonical one-form splits as

\[
 \int\Pi\,\delta Z\,dx=Q\cdot\delta X+\int\widetilde\Pi\,\delta\widetilde\pi\,dx.
\]

For constant spatial translation parameter \(b\), the pullback \(Z(x)\mapsto Z(x+b)\) sends \(X\mapsto X+b\) and translates the mean-free perturbations. Its generator is \(b\cdot(Q+P_c)\), after the common classical normalization and sign. The centered generator \(P_c\) acts on the mean-free modes and is independent of the constant label pair. This uses the exact integrated shift identity. The nonconstant equations determine further conditions on the centered data and can couple the variables in the exact classical development.

## Haar projection and the recoil sectors

Use normalized Haar measure on the reference torus. Let \(\mathcal F\) be a Fock space of the reduced linear modes with an honest strongly continuous translation representation \(U(b)=e^{-ib\cdot P}\). Choose the momentum sign so that \(U(b)^*R(x)U(b)=R(x+b)\) for the centered fields. The three momenta \(P\) have joint integer labels, and the active isotropic Fock representation of the Wick construction has this property. On

\[
 \mathcal K=L^2(\mathbb T^3,dX;\mathcal F)
\]

let \(Q=-i\partial_X\). The compact combined action is \(T(b)\psi(X)=U(b)\psi(X-b)\), with joint self-adjoint generator given in the joint spectrum by \(Q+P\). Haar averaging is its projection onto the zero joint charge. In each Fourier pair of labels the condition is \(q+p=0\). It allows cancellation in the domain of the combined generator even for vectors without separate finite reference or field momentum moments.

Define the unitary multiplication \((M_U\phi)(X)=U(X)\phi(X)\). One has \(M_U^*T(b)M_U\phi(X)=\phi(X-b)\). Therefore the physical space is the image of the constant sections, with exact unitary identification

\[
 \mathcal I:\mathcal F\longrightarrow\mathcal K_{\rm phys},\qquad
 (\mathcal I\xi)(X)=U(X)\xi.
\]

Here a centered momentum \(p\) carries reference charge \(-p\), and fixed \(Q=0\) selects exactly \(P=0\). The result quantizes the constant translation row of the marked model in the stipulated rotor and linear-mode representation. The quantization of the other nonlinear momentum and Hamiltonian constraints remains open. [Perspective-neutral reference-frame reduction](https://doi.org/10.22331/q-2020-01-27-225)

## Relational observables and cutoff limits

For a self-adjoint centered observable \(A\), define

\[
 \widehat A=M_U(1\otimes A)M_U^*.
\]

Its domain and resolvent are fixed by this unitary conjugation. Its translations are constant in the untwisted picture, so the Haar projection reduces its spectral measures. The physical restriction is \(\mathcal I A\mathcal I^*\). This also works for a bounded centered observable and yields a homomorphism on such observables. In particular a matrix element from momentum \(p\) to \(p+\ell\) picks up the reference phase \(e^{-i\ell\cdot X}\), carrying the compensating reference charge. Compressing the undressed \(1\otimes A\) to the same physical space keeps only the equal-momentum entries for bounded \(A\). These are distinct measurement prescriptions.

In the isotropic Wick example, the radial Fourier projection commutes with the centered translations. Dressing a finite cutoff therefore implements its translated spatial probe. If \(A_R\) is the cutoff and \(A_R\to A\) in strong resolvent sense on \(\mathcal F\), the dressed physical resolvents converge by the same unitary identification. The form and operator domains of the physical generator are the images of the respective centered domains. Thus the shared uniform vacuum's form-versus-operator distinction also survives the compact reduction. This argument concerns compact translation reduction of the specified measurements. It leaves nonlinear quantum dynamics and the time evolution of the material reference open. [Physical Wick resolvents](https://github.com/the-omega-institute/trureturing-experiments/tree/eb8bf63ad3ecbfcb338a0b94c9294fe42b86e664/experiments/quantum-geometry/physical-wick-resolvent)

## Replay

```sh
python3 -B ch39-marked-quantum-recoil.py
```

The exact Fourier control uses integer reference and centered momentum labels and rational matrix elements. It checks the joint Haar projection, the zero-reference-charge sector, the compensating charge carried by dressed matrix units, and the difference between dressed and undressed physical readouts.
