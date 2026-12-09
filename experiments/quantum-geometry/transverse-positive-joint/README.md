# When two positive transverse mediator generators commute

The equal-time transverse mediator block has a positive Fock generator for each smooth strictly positive spatial weight. Two such generators strongly commute exactly when their weights are proportional. This concerns the projected quadratic block. The full marked density also contains trace and coupled-field terms. [Research issue #2055](https://github.com/the-omega-institute/trureturing-experiments/issues/2055) · [Positive transverse generator](https://github.com/the-omega-institute/trureturing-experiments/pull/2049)

## Classical flow of the transverse quadratic row

On the coordinate \(2\pi\)-torus use the real transverse, zero-mean mediator data after the constant canonical rescaling \(b\mapsto\sqrt\ell\,b\), \(p_b\mapsto p_b/\sqrt\ell\). Put \(c=c_X/\ell>0\), \(\mu^2=M^2+\beta^2>0\), and let \(h>0\) be the background expansion. Let \(\Pi\) be the Fourier projector onto transverse nonzero modes. For a real smooth positive weight \(f\), the normalized quadratic row is
\[
 F_f=\frac1{4h}\int f\bigl(|p|^2+c^2|\operatorname{curl}b|^2+\mu^2|b|^2\bigr)\,dx.
\]
On smooth transverse data put
\[
 A_f=\Pi f\Pi,\qquad
 D_f=c^2\operatorname{curl} f\operatorname{curl}+\mu^2 A_f,\qquad
 L_f=\frac1{2h}
 \begin{pmatrix}0&A_f\\-D_f&0\end{pmatrix}.
\]
The curl term takes values in transverse zero-mean data, since it is itself a curl. Here \(L_f\) is the infinitesimal canonical generator. Its symplectic group acts on the one-particle real phase space, which uses the homogeneous norm with \(W=(c^2(-\Delta)+\mu^2)^{1/2}\). In these variables the norm is given by \(W^{1/2}b\) and \(W^{-1/2}p\). Smooth data and their images under each \(L_f\) belong to the domains of both generators. In the matched variables the number blocks are first-order Fourier operators with smooth multipliers, and the pair blocks are bounded. Differentiation on smooth data gives the displayed Hamiltonian flow.

For \(u_k=e\,e^{ik\cdot x}\) with \(k\ne0\) and \(e\perp k\), set \(J=f\nabla g-g\nabla f\). Directly differentiating the curl gives
\[
 (A_fD_g-A_gD_f)u_k
     =ic^2\Pi\!\left(e^{ik\cdot x}
            [\,k(J\cdot e)-e(J\cdot k)\,]\right)
       +\mu^2[A_f,A_g]u_k .
\]
The leading \(g|k|^2e\) term in \(\operatorname{curl}(g\operatorname{curl}u_k)\) cancels with its reverse after multiplication by the other weight. The remaining gradient term is \(\nabla g\times(k\times e)=k(\nabla g\cdot e)-e(\nabla g\cdot k)\).

Take \(k=Nv\) for a nonzero integer vector \(v\) and keep \(e\perp v\) fixed. For a fixed \(L^2\) amplitude \(a\), the operator \(e^{-iNv\cdot x}\Pi e^{iNv\cdot x}\) converges strongly to the constant projector onto \(v^\perp\). Indeed, the multiplier on each fixed Fourier coefficient tends to that projector, with operator norms bounded by one. The longitudinal term is therefore removed in the limit. The mass commutator is bounded in \(L^2\) and is divided by \(N\). The result is
\[
 \frac{e^{-iNv\cdot x}}{N}(A_fD_g-A_gD_f)u_{Nv}
     \longrightarrow -ic^2e\,(J\cdot v)
       \quad\text{in }L^2.
\]
If the weights are not proportional, \(J=-g^2\nabla(f/g)\) is nonzero somewhere. Choose a coordinate direction \(v\) with \(J\cdot v\) nonzero and a nonzero \(e\perp v\). The upper-left component of the generator commutator,
\(-(A_fD_g-A_gD_f)/(4h^2)\), then acts nontrivially on some smooth data. The calculation uses complex plane waves to test the complexification of a real operator. A real or imaginary part gives a real witness.

## The Fock commutation condition

The zero-infimum Fock generators for \(f\) and \(g\) implement the corresponding transverse symplectic groups on the Weyl operators. Strong commutation of the two quantum generators implies commutation of their unitary groups, and hence commutation of the classical groups, since two Weyl displacement labels give equal operators only if the labels are equal. If the classical groups commute, each preserves the other generator's domain and intertwines its action. Differentiating first in one group and then in the other on smooth data yields \(L_fL_g=L_gL_f\) there. The preceding high-frequency result contradicts this for nonproportional weights.

If \(f=\lambda g\) with \(\lambda>0\), the classical generator is \(\lambda L_g\). The self-adjoint generator \(\lambda\widehat F_g\) implements that flow with infimum zero. Irreducibility of the Fock Weyl representation makes the zero-infimum implementation unique, so \(\widehat F_f=\lambda\widehat F_g\) and they strongly commute. This establishes the equivalence within the transverse row family. The full nonlinear marked system still requires a joint quantum representation.

## Replay

    python3 -B ch39-transverse-positive-joint.py

Use \(f=1+\tfrac23\cos x\), \(g=1+\tfrac14\cos y\), and the \(z\)-polarized input mode at \((N,0,0)\). The test applies the exact Fourier curl and transverse projector with rational parameters. It verifies that the coefficient of \(A_fD_g-A_gD_f\) at \((N+1,0,0)\) is \(-c^2 N/3\) in the polarization direction.
