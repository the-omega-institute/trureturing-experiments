# Native reset composition with parity correlations

Use \(n\ge1\) labeled copies of the [native two-step cell](ch39-native-affine-endpoints.md). A preparation supplies a product of unit quaternion lifts. For each cell the \(b,\sigma,\tau\) history and its two transports have the same meaning as in the single-cell model. Introduce correlations only in the phase choices. Fix a unit axis \(u\), an amplitude \(0\le\eta\le72/125\), and the desired local Bloch action \(A(r)=\eta\,u\times r\).

For the initial lift in cell \(\ell\), express \(A(r_\ell)\) in its tangent frame and compute the two signed moments \(m_{\ell b}\) of the native phase law. Let
\[
 w_{\ell b}=|m_{\ell b}|+
 \frac{1-|m_{\ell0}|-|m_{\ell1}|}{2}.
\]
The single-cell moment disk gives \(|m_{\ell0}|+|m_{\ell1}|\le125\eta/72\). Draw the balanced local couplings independently. Then multiply the vector of second signs by a uniformly sampled sign vector with product \(+1\). Each nonempty proper subset of these auxiliary signs has mean product zero. The full product stays \(+1\). For \(n=1\) the mask is the identity.

The resulting history law has the explicit probabilities
\[
 {\Pr}(\mathbf b,\boldsymbol\sigma,\boldsymbol\tau)
  = 4^{-n}
      \left(
        \prod_{\ell=1}^n w_{\ell b_\ell}
        +\prod_{\ell=1}^n \sigma_\ell\tau_\ell m_{\ell b_\ell}
      \right).
\]
Nonnegativity follows from \(w_{\ell b}\ge|m_{\ell b}|\). The first marginal is \(2^{-n}\prod_\ell w_{\ell b_\ell}\) and the matched second marginal is uniformly \(2^{-n}\). Applying each marginal as a standalone law to its own product input yields the maximally mixed state. Every nonempty proper product of matched terminal Bloch vectors has zero mean because it carries the corresponding mask product. The full product equals the tensor product of the local mean Bloch vectors before masking.

Put \(N=2^n\) and write \(\Sigma(v)=v_X X+v_Y Y+v_Z Z\). The matched output is
\[
 \frac{I_N+\bigotimes_{\ell=1}^n\Sigma(A(r_\ell))}{N}.
\]
It descends to the product rays and extends uniquely to the complex-linear map
\[
 \Lambda_n(M)=\operatorname{tr}(M)\frac{I_N}{N}+T^{\otimes n}(M),
 \qquad T(I_2)=0,\quad T(\Sigma(v))=\Sigma(A(v)).
\]
The product pure-state projectors span the Hermitian input matrices. The same formula applies to their mixtures. Every proper output reduction of a density matrix is maximally mixed, since \(T\) has traceless image.

## Sharp amplitude for the product transfer

The product coefficient \(\eta^n\) has native ceiling \((72/125)^n\), including for correlated first block weights. To see necessity, choose the initial representatives \(q_\ell=1\) and the common axis \(u=(4j+3k)/5\). On the initial tangent frame define
\[
 L(yj+zk)=\frac{d y-(1+c)z}{d^2}.
\]
It takes the values \(+1\) and \(-1\) on \(d x_0\) and \(d x_1\), respectively, and kills the axial component. Every history therefore gives a sign under the tensor observable \(L^{\otimes n}\). The normalized transverse direction \(u\times i=(3j-4k)/5\) has \(L(u\times i)=125/72\). Consequently the desired expectation is \((125\eta/72)^n\), which is at most one under any joint history law. The parity coupling attains the ceiling for every set of lifts. Separate amplitudes on the cells give the same sharp bound on their product coefficient.

## Exact positivity and complete positivity

Independent unitary frame changes on input and output take \(A\) to the Bloch transfer \(\operatorname{diag}(\eta,\eta,0)\). In these frames \(T\) kills diagonal matrix units and multiplies off-diagonal matrix units by \(\eta\). Thus \(\Lambda_n(\rho)\) has diagonal \(1/N\) and can have an off-diagonal entry only at a pair \(x,\bar x\) of bitwise-complement strings, where the entry is \(\eta^n\rho_{x,\bar x}\). Each modulus is at most \(\eta^n/2\) by positivity and trace one of \(\rho\). The pure state along \((|x\rangle+|\bar x\rangle)/\sqrt2\) attains this value. The least possible output eigenvalue over density inputs is exactly \((2-(2\eta)^n)/2^{n+1}\). Hence positivity holds precisely when
\[
 (2\eta)^n\le2.
\]

The normalized Choi matrix has constant diagonal \(1/N^2\), with its added term acting only on the span of \(|x,x\rangle\). It exchanges \(|x,x\rangle\) and \(|\bar x,\bar x\rangle\) with coefficient \(\eta^n/N\). It follows that its minimum eigenvalue is
\[
  \frac{1-(2\eta)^n}{4^n}.
\]
The complete-positivity condition is \(\eta\le1/2\). A single spectator qubit detects each violation. Use the input \((|0\rangle|x\rangle+|1\rangle|\bar x\rangle)/\sqrt2\) and test the projector onto the corresponding minus vector after applying the identity to the spectator and \(\Lambda_n\) to the input. The exact expectation is \((1-(2\eta)^n)/2^{n+1}\).

For \(n=2\) and \(\eta=9/16\), the completed model has all histories positive, with a lower bound \(9/1048576\) on each probability. Its minimum output eigenvalue over density matrices is \(47/512\), the normalized Choi minimum is \(-17/1024\), and the one-spectator test gives \(-17/512\). The phase construction specifies product lift preparations. The operator tests probe the affine extension of those data.

Run from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-native-parity-resets.py
