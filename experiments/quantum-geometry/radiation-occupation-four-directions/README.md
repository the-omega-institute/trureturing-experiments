# Occupation walls with four square-summable radiation branches

Fix an autonomous one-standing-mode radiation quartic with nonzero real coupling, positive free frequency and pure quartic Wick ordering. In the open background interval \((X_2,X_3)\), the principal symbol has four simple real projective directions. At its endpoints \(X_2,X_3\), it has one double and two simple real directions, with negative transverse coefficient at the double direction. In all three cases the minimal oscillator operator has deficiency indices \((4,4)\). We show that hard oscillator occupation cutoff has multiple strong resolvent subsequential limits in every one of these cases. The limit domains are described by two-dimensional isotropic boundary planes on each parity sector. [Open and critical deficiency classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Occupation-wall question](https://github.com/the-omega-institute/trureturing-experiments/issues/2393)

## Four simple unit roots

Split oscillator occupations into \(n=2k+\epsilon\) for \(\epsilon=0,1\). With four projective directions, the parity recurrence \(J\) has width two and leading row \(A_j(k)=\alpha_j k^2+\beta_j k+O(1)\), \(j=-2,\ldots,2\). The characteristic Laurent polynomial \(P(\rho)=\sum_{j=-2}^2\alpha_j\rho^j\) has four simple unit roots \(\rho_1,\ldots,\rho_4\). Its real angular restriction is \(p(\theta)=P(e^{i\theta})\). The simple-root asymptotic solutions at any fixed spectral parameter are
\[
          u_j(k)=\rho_j^k k^{-1+i\mu_j}(1+o(1)),\qquad
          \mu_j=-\operatorname{Re}Q(\rho_j)/p'(\theta_j),
          \qquad Q(\rho)=\sum_j\beta_j\rho^j .
\]
This expansion follows from nonresonant diagonalization of the recurrence with summable remainder, as in the two-direction occupation analysis. The leading exponents are independent of the spectral parameter. Each tail solution is square summable.

The Green form after multiplication by \(i\) is diagonal on the four asymptotic coefficients, with entries \(p'(\theta_j)\) up to a common sign. These entries alternate sign around the unit circle. They are obtained by summing over the hopping entries crossing the endpoint, and the crossed terms vanish by the divided difference of \(P\) at distinct roots. Cut off the four zero-energy reference solutions near the initial occupation to give four vectors in the maximal domain. Their boundary pairing is nondegenerate. The parity decomposition gives the direct sum of the two quotients of maximal by minimal domains. Each quotient thus has dimension at least four, and the known full deficiency sum \(4+4=8\) forces equality. Pairings with the four references consequently identify the whole boundary data space on each parity sector, with form of signature \((2,2)\). We identify self-adjoint extensions with the maximal isotropic two-planes of this space. The same reference pairing reads the asymptotic coefficients of every homogeneous tail at nonreal spectral parameter.

For top retained parity index \(K\), let \(M=K+1\). The wall sets \(u_M=u_{M+1}=0\). Define the phases
\[
             d_j(M)=\rho_j^M M^{i\mu_j}.
\]
After multiplying both rows by \(M\), their matrix in the four asymptotic coefficients differs by \(o(1)\) from the matrix
\[
         C\,\operatorname{diag}(d_j(M)),\qquad
         C=\begin{pmatrix}1&1&1&1\\
                           \rho_1&\rho_2&\rho_3&\rho_4\end{pmatrix}.
\]
The two rows have a uniformly positive lower singular value, since the diagonal matrix is unitary and \(C\) has rank two. Along every subsequence for which \(d(M)\to d\), the two-dimensional kernel of the exact wall converges to
\[
            L_d=\ker(C\,\operatorname{diag}(d_j)).
\]
It is maximal isotropic. To see this, take the exact wall kernel on real-energy tail coefficients, at spectral parameter zero, so that every pair of its solutions has vanishing Green form through \(K\). The Green form is independent of \(K\) above the initial index by the real-energy identity. As \(K\) increases the coefficient matrices have rank two and converge along the phase subsequence. Thus any two vectors of the limit kernel are limits of vectors in the exact kernels, and their limiting boundary pairing is zero. Its dimension two gives maximality.

The sequence of wall planes does not converge. If it approached a plane \(L\), then the successive phase ratios tending to \(\rho_j\) would imply invariance of \(L\) under \(\operatorname{diag}(\rho_j)\). With four distinct eigenvalues every invariant subspace is coordinate-spanned, by the polynomial spectral projections for this diagonal matrix. No coordinate vector lies in any \(L_d\), because each column of \(C\operatorname{diag}d\) is nonzero. This is a contradiction. Compactness of the phase torus supplies at least two different limiting planes.

## The double direction and two simple directions

At \(X_2,X_3\), the principal polynomial instead has a double unit root \(r\) and simple unit roots \(\rho_1,\rho_2\), all distinct as points. As in the first critical occupation calculation, the exact Wick row coefficient identity implies
\[
    S_2=-p''(\theta_*)>0,\quad Q(r)=S_2/4+2\omega,\quad
    \sigma^2=8Q(r)/S_2>0 .
\]
The two slow branches have asymptotics
\[
          s_\pm(k)=r^k e^{\pm i\sigma\sqrt k} k^{-3/4+i\mu}
                        (1+O(k^{-1/2})).
\]
The two simple branches have magnitude \(k^{-1}\), with phases \(\rho_j^k k^{i\mu_j}\). All four are square summable. The four-branch asymptotic construction remains valid when the simple roots are on the unit circle. In the transfer system, the slow/simple ratio kernels for backward summation from index \(l\ge k\) are bounded by \((l/k)^{1/4}\). The remainder can have arbitrary inverse-power order from the half-power slow expansions and integer-power simple expansions. For order \(T>5/4\), backward summation thus gives the same \(O(k^{1-T})\) contraction estimate as in the first-critical calculation.

The two slow asymptotic coefficients have equal and opposite nonzero Green entries \(\pm\sigma S_2/2\). The two simple coefficients have nonzero entries \(p'(\theta_j)\) of opposite signs, because only the two simple roots change the sign of the quartic on the circle. Their common orientation can be fixed consistently by the discrete Green formula. Between a slow branch and a simple branch the product of magnitudes and hopping growth carries a factor \(k^{1/4}\); the constant coefficient of the boundary sum vanishes by the divided difference of \(P\) at \(r,\rho_j\). The remaining relative error is \(O(k^{-1/2})\), by choosing sufficiently accurate asymptotic solutions. Thus every crossed slow-simple flux tends to zero. The four reference solutions again give the complete four-dimensional boundary space per parity.

The two wall equations now have different scales. With \(M=K+1\), multiply the first row, \(u_M=0\), by \(M^{3/4}\). Subtract \(r\) times that unscaled first row from \(u_{M+1}=0\) and multiply the difference by \(M\). Put
\[
 \begin{split}
    d_\pm &=r^M e^{\pm i\sigma\sqrt M} M^{i\mu},\\
    d_j &=\rho_j^M M^{i\mu_j}.
 \end{split}
\]
In the order of two slow followed by two simple branch coefficients, these scaled terminal rows approach
\[
        \begin{pmatrix}
              d_+&d_-&0&0\\
              0&0&(\rho_1-r)d_1&(\rho_2-r)d_2
        \end{pmatrix}.
\]
Each neglected entry tends to zero. In the first row, the simple branch is smaller by \(M^{-1/4}\). In the second, subtraction cancels the first slow shift and leaves a slow term of order \(M^{-3/4-1/2}=M^{-5/4}\) before multiplication by \(M\). Both rows have a uniform nonzero norm on disjoint pairs of coordinates. Their kernel limit on any phase subsequence consists of the two separate lines
\[
       c_-=-\frac{d_+}{d_-}c_+,\qquad
       c_2=-\frac{\rho_1-r}{\rho_2-r}\frac{d_1}{d_2}c_1 .
\]
The first has unit modulus and is isotropic for the equal and opposite slow flux entries. The second becomes unit-modulus after normalizing the simple coordinates by the square roots of their flux magnitudes, because
\[
    |p'(\theta_j)|=|\alpha_2|\,|\rho_1-\rho_2|\,|\rho_j-r|^2 .
\]
Consequently the two-line plane is maximal isotropic. The slow phase ratio tends along subsequences to every phase on the circle, since its leading factor is \(\exp(2i\sigma\sqrt M)\) with unbounded argument and increments tending to zero. Different slow phase limits yield different planes, regardless of which simple-phase limits occur on the extracted subsequences.

## Strong resolvent convergence along the wall-plane subsequences

For either geometry, zero-pad the finite self-adjoint matrices on the omitted occupation subspace. For fixed finite source \(f\) and \(z\notin\mathbb R\), their resolvent vectors are bounded in norm by \(\|f\|/|\operatorname{Im}z|\). A fixed four-entry block beyond the support of the source is a complete set of recurrence initial data. Its entries therefore bound the four homogeneous expansion coefficients, independently of the wall. Every weak limit solves the distributional recurrence. Along a subsequence with convergent terminal kernel it has boundary coefficients in the limiting two-plane, by the bounded coefficient functionals and convergence of those rows. The plane is maximal isotropic, so the corresponding extension is self-adjoint and its resolvent identifies the weak limit. The exact imaginary-part resolvent identity then gives norm convergence and hence strong convergence. Density extends this convergence to arbitrary square-summable sources.

The full oscillator has two parity sectors. For a total occupation cutoff \(n\le2K\), the even and odd wall indices are \(K\) and \(K-1\). Along any subsequence with a convergent even wall plane one can extract a further subsequence with convergent odd phases, by compactness. Two distinct even limiting planes give two distinct full self-adjoint extensions and their strong resolvent limits.

Together with the two-direction and first-critical results, this establishes failure of a unique hard occupation-cutoff limit throughout the non-essentially-self-adjoint region of the autonomous one-mode quartic. Selection of a physically distinguished domain or full coupled unitary propagation remains open.

## Replay

    python3 -B ch39-radiation-occupation-four-directions.py

The NumPy/SciPy script implements both characteristic geometries on representative explicitly Wick-ordered oscillator symbols. Write the quartic as
\[
 h_0[(a^\dagger)^4+a^4]+h_1[(a^\dagger)^3a+a^\dagger a^3]
            +h_2(a^\dagger)^2a^2
\]
and the free part as \(\omega a^\dagger a\). For the four-simple-root example take \((h_0,h_1,h_2,\omega)=(1,0,1,2)\). The characteristic polynomial divided by four is \((\rho+\rho^{-1})^2-1\), with four unit roots of order dividing six. All four logarithmic phase coefficients \(\mu_j\) vanish by the first row correction formula. The vacuum resolvent at wall pairs \(K=6m,6m+2\) exhibits separation about \(0.68485\) at the largest pair \(6000,6002\).

For the double-plus-simple example take \((h_0,h_1,h_2,\omega)=(1,-2,2,4)\). Its polynomial divided by four is \((\rho+\rho^{-1})(\rho+\rho^{-1}-2)\), with double root \(1\), simple roots \(\pm i\), and \(\sigma=\sqrt6\). The simple logarithmic phases vanish. Restrict to even wall indices to keep their relative rotation factor fixed. Choose indices whose slow phases approach \(+1,-1\). At the largest pair \(5920,6020\) the vacuum resolvent separation is about \(0.31293\). The replay illustrates the two-plane mechanisms on representative symbols, while the proofs use the actual radiation angular root classification and Wick coefficients.
