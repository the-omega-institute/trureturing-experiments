# Sharp occupation cutoffs and the choice of a radiation operator domain

For the autonomous one-standing-mode marked ADM radiation Hamiltonian, retain the positive free oscillator and its real pure degree-four Wick interaction at a nonzero real coupling. At any fixed background in either open interval where the quartic symbol has exactly two distinct real projective zero directions, the minimal operator has deficiency indices \((2,2)\). Hard occupation cutoff has no strong resolvent limit in either interval. There are distinct subsequential limits, each a self-adjoint realization of the same minimal expression. These limits preserve occupation parity. [Radiation quartic and the open-interval classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Coordinate-wall analysis](https://github.com/the-omega-institute/trureturing-experiments/blob/dbc7aa75281db5431813060d29f4f31ba3c21f0c/experiments/quantum-geometry/radiation-position-wall/README.md)

## Recurrence on a parity sector

With \(n=2k+\epsilon\), \(\epsilon=0,1\), the finite occupation span carries the symmetric matrix
\[
 (Ju)_k=\sum_{j=-m}^{m} A_j(k) u_{k+j},\qquad
 A_{-j}(k)=\overline{A_j(k-j)},\qquad m\in\{1,2\}.
\]
Terms going below \(k=0\) are absent. The pure quartic consists of the monomials \((a^\dagger)^l a^{4-l}\) for \(0\le l\le4\); the free part is diagonal. Thus \(A_j(k)=\alpha_j k^2+\beta_j k+O(1)\) has a complete inverse-power expansion after division by \(k^2\). If the extreme quartic harmonic vanishes, the shift-four coefficients vanish identically. In either regime with two simple projective zero directions, the remaining shift-two harmonic is then nonzero, and \(m=1\).

Define the characteristic Laurent polynomial and its first correction by
\[
 P(\rho)=\sum_{j=-m}^m\alpha_j\rho^j,\qquad
 Q(\rho)=\sum_{j=-m}^m\beta_j\rho^j,\qquad p(\theta)=P(e^{i\theta}).
\]
The polynomial \(p\) is real. In oscillator variables, replace the creation and annihilation letters by complex conjugates of modulus \(\sqrt n\). Each quartic monomial then acquires the angular factor \(e^{i(4-2l)\phi}\). Since \(n=2k+\epsilon\), the limits \(A_j(k)/k^2\) reproduce these angular coefficients up to a positive common scale, with \(\theta=2\phi\) up to the choice of sign convention. Consequently the two simple real projective zero directions are precisely two distinct simple unit-circle roots \(\rho_+,\rho_-\) of \(P\). When \(m=2\), the other roots consist of one growing root \(g\) with \(|g|>1\) and its reciprocal conjugate \(1/\bar g\). Both are simple because they are distinct and the degree is four. When \(m=1\) the two unit roots exhaust the characteristic equation.

At any fixed spectral parameter \(z\), all the tail solutions of \((J-z)u=0\) have a basis with asymptotic branches
\[
       u_\rho(k)=\rho^k k^{\gamma_\rho}(1+o(1)),
       \qquad
       \gamma_\rho=-\frac{Q(\rho)}{\rho P'(\rho)} .
\]
Indeed, the companion system has an invertible constant part with distinct eigenvalues \(\rho\). Diagonalize it, then remove the off-diagonal \(1/k\) coefficients by a change \(I+C/k\), dividing by the nonzero eigenvalue gaps. The remaining summable \(O(k^{-2})\) term falls under discrete asymptotic integration. The diagonal correction is the exponent given by substituting \(\rho^k k^\gamma\) into the recurrence at order \(k\). For a unit root, the exact matrix symmetry gives
\[
 \beta_{-j}=\bar\beta_j-2j\bar\alpha_j,\qquad
 Q(\rho)-\overline{Q(\rho)}=2\rho P'(\rho).
\]
As \(\rho P'(\rho)=-ip'(\theta)\), it follows that \(\gamma_\rho=-1+i\mu_\rho\) with \(\mu_\rho=-\operatorname{Re}Q(\rho)/p'(\theta)\) real. The pair of unit roots have equal real exponents. All other comparisons of moduli have a strict exponential dichotomy. These are the dichotomy hypotheses for the summable remainder. The spectral parameter first appears at order \(k^{-2}\) in the normalized recurrence, leaving the leading powers and phases independent of \(z\). [Benzaid and Lutz, discrete asymptotic integration](https://doi.org/10.1002/sapm1987773195)

## Tail boundary form

On each parity sector the two unit branches lie in \(\ell^2\) and have leading magnitude \(k^{-1}\). There is also one square-summable decaying branch in the width-two case. The boundary form from summing the Green identity through \(k=N\) is the sum of the pairs of matrix entries crossing that edge, multiplied by \(i\) to make it Hermitian. For a unit branch, the limiting diagonal value is, up to the common choice of orientation, \(p'(\theta)\). To see the factor \(j\), there are \(j\) crossing entries of a shift of length \(j>0\), each with leading value \(\alpha_j N^2\) and branch product of size \(N^{-2}\). Summing the crossings and their adjoints gives \(-2\operatorname{Im}\sum_{j>0}j\alpha_j\rho^j=p'(\theta)\), up to orientation. The cross term between distinct unit roots vanishes in the limit. At leading order the geometric sum over the crossing terms is a multiple of \((P(\rho_+)-P(\rho_-))/(\rho_+-\rho_-)=0\). Equivalently these leading sums are the constant-coefficient recurrence's Green form evaluated on two distinct characteristic roots. The decaying branch contributes zero.

The derivatives at the two simple roots have opposite signs, since a real periodic function with exactly two simple zeros changes sign at each. Their cutoff zero-energy branches near infinity therefore give two reference vectors in the maximal domain whose pairing matrix is nondegenerate. Each parity sector contributes at least two dimensions to the quotient of its maximal domain by the minimal domain. The full-line oscillator minimal domain is the direct sum of the two parity minimal domains. The known full indices \((2,2)\) mean that the total quotient has dimension four. It follows that each parity quotient has dimension exactly two. In each, pairing with the two references gives a surjective graph-norm continuous trace map with kernel the minimal domain. The induced flux has one positive and one negative entry, so each parity sector has indices \((1,1)\).

For a homogeneous square-summable tail, normalize the two trace coefficients by \(b_\pm=|p'(\theta_\pm)|^{1/2}c_\pm\). The reference pairing at zero energy gives the same normalized coefficients for every spectral parameter, by the spectral-parameter independence of the leading branches. Each line \(b_-=w b_+\) with \(|w|=1\) is maximal isotropic. It defines a self-adjoint extension on that parity sector. Distinct \(w\) give distinct domains by surjectivity of the trace map.

## The sharp cutoff phase

Let \(J_K\) be the section with \(0\le k\le K\), acting by zero on the exterior occupation subspace. For \(m=2\), the two terminal equations are \(u_{K+1}=u_{K+2}=0\). Eliminate the growing branch using the row
\[
             v_{K+2}-\frac{u_g(K+2)}{u_g(K+1)}\,v_{K+1}.
\]
The coefficient of the decaying branch in this row is negligible after dividing by either oscillatory coefficient. Put \(M=K+1\) and \(\Delta\mu=\mu_+-\mu_-\). In normalized trace coordinates the row tends to the relation \(b_-=w_K b_+\), with leading phase
\[
 w_K=-\sqrt{\frac{|p'(\theta_-)|}{|p'(\theta_+)|}}\,
        \frac{\rho_+-g}{\rho_--g}
        \left(\frac{\rho_+}{\rho_-}\right)^M M^{i\Delta\mu}.
\]
The error in the relation tends to zero on bounded tail coefficients. The factor preceding the powers has modulus one, since factoring \(P\) gives
\[
   |p'(\theta_j)|
      =|\alpha_2|\,|\rho_+-\rho_-|\,|\rho_j-g|^2/|g|.
\]
For width one, the only terminal equation is \(u_{K+1}=0\). Its corresponding phase is the same formula with the growing-root ratio omitted, and the two flux magnitudes are equal. The formula uses the leading branch coefficients and is independent of the resolvent spectral parameter.

In both cases \(|w_K|=1\) and \(w_{K+1}/w_K\to\rho_+/\rho_-\ne1\). Hence the sequence does not converge and has at least two distinct phase cluster points. The phases at the two parity cutoffs can be considered together. Along even total occupation cutoffs \(n\le2K\), the upper even index is \(K\) and the upper odd index is \(K-1\). Compactness gives joint subsequences with convergent phases. Choosing two distinct cluster points of the even phase and extracting convergent odd-phase subsequences gives two distinct joint limits.

If the angle of \(\rho_+/\rho_-\) divided by \(2\pi\) is irrational, the phases of a parity sector are dense in the circle. In any long enough finite block the rotation orbit is uniformly dense to a chosen tolerance, while the logarithmic phase changes by an arbitrarily small amount as the block's starting index grows. With a rational angle, taking residues modulo its denominator fixes the rotation factor. On any such residue, a nonzero \(\Delta\mu\) yields all phases since the logarithmic argument is unbounded with increments tending to zero. If \(\Delta\mu=0\), the phase cluster points are the finite orbit of the rotation factor.

## Strong resolvent limits

Fix a finitely supported source \(f\), a nonreal \(z\), and \(u_K=(J_K-z)^{-1}f\) in one parity sector. The finite matrix is self-adjoint, including the padded zero exterior. It gives the bound \(\|u_K\|\le\|f\|/|\operatorname{Im}z|\). Beyond the support of \(f\) and up to the right cutoff the tail solves the same recurrence. On a fixed consecutive block of \(2m\) entries beyond the source, where the outer coefficients are nonzero, the asymptotic basis is a basis of the recurrence initial data. Thus the tail coefficients are uniformly bounded linear functionals of the fixed block of entries. Any isolated internal zero in a surviving width-one off-diagonal coefficient is handled by taking this block above that zero. The finite decoupled component then already has its own fixed finite operator.

Weak cluster points solve the full distributional recurrence, because the matrix action on every fixed finite test sequence eventually stabilizes. Their tail coefficients are the limits of the fixed-block coefficient functionals. Square integrability excludes the growing branch, and the terminal relation forces their trace into the line \(b_-=w b_+\) when \(w_K\to w\). Hence every cluster point is the resolvent vector of the same self-adjoint extension with this boundary line. The resolvent norm identity, with inner product linear in the second argument,
\[
        \operatorname{Im}\langle f,u_K\rangle
           =\operatorname{Im}(z)\|u_K\|^2,
\]
gives convergence of the norms, upgrading weak to strong convergence. The uniform resolvent bound extends this to all \(\ell^2\) sources. Applying this to both parity subsequences proves the claimed multiple strong resolvent limits on the full oscillator. At a fixed background, the choice of a self-adjoint domain therefore persists even for the hard occupation-cutoff prescription.

## Replay

    python3 -B ch39-radiation-occupation-wall.py

The NumPy/SciPy replay uses the representative pure Wick quartic
\[
 J=(a^\dagger)^4+a^4-3\big((a^\dagger)^3a+a^\dagger a^3\big)
       +2(a^\dagger)^2a^2+4a^\dagger a.
\]
In even parity, its characteristic polynomial divided by four is
\[
       (\rho+\rho^{-1})(\rho+\rho^{-1}-3).
\]
The unit roots are \(\pm i\), the growing root is \((3+\sqrt5)/2\), and the \(1/k\) coefficient gives \(\gamma_+=\gamma_-=-1\). The terminal phase has two cluster points. The script computes the two corresponding finite-section vacuum resolvent values. For \(K=4000,4001\) their separation exceeds \(0.513\). The proof applies to the radiation quartic's two simple-direction regimes, and the replay illustrates the phase selection on this explicitly solvable characteristic polynomial.

The occupation recurrence with a repeated unit root at a critical background, the choice of extension from physical data, and the coupled model's nonperturbative evolution remain open.
