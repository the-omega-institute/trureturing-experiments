# Temporal averaging of hard occupation resolvents selects one-way radiation boundary conditions

Consider the actual one-standing-mode quartic of the inversion-even marked ADM radiation model on the flat coordinate \(2\pi\)-torus, with the positive free oscillator and pure degree-four Wick term at fixed nonzero real coupling. Use the fixed linear curvature oscillator coordinates and the smooth expanding conformal-time background. Let \(X=N_{\rm wave}^2t^2\), where \(t>0\) is conformal time and \(N_{\rm wave}\) the integer wave number. The first critical background \(X_1\simeq0.109821497\) is an ordinary double projective zero of the quartic, and its discriminant vanishes simply. On the open interval \((X_1,X_2)\) there are two distinct real projective zero directions and a nonreal conjugate pair. The minimal frozen operator has deficiency indices \((2,2)\). [Quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Autonomous occupation-wall phase](https://github.com/the-omega-institute/trureturing-experiments/blob/b90a5b6188ce1cc11461768253736d0da2fe96ce/experiments/quantum-geometry/radiation-occupation-wall/README.md)

For any compact time interval sufficiently close to, and strictly above, the first threshold, the time-weighted matrix elements of the frozen hard occupation resolvents have a limit along the full cutoff sequence. For spectral parameters in the upper half-plane, this limit equals the weighted matrix elements of the maximal dissipative extension with vanishing incoming characteristic trace. For spectral parameters in the lower half-plane it equals the weighted matrix elements of the adjoint, which has zero outgoing trace. Rapid variation of the frozen wall phase in time selects this phase average. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2461)

This is a weak-in-time statement about resolvents of individual autonomous generators. The norm preservation, uniqueness and boundary selection of the actual time-dependent Galerkin propagators remain open.

## The occupation symbol and the moving angular gap

Use the fixed oscillator Hilbert space and write occupations in each parity sector as \(n=2k+\varepsilon\), with \(\varepsilon\in\{0,1\}\). The finite-span symmetric expression is
\[
 (J(t)u)_k=\sum_{j=-m}^m A_j(t,k)u_{k+j},
 \qquad
 A_{-j}(t,k)=\overline{A_j(t,k-j)}.
\]
Terms with negative index are absent. The half-bandwidth is \(m=1\) or \(2\). The degree-four Wick monomials and the free oscillator give
\[
 A_j(t,k)=\alpha_j(t)k^2+\beta_j(t)k+O(1).
\]
After division by \(k^2\) these entries have asymptotic expansions to every fixed inverse-power order with smooth coefficients and uniform remainder bounds on compact time intervals. This follows directly by expanding the fixed finite products of square roots of shifted occupation integers. If the extreme quartic harmonic vanishes, the corresponding shift-four coefficient vanishes identically and the half-bandwidth is one.

Let
\[
 P_t(\rho)=\sum_{j=-m}^m\alpha_j(t)\rho^j,\qquad
 Q_t(\rho)=\sum_{j=-m}^m\beta_j(t)\rho^j,\qquad
 p_t(\theta)=P_t(e^{i\theta}).
\]
The angular function \(p_t\) is real. In dimensionless oscillator quadratures \(q,\xi\) with \(a=(q+i\xi)/\sqrt2\), let \(P_{4,t}(q,\xi)\) denote the real homogeneous principal quartic. For a sequence with leading phase \(e^{i\phi n}\), the annihilator acts to leading order as multiplication by \(\sqrt n e^{i\phi}\), and the creator acts by its conjugate. Thus
\[
 p_t(\theta)=16P_{4,t}(\cos(\theta/2),\sin(\theta/2)).
\]
The factor follows from \(n=2k+\varepsilon\) and the quartic scaling of the quadrature radius \(\sqrt{2n}\). The occupation-characteristic convention has been fixed by \(\theta=2\phi\). Exactly the real projective zero directions of \(P_{4,t}\) give unit roots of \(P_t\).

Near \(X_1\) the principal quartic depends analytically on \(t\), since the raw quartic table is polynomial in \(X\), and the fixed curvature oscillator substitution has analytic coefficients at the positive threshold time. If its shift-four harmonic is zero at the threshold, analyticity implies either that it vanishes identically nearby or that it is nonzero throughout some punctured right neighborhood. In the identically zero case there are only the two unit roots, so the shift-two harmonic is nonzero. Shrink the right neighborhood and choose a compact interval \(I\) contained in it. The bandwidth is constant on \(I\), and the extreme harmonic has a uniform positive lower bound in modulus. The unit roots are simple and distinct and, for \(m=2\), the two nonunit roots consist of a simple growing root \(g\), \(|g|>1\), and its reciprocal conjugate. Root separations and the gaps of the nonunit moduli from one are uniform on \(I\).

In a finite projective chart around the double direction, the simple discriminant crossing gives canonical real slopes of the form
\[
 y_\pm(t)=r(t)\pm\sqrt{\Delta(t)},
 \qquad \Delta(t_c)=0,\qquad \dot\Delta(t_c)>0,
\]
where \(t_c=\sqrt{X_1}/N_{\rm wave}\), and \(r,\Delta\) are smooth. To see this, factor the canonical quartic polynomial into the quadratic of the merging pair and its nonvanishing complementary quadratic. The coefficients are smooth by the separation of root groups, and the discriminant of the merging quadratic has a simple zero. A constant quadrature rotation may be used for this slope calculation if the double direction is vertical. The angles in the original chart differ only by a constant shift in \(\theta\). Locally lift the unit root angles to smooth real functions \(\theta_\pm(t)=2\arctan y_\pm(t)\), up to that constant shift. Their difference is a nonzero constant times \(\sqrt{t-t_c}\) to leading order, with derivative of order \((t-t_c)^{-1/2}\). Thus the derivative of their difference has no zero sufficiently near the threshold. Choose \(I\) in that neighborhood, so
\[
 \inf_{t\in I}|(\theta_+-\theta_-)'(t)|>0.
\]
Label the unit roots below by \(\rho_o=e^{i\theta_o}\) and \(\rho_i=e^{i\theta_i}\), using their outgoing and incoming flux orientation. Their angular gap satisfies the same derivative bound.

## A uniform discrete tail lemma

Fix a spectral parameter \(z\), including \(z=0\) for boundary references. At every sufficiently large \(k\), where the extreme coefficient is nonzero, the equation \((J(t)-z)u=0\) is equivalent to a \(2m\)-dimensional companion transfer system. After dividing the recurrence by \(k^2\), its transfer matrix has an expansion in powers of \(k^{-1}\) with leading companion matrix whose eigenvalues are the roots of \(\rho^mP_t(\rho)\). These eigenvalues have the uniform simple-root separation just described. Choose smooth companion eigenvectors on \(I\), normalized consistently with scalar solutions having leading amplitude one. The matrix of eigenvectors and its inverse are uniformly bounded.

The leading scalar branch at a root \(\rho\) is
\[
 u_\rho(k)=\rho^k k^{\gamma_\rho}(1+O(k^{-1})),\qquad
 \gamma_\rho=-\frac{Q_t(\rho)}{\rho P_t'(\rho)}.
\]
Its exponent follows by balancing the coefficient of order \(k\) relative to the scalar factor. Indeed expansion of \((k+j)^{\gamma_\rho}/k^{\gamma_\rho}\) gives \(\gamma_\rho j/k\), which yields \(Q_t(\rho)+\gamma_\rho\rho P_t'(\rho)=0\). The parameter \(z\) enters only at order \(k^{-2}\) in the normalized recurrence. Both the leading amplitude and this exponent are consequently independent of \(z\). For \(|\rho|=1\), matrix symmetry gives
\[
 \beta_{-j}=\overline{\beta_j}-2j\overline{\alpha_j},
 \qquad
 Q_t(\rho)-\overline{Q_t(\rho)}=2\rho P_t'(\rho).
\]
Since \(\rho P_t'(\rho)=-ip_t'(\theta)\) for \(\rho=e^{i\theta}\), it follows that \(\gamma_\rho=-1+i\mu_\rho\), with the real smooth coefficient
\[
 \mu_\rho=-\frac{\operatorname{Re}Q_t(\rho)}{p_t'(\theta)}.
\]

Here is a parameter-uniform construction of the exact branches. In the fixed companion layout, for branch \(j\) seek an approximate vector column \(\rho_j^k k^{\gamma_j}(v_j+\sum_{\ell=1}^a v_{j,\ell}k^{-\ell})\), with \(v_j\) its normalized constant eigenvector. The formal recursion at order \(k^{-1}\) determines \(\gamma_j\) from the diagonal equation and determines the off-column entries of \(v_{j,1}\) by the nonzero eigenvalue differences. At subsequent powers the same differences solve the off-column entries, and the diagonal entry of the preceding correction is determined by the nonzero inverse-power forward-difference coefficient. Thus one can arrange residuals of arbitrarily high inverse-power order with coefficients smooth in \(t\) and uniform bounds. The combined normalized vector-factor matrix of all branches is invertible at large \(k\), with uniformly bounded inverse. Transforming by that matrix reduces the exact transfer equation to the diagonal scalar transfers
\[
 d_j(k)=\rho_j(1+1/k)^{\gamma_j}
\]
plus a matrix residual \(O(k^{-a})\) for any prescribed finite \(a\), after taking enough approximation terms.

For an exact column with target scalar factor \(\rho_j^k k^{\gamma_j}\), divide its transformed unknown by this factor and solve for the \(j\)-th standard basis vector plus an error. The propagator for the diagonal difference from branch \(i\) is the ratio
\[
 \left(\frac{\rho_i}{\rho_j}\right)^{k-l}
 \left(\frac{k}{l}\right)^{\gamma_i-\gamma_j}
\]
between indices \(l\) and \(k\). For ratios of moduli less than one use forward summation from a fixed large index. For ratios greater than one use backward summation from infinity. At equal moduli use backward summation as well. The only equal-modulus distinct pairs are the unit roots, whose exponents have the same real part \(-1\). The resulting kernels are bounded in that summation direction. For the other pairs the uniform exponential modulus separation absorbs the bounded polynomial factors. Acting on a residual of order \(l^{-a}\), these kernels have norm \(O(K_0^{1-a})\) in the bounded-error space on \(k\ge K_0\), for \(a>1\). The errors are \(O(k^{1-a})\), using exponential decay of the early part of the forward sums. Taking \(K_0\) large and \(a\) sufficiently large gives a contraction. The exact normalized column factors are therefore \(v_j+O(k^{-1})\), or have higher remainder order after retaining further formal terms, uniformly on \(I\). The contractions and all their kernels are continuous in \(t\) on compact index blocks, and uniform convergence of their defining sums gives continuity of the exact solutions at each fixed index. Their normalized columns remain an invertible fundamental family at sufficiently large \(k\).

This construction applies at zero energy and at every fixed nonreal \(z\). It yields the common parameter-uniform branch estimates needed both for boundary reference vectors and for the finite-wall elimination. In particular their successive-entry ratios are \(\rho_j+O(k^{-1})\), uniformly on \(I\).

## Boundary trace, its sign, and self-adjoint phases

The maximal and minimal domains of the closed parity expression have quotient dimension two. This follows from the established full deficiency count and the pairing with the two independent unit-root cutoffs on each parity sector. To specify the orientation, take the Hilbert inner product antilinear in its first variable. For the equation \(i\dot u=J(t)u\), the derivative of the partial squared norm through index \(K\) has contribution
\[
 2\operatorname{Im}
 \sum_{\substack{k\le K\\k+j>K}}\overline{u_k}A_j(t,k)u_{k+j}
\]
from the escaping edges. A normalized leading unit branch \(c\,\rho^k k^{-1+i\mu}\) contributes in the limit
\[
 2|c|^2\operatorname{Im}\sum_{j>0}j\alpha_j\rho^j
       =-|c|^2p_t'(\theta).
\]
The two derivatives \(p_t'\) at the unit roots have opposite signs, since the real angular function has exactly two simple zeros. Choose the outgoing root \(\rho_o\) with \(p_t'(\theta_o)>0\) and the incoming root \(\rho_i\) with \(p_t'(\theta_i)<0\). For the normalized boundary coefficients put \(b_j=\sqrt{|p_t'(\theta_j)|}\,c_j\). Crossed terms of distinct roots vanish in the Green pairing, since their leading sum of edge terms is the divided difference of \(P_t\), evaluated at two roots. The decaying solution has zero pairing against square-summable tails.

In particular the Green form on the maximal domain gives
\[
 2\operatorname{Im}\langle u,J_{\max}(t)u\rangle
       =|b_i(u)|^2-|b_o(u)|^2 .
\]
This identity extends beyond homogeneous tails by the quotient description. Namely cutoff zero-energy unit-root references have nondegenerate diagonal Green entries of opposite signs. Each parity contributes at least two boundary dimensions, accounting for the entire quotient dimension four of both parities together. Their classes form a basis of the parity quotient. The kernel of the two boundary coordinates is exactly the minimal domain, and the Green form vanishes on every pairing with a minimal-domain vector. Thus the identity holds on all maximal-domain vectors, by writing a vector as its linear combination of references plus a minimal-domain vector. This also fixes the coefficient convention irrespective of lower-order changes to the asymptotic tails.

Each self-adjoint phase extension, denoted \(J_w(t)\), is specified by the maximal isotropic line
\[
 b_i=w b_o,\qquad |w|=1.
\]
The two boundary coefficients are read from Green pairings with the corresponding cutoff zero-energy branches. These references depend continuously on \(t\) in \(\ell^2\): their exact unit-root tails have the uniform \(Ck^{-1}\) bound and are continuous at each finite index. Their maximal images are finitely supported in a fixed block near the cutoff used to create the references and continuous in \(\ell^2\). Normalize them by the square root of the corresponding flux magnitude. The reference for the line \(b_i=w b_o\) is then the normalized outgoing reference plus \(w\) times the normalized incoming one. It depends continuously on \((t,w)\) together with its maximal image.

This proves joint strong-resolvent continuity of \(J_w(t)\) on \(I\times S^1\). Indeed finite sequences together with that line reference form a graph core of the specified self-adjoint extension. Along parameters \((t_j,w_j)\to(t,w)\), retain the same finite vectors and use the moving line reference. Each resulting core approximant converges together with its operator image. The self-adjoint resolvent bound \(1/|\operatorname{Im}z|\) then proves strong-resolvent convergence by testing on the dense image of this graph core under \(J_w(t)-z\). This argument accommodates the moving domains.

## Uniform approximation by the actual hard occupation wall

Let \(J_K(t)\) be the restriction to parity indices \(0,\ldots,K\), extended by zero on the exterior sequence space. Write \(M=K+1\). In the width-two case its tail wall equations are \(u_M=u_{M+1}=0\). Use the exact growing solution \(u_g\) at the chosen spectral parameter to eliminate its coefficient, through the combination
\[
 u_{M+1}-\frac{u_g(M+1)}{u_g(M)}u_M .
\]
The growing branch is nonzero at these large indices by its uniform asymptotic normalization. The resulting coefficient of the decaying solution is exponentially small relative to those of the unit branches. The two surviving leading unit coefficients, in flux-normalized trace coordinates, induce the phase
\[
 w_K(t)
  =-\sqrt{\frac{|p_t'(\theta_i)|}{|p_t'(\theta_o)|}}\,
       \frac{\rho_o-g}{\rho_i-g}
       \left(\frac{\rho_o}{\rho_i}\right)^M
                 M^{i(\mu_o-\mu_i)} .
\]
The difference from the exact eliminated row, after normalization by the magnitude of a unit coefficient, is \(O(M^{-1})\) on bounded tail coefficients, plus the uniformly exponentially decaying contribution. This estimate follows from the uniform branch and successive-entry ratio bounds of the discrete lemma. It holds for each fixed nonreal \(z\) and the displayed leading phase is independent of \(z\).

The prefactor of the powers is unit modulus. Factoring \(\rho^2P_t(\rho)\) over its two unit roots, growing root and reciprocal conjugate gives
\[
 |p_t'(\theta_j)|=|\alpha_2|\,|\rho_o-\rho_i|\,
                        |\rho_j-g|^2/|g|,\qquad j=o,i,
\]
using \(|\rho_j-1/\overline g|=|\rho_j-g|/|g|\). In width one, the only terminal equation is \(u_M=0\), and the phase formula holds with the growing-root ratio omitted. The two flux magnitudes are then equal, so the phase is also unit modulus. Thus in both cases
\[
 w_K(t)=C(t)e^{iM(\theta_o(t)-\theta_i(t))}
                      M^{i(\mu_o(t)-\mu_i(t))},
 \qquad |C(t)|=1,
\]
with smooth coefficients on \(I\).

For every fixed \(z\notin\mathbb R\) and source \(f\in\ell^2\), we claim that
\[
 \sup_{t\in I}\big\|(J_K(t)-z)^{-1}f
                  -(J_{w_K(t)}(t)-z)^{-1}f\big\|
       \longrightarrow0.
\]
First take \(f\) finitely supported. Suppose the convergence fails and choose a sequence of parameters \(t_K\in I\) witnessing failure. After extracting a subsequence, \(t_K\to t_*\) and \(w_K(t_K)\to w_*\). The finite resolvent vectors are uniformly bounded by \(\|f\|/|\operatorname{Im}z|\). A fixed consecutive block of \(2m\) entries, chosen beyond the support of the source and above any finite-index vanishing of an extreme coefficient, identifies the tail mode coefficients through the exact fundamental family. The inverses of these block matrices are uniformly bounded near \(t_*\) by the distinct-root construction and continuity. In particular the tail coefficients of all these resolvent vectors are bounded.

Take a weak cluster point of the vectors. It solves the full maximal equation \((J_{\max}(t_*)-z)u=f\) since the finite matrix action on every finitely supported test stabilizes in the tail cutoff and is continuous in parameter. The fixed block of entries converges, so the limiting tail coefficients are those of this weak limit in the exact basis at \(t_*\). Its growing branch is excluded by square summability. The boundary coordinates of its nonreal-energy tail are the leading coefficients in the zero-energy flux normalization. The subleading unit-root terms and exponentially decaying branch vanish in the edge Green pairing, which contains a fixed number of terms of order at most $k^2$ times products of tail entries. The uniform eliminated wall row also imposes \(b_i=w_* b_o\) on the limiting coefficients. Its decaying contribution tends to zero, and its unit-branch phase tends to \(w_*\). Thus the weak limit is the unique resolvent vector of \(J_{w_*}(t_*)\). The self-adjoint imaginary-part resolvent identity \(\operatorname{Im}\langle f,u_K\rangle=\operatorname{Im}(z)\|u_K\|^2\) yields convergence of norms, hence strong convergence to this vector. Joint strong-resolvent continuity of the moving phase extensions gives that same strong limit for \((J_{w_K(t_K)}(t_K)-z)^{-1}f\). This contradicts the proposed failure. Density and the uniform resolvent bound extend the claim to all \(f\). The argument applies to each of the two parity sectors.

## The Haar phase average

Let \(z\) lie in the upper half-plane and fix a parity and time. The extension \(J_{\rm out}(t)\) with domain specified by \(b_i=0\) has nonpositive imaginary expectation by the Green sign calculated above. It is maximal dissipative, as can be verified directly. Let \(h_z\) be a nonzero defect vector in \(\ker(J_{\max}(t)-z)\). Such a vector exists and spans this kernel because the parity deficiency index is one. The Green identity gives
\[
 |b_i(h_z)|^2-|b_o(h_z)|^2
        =2\operatorname{Im}(z)\|h_z\|^2>0.
\]
Normalize \(h_z\) so \(b_i(h_z)=1\), and put \(\kappa_z=b_o(h_z)\), so \(|\kappa_z|<1\). Starting with the full resolvent equation solved in any self-adjoint phase extension, subtract a multiple of \(h_z\) to impose \(b_i=0\). This supplies a solution of the outgoing resolvent equation for every source \(f\). The solution is unique, since no nonzero defect vector can have \(b_i=0\). The dissipative expectation also gives the inverse norm bound \(1/\operatorname{Im}z\), by the Cauchy-Schwarz inequality applied to \((J_{\rm out}-z)u\). Surjectivity in the upper half-plane makes the closed dissipative extension maximal dissipative.

Write this outgoing resolvent solution as \(u_{\rm out}=(J_{\rm out}-z)^{-1}f\). The solution in phase \(w\) differs from it by a multiple of \(h_z\). Its boundary condition \(b_i=w b_o\) solves that coefficient explicitly:
\[
 (J_w-z)^{-1}f
   =u_{\rm out}
        +\frac{w\,b_o(u_{\rm out})}{1-w\kappa_z}h_z .
\]
For \(|w|=1\) the fraction has the uniformly convergent geometric series \(w\sum_{j\ge0}(w\kappa_z)^j\). Its normalized Haar average on the circle is zero. Consequently the operator phase average, interpreted on each vector, is exactly
\[
 \int_{S^1}(J_w(t)-z)^{-1}\,dw=(J_{\rm out}(t)-z)^{-1},
                 \qquad \operatorname{Im}z>0 .
\]
Here \(dw\) denotes normalized Haar measure. The vector integral exists by joint strong-resolvent continuity and uniform bounds. In the lower half-plane take adjoints of this equality, obtaining the resolvent of \(J_{\rm out}(t)^*\). The latter is the incoming extension with \(b_o=0\), since the boundary Green pairing with every outgoing line vector vanishes exactly for this adjoint condition. Thus the selection of a one-way trace distinguishes the two signs of the spectral half-plane.

## Temporal averaging of the frozen wall

Fix a compact interval \(I\) as above, a spectral parameter \(z\notin\mathbb R\), vectors \(\phi,\psi\) in a parity Hilbert space and a time weight \(g\in L^1(I)\). By the uniform cutoff comparison, it is enough to average the continuous function
\[
 F(t,w)=\langle\phi,(J_w(t)-z)^{-1}\psi\rangle
\]
at \(w=w_K(t)\). Since \(F\) is continuous on the compact \(I\times S^1\), Fejér trigonometric approximation in \(w\) yields uniform approximations by finite sums \(\sum_{\ell}a_\ell(t)w^\ell\), with continuous coefficients \(a_\ell(t)\). The zero coefficient is the Haar phase average. The approximation is uniform also in \(t\), by uniform continuity on the compact product and the usual Fejér approximate identity on the circle.

For any fixed nonzero integer \(\ell\), the factor sampled along the occupation wall is
\[
 w_K(t)^\ell=C(t)^\ell
 \exp\!\left(i\ell[M(\theta_o-\theta_i)(t)
                    +(\mu_o-\mu_i)(t)\log M]\right).
\]
The derivative of the phase in this expression has magnitude bounded below by \(c_\ell M\) for all sufficiently large \(M\), uniformly on \(I\), because the angular-gap derivative is bounded away from zero. Its second derivative is \(O_\ell(M)\), since all the coefficient functions are smooth on \(I\). For smooth integrable amplitudes, integration by parts bounds its oscillatory integral by \(O(M^{-1})\), including the finite boundary terms. For the amplitude \(g(t)a_\ell(t)C(t)^\ell\in L^1(I)\), approximate it in \(L^1\) by smooth functions and use the unit-modulus oscillatory factor. The integral still tends to zero. Hence every nonzero trigonometric mode vanishes in the time-weighted limit. Uniform approximation of \(F\) proves
\[
 \lim_{K\to\infty}\int_I g(t)
       \langle\phi,(J_K(t)-z)^{-1}\psi\rangle\,dt
   =
 \int_I g(t)\int_{S^1}
       \langle\phi,(J_w(t)-z)^{-1}\psi\rangle\,dw\,dt .
\]
The cutoff approximation error contributes a quantity tending to zero by its uniform estimate. By the Haar computation, for \(\operatorname{Im}z>0\) the right hand side is
\[
 \int_I g(t)\langle\phi,(J_{\rm out}(t)-z)^{-1}\psi\rangle\,dt.
\]
For \(\operatorname{Im}z<0\) replace \(J_{\rm out}\) by its adjoint. All integrands are bounded and measurable, in particular by the continuous Haar average and the self-adjoint resolvent bound.

Both parity sectors obey the same conclusion, with their respective boundary references. In a total hard occupation cutoff the two terminal parity indices differ by at most one and both tend to infinity. Since the temporal convergence on each parity holds for the full cutoff sequence, their direct sum gives the assertion on the full oscillator Hilbert space.

The result identifies one-way boundary conditions through the temporal average of the actual frozen hard occupation resolvents. It does not assert convergence of instantaneous resolvents at individual times, whose autonomous subsequence phase dependence remains. Time-ordered propagation involves a separate two-time evolution problem. In particular, the present phase averaging does not establish absorbing propagation, norm loss, or uniqueness for the actual nonautonomous fourth-order Galerkin dynamics. [Joint weak Galerkin framework](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

## Replay

Run `python3 ch39-radiation-frozen-resolvent-average.py` with NumPy and SciPy. Set `--nodes 512` to refine the time quadrature. The fixture uses the actual radiation quartic coefficients, $N_{\rm wave}=1$, the canonical overall quartic coefficient $K=1/2$ in the normalization of the relative-logarithmic-phase calculation, and the free oscillator frequency $1/\sqrt3$. It integrates the lowest basis-state diagonal resolvent in each parity sector at $z=10i$ over $0.3325\le t\le0.3345$, with normalized uniform time weight.

The hard cutoff uses all five exact Wick bands. The outgoing comparison has an extrapolation at the two omitted parity indices using the leading outgoing and exponentially decaying roots, including their inverse-occupation powers. This is a finite approximation of the outgoing resolvent. Its time average changes by less than $2\times10^{-5}$ between parity cutoffs 60000 and 100000. At a hard parity cutoff of 65536, the discrepancies from that reference are approximately $9.22\times10^{-5}$ and $1.64\times10^{-4}$ respectively. The analytic proof gives the infinite-cutoff convergence for arbitrary fixed vectors and integrable time weights. The numerical check gives finite-resolution evidence for these particular parameters.
