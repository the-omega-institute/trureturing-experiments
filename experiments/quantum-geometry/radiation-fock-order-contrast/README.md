# Fock representation and order contrast for late radiation readings

Use the joint late-time and spatial-volume limit for the prescribed homogeneous radiation response on cubic coordinate tori. The ratio is \(r=\lim T^{1/4}/\sqrt{\mathcal V}\). Take \(0<r<\infty\) and nonzero nonnegative switches \(\chi_j\) of compact support in proper-time offsets. Define \(\phi_j(t)=e^{-p_*t}\chi_j(t)\), with the same Fourier convention \(\widehat\phi(k)=\int e^{-ikt}\phi(t)\,dt\) for every switch. The common radial measure \(d\nu(k)=c k^2\,dk\) on \(k>0\) and the positive constant \(b_0\) are those of the late-volume limit, so \(c=(2A)^{3/2}b_0^2/(16\pi^2)\). That limit supplies the ordered vacuum characteristic function for any finite sequence of these switches and real characteristic parameters. [Late-volume transition, equations (1)–(4)](https://github.com/the-omega-institute/trureturing-experiments/blob/3331dcaa570234457e894e4bf813de1d59b7499f/experiments/quantum-geometry/radiation-late-volume-transition/README.md)

## One vacuum representation for the ordered limit

On the bosonic Fock space over \(\mathcal H=L^2(d\nu)\), take
\[
 \beta_j=4b_0\int\phi_j,\qquad
 \lambda_j(k)=r\beta_j k,\qquad
 g_j(k)=\sqrt{2}\,\overline{\widehat\phi_j(k)},\qquad
 v_j=g_j/\lambda_j .
\]
The inner product is conjugate-linear in its first argument. The vectors \(v_j\) belong to \(\mathcal H\) because the \(k^2\) radial factor cancels the \(k^{-2}\) at zero, and the Fourier transforms decrease rapidly at infinity. Both \(g_j\in\mathcal H\) and \(\int\lambda_j|v_j|^2d\nu<\infty\). Write \(W\) for the Weyl representation with \(W(v)\Omega=e^{-\|v\|^2/2}\operatorname{Exp}(v)\). Define the self-adjoint centered observable
\[
 Q_j=W(-v_j)d\Gamma(\lambda_j)W(v_j)-E_j,\qquad
 E_j=\langle v_j,\lambda_j v_j\rangle .
\]
Here \(d\Gamma(\lambda_j)\) acts on the \(n\)-particle sector by multiplication by \(\sum_{m=1}^n\lambda_j(k_m)\). The conjugation fixes the operator domain. On the vacuum \(Q_j\Omega=g_j\) in the one-particle sector. One way to obtain this identity is to differentiate the following unitary expression on \(\Omega\).

For \(R_j=e^{is_j\lambda_j}\) acting by multiplication, the exponential is
\[
 U_j=e^{is_jQ_j}
 =e^{-is_jE_j+i\,\operatorname{Im}\langle v_j,R_jv_j\rangle}
      W(w_j)\Gamma(R_j),\qquad w_j=(R_j-I)v_j .
\]
Indeed \(\Gamma(R)W(v)=W(Rv)\Gamma(R)\) and \(W(u)W(v)=e^{-i\operatorname{Im}\langle u,v\rangle}W(u+v)\). These follow from the action \(W(u)\operatorname{Exp}(f)=e^{-\|u\|^2/2-\langle u,f\rangle}\operatorname{Exp}(f+u)\). The product has displacement \(\sum_j R_1\cdots R_{j-1}w_j\). Its vacuum exponential has diagonal terms \(\int |v_j|^2(R_j-1-is_j\lambda_j)d\nu\) and cross terms \(-\langle w_i,R_i\cdots R_{j-1}w_j\rangle\) for \(i<j\). Since \(\overline{(R_i-1)}R_i=1-R_i\), the cross terms are
\[
 2\int\widehat\phi_i\overline{\widehat\phi_j}\,
     \frac{R_i-1}{\lambda_i}\frac{R_j-1}{\lambda_j}
     \,R_{i+1}\cdots R_{j-1}\,d\nu .
\]
This reproduces every limiting ordered vacuum product, including repeated switches and negative characteristic parameters. The diagonal terms give each centered compound-Poisson marginal. [Displaced gauge operators in bosonic Fock space, Bouten, van Handel and James](https://arxiv.org/abs/math/0601741)

## The four-pulse interference contrast

For two switches, let \(\mathcal I_r=|\langle\Omega,U_1U_2U_1^*U_2^*\Omega\rangle|\). This is also the absolute inner product of \(U_1U_2\Omega\) and \(U_2U_1\Omega\), since the two relative products have displacements that differ by a rotation. The one-particle rotations commute. The displacement of the group commutator is therefore
\[
 z=w_1+R_1w_2-R_2w_1-w_2
   =(R_1-I)(R_2-I)(v_2-v_1),
 \qquad
 \mathcal I_r=e^{-\|z\|^2/2}.
\]
In particular, a vanishing pulse parameter or identical normalized profiles \(\phi_1/\int\phi_1=\phi_2/\int\phi_2\) gives \(\mathcal I_r=1\). For two nonzero pulse parameters each factor \(R_j-I\) vanishes only on a discrete set of \(k\). Equality in the contrast hence implies \(v_1=v_2\) almost everywhere. Reality of the profiles extends the resulting Fourier equality to negative \(k\), and Fourier uniqueness gives identical normalized profiles. Distinct normalized profiles, including any pair with disjoint supports, yield \(\mathcal I_r<1\) at every finite positive ratio.

## Exact dependence on the volume ratio

Let \(A_j=s_j\beta_j\), and define the real compact profile \(h=\sqrt{2}(\phi_2/\beta_2-\phi_1/\beta_1)\). Set
\[
 B(x)=c\int_0^\infty\cos(kx)|\widehat h(k)|^2\,dk
      =\pi c\int_{\mathbb R}h(t)h(t+x)\,dt .
\]
Plancherel gives the second formula. In particular \(B\) vanishes when \(|x|\) exceeds the diameter of the support of \(h\). Since \(v_2-v_1=\overline{\widehat h}/(rk)\), expansion of the product of the two squared absolute phase differences yields
\[
 -r^2\log\mathcal I_r
   =2B(0)-2B(rA_1)-2B(rA_2)
            +B(r(A_1-A_2))+B(r(A_1+A_2)).
\]
For fixed nonzero \(A_1,A_2\), the large-ratio coefficient is exactly \(2B(0)\) when \(|A_1|\ne |A_2|\) and exactly \(3B(0)\) when \(|A_1|=|A_2|\), once every nonzero argument clears the support of \(B\). Near resonance, if \(A_1\) and \(A_2\) tend to nonzero limits with \(r(A_1-\sigma A_2)\to x\), where \(\sigma=1\) or \(-1\), the coefficient tends to \(2B(0)+B(x)\). The switches remain fixed and only the characteristic parameters vary in this crossover.

At small positive ratio,
\[
 -\log\mathcal I_r
    =\frac{r^2 A_1^2 A_2^2}{2}\,
           c\int_0^\infty k^4|\widehat h(k)|^2\,dk + O(r^4)
    =\frac{r^2 A_1^2 A_2^2}{2}\,\pi c
                  \int_{\mathbb R}|h''(t)|^2\,dt + O(r^4).
\]
Taylor expansion with the integrable sixth moment bounds the remainder. Thus the interference magnitude approaches one at both ends, with an \(r^2\) loss at small \(r\) and an \(r^{-2}\) loss at large \(r\). The large-ratio fixed-parameter resonance changes the leading coefficient by a factor of \(3/2\) when \(h\) is nonzero. The formula applies to the limiting vacuum observables with independent fixed switches in the prescribed radiation model.

## Two nonproportional profiles generate the radial limit algebra

Fix \(0<r<\infty\), and let \(\mathcal M\) be the von Neumann algebra generated by all \(U_1(s),U_2(s)\), \(s\in\mathbb R\). If the normalized profiles coincide, the common displacement conjugates both operator groups to multipliers generated by \(d\Gamma(k)\), up to scalar factors. In that case \(\mathcal M\) is abelian. For every pair of distinct normalized profiles, \(\mathcal M=B(\Gamma_s(\mathcal H))\) on the radial Fock space.

To prove the second case, fix \(s_2\ne0\). The group commutator gives \(W(z(\varepsilon,s_2))\in\mathcal M\) after dividing by its scalar phase. The strong derivative of the displacement in \(\mathcal H\) is
\[
 z_0=i\lambda_1(R_2-I)(v_2-v_1).
\]
The bound \(|(e^{i\varepsilon\lambda_1}-1)/\varepsilon|\le\lambda_1\) and \(\lambda_1(v_2-v_1)\in\mathcal H\) give the derivative by dominated convergence. Taking the \(n\)-th power of \(W(z(t/n,s_2))\), then using strong continuity in the displacement, gives \(W(tz_0)\in\mathcal M\) for every real \(t\). Conjugation by \(U_1(a)\) gives \(W(te^{ia\lambda_1}z_0)\) up to scalar. The nontrivial Fourier difference is entire by compact support, so its real zeros are isolated. The other factors in \(z_0\) vanish at most on a countable set on \(k>0\). Hence \(z_0\) is nonzero almost everywhere.

The real span of \(e^{ia\lambda_1}z_0\), \(a\in\mathbb R\), is dense in \(\mathcal H\). If \(f\) is real-orthogonal to it, push the finite complex measure \(\overline f z_0\,d\nu\) forward by \(k\mapsto \lambda_1(k)\), obtaining \(\mu\) supported on the positive half-line with no mass at zero. Its Fourier transform has zero real part. Hence the Fourier transform of \(\mu+\mu^\sharp\) is zero, where \(\mu^\sharp(E)=\overline{\mu(-E)}\). Fourier uniqueness and the disjoint half-lines give \(\mu=0\). The linear frequency map is injective, so \(f=0\). The Weyl product and strong continuity now give all \(W(f)\). Their Fock representation is irreducible. Indeed an operator commuting with them has constant diagonal expectation on normalized exponential vectors. Subtracting that constant times the identity leaves zero diagonal matrix coefficients on all exponential vectors. The power series in the complex coordinates and their conjugates on every finite-dimensional one-particle subspace forces all matrix coefficients there to vanish. Density of the exponential vectors yields the claim. This algebra and the vacuum-representation statement refer to the radial joint limit.

## Replay

The companion compares the Fock composition law with the ordered characteristic exponent on a finite momentum quadrature. It also compares independent momentum and proper-time integrals for compact translated profiles, including exact resonance, near resonance, the small-ratio coefficient and a degenerate pulse. A finite-frequency replay reconstructs a complex target from a real combination of rotated displacements. The replay uses compact splines with elementary Fourier transforms, and all analytic integrals in the derivation remain valid for the fixtures.

~~~sh
python3 -B ch39-radiation-fock-order-contrast.py
~~~
