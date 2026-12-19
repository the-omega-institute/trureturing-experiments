# Equality of the configuration and occupation boundary fluxes

Consider the single-standing-mode marked ADM radiation quartic and its unique real hard occupation-Galerkin limit. Work in the fixed curvature oscillator chart, with the analytic time and scalar phase of the positive-drift construction. The outgoing evolution result constructs the real weak limit on every compact strictly postcritical interval through real canonical transformations and a common maximal dissipative domain. It gives the full composition law across the first threshold and identifies the loss of squared norm with an outgoing configuration-space boundary coefficient. The earlier occupation analysis instead bounds the incoming and outgoing time-dependent occupation distributions by the dissipation measure. [Outgoing evolution](https://github.com/the-omega-institute/trureturing-experiments/issues/2492) · [Dynamic boundary distributions](https://github.com/the-omega-institute/trureturing-experiments/issues/2463) · [Shell flux reconstruction](https://github.com/the-omega-institute/trureturing-experiments/issues/2467) · [One-way occupation trace](https://github.com/the-omega-institute/trureturing-experiments/issues/2486)

We prove their exact equality for every Hilbert-space input. For the dense class of graph-domain sources of the outgoing construction, the real trajectory has a configuration power-law chirp plus an oscillator-graph-bounded remainder. An exact Hermite coefficient calculation converts the chirp into its moving occupation characteristic, including its complex normalization. The corresponding quadratic shell mass saturates the outgoing occupation flux on such sources. Continuity of the linear boundary maps extends the equality of flux densities to every initial Hilbert vector.

## Normalized Hermite transform of a dynamic chirp

Let \(D=-i\partial_q\), \({\cal N}\) be the harmonic oscillator number operator and \(W=1+{\cal N}\). Use the real normalized Hermite eigenfunctions
\[
 h_n(q)=\frac{H_n(q)e^{-q^2/2}}{\pi^{1/4}\sqrt{2^n n!}} .
\]
In parity \(\varepsilon=0,1\), set \(n=2k+\varepsilon\). For a fixed initial smooth even cutoff \(\chi\) vanishing near zero and one at large \(|q|\), consider
\[
 \phi_{\varepsilon,y,\mu}(q)=\chi(q)(\operatorname{sgn}q)^\varepsilon
             |q|^{-3/2+i\mu}e^{iyq^2/2}
\]
with real \(y,\mu\) ranging in a fixed compact set. We compute its leading occupation coefficient modulo \(D(W)\).

Define
\[
 a=\frac34+\frac{\varepsilon}{2}-\frac{i\mu}{2},
 \qquad h=\varepsilon+\frac12,\qquad
 \Phi_{\varepsilon,y,\mu}(q)
     =q^\varepsilon(1+q^2)^{-a}e^{iyq^2/2}.
\]
The smooth model differs from \(\phi_{\varepsilon,y,\mu}\) by a uniformly bounded element of \(D(W)\). On the tail the difference has size \(O(|q|^{-7/2})\); applying up to two derivatives introduces at most two powers of \(|q|\) from the quadratic phase. Thus the difference, its second derivative and its product with \(q^2\) are square integrable, with uniform bounds on the compact parameter set. At finite \(q\) both functions are smooth. This proves the graph-domain assertion, for example by spatial cutoff approximation in the oscillator graph norm.

For \(\alpha=\varepsilon-1/2\) the even and odd Hermite identities give
\[
 h_{2k+\varepsilon}(q)
  =(-1)^k\sqrt{\frac{k!}{\Gamma(k+h)}}\,
            q^\varepsilon e^{-q^2/2}L_k^{h-1}(q^2).
\]
The normalization follows either by the Hermite–Laguerre relation and the duplication formula or by their \(L^2\) orthogonality. Use the Gamma integral
\[
 (1+q^2)^{-a}=\frac1{\Gamma(a)}
                     \int_0^\infty s^{a-1}e^{-s}e^{-sq^2}\,ds .
\]
It converges as a Bochner integral in \(L^2(dq)\) after multiplication by \(q^\varepsilon e^{iyq^2/2}\). Indeed the \(L^2\) norm of \(q^\varepsilon e^{-s q^2}\) grows as \(s^{-\varepsilon/2-1/4}\) near zero, leaving the integrable power \(s^{-1/2}\) with the Gamma factor; the large-\(s\) exponential provides integrability.

For \(b(s)=s+(1-iy)/2\), applying the Laguerre Laplace integral gives
\[
 \begin{split}
 \langle h_{2k+\varepsilon},\Phi_{\varepsilon,y,\mu}\rangle
  &=\frac{\sqrt{\Gamma(k+h)/k!}}{\Gamma(a)}
      \int_0^\infty s^{a-1}e^{-s}b(s)^{-h}\rho(s)^k\,ds,\\
 \rho(s)&=\frac{1-b(s)}{b(s)} .
 \end{split}
\tag{1}
\]
In the scalar integral the two parity factors are even, the substitution \(x=q^2\) gives \(x^{h-1}\,dx\) including the two ends, and
\[
 \int_0^\infty x^{h-1}e^{-b x}L_k^{h-1}(x)\,dx
   =\frac{\Gamma(k+h)}{k!}\frac{(b-1)^k}{b^{k+h}},
 \qquad \operatorname{Re}b>0 .
\]
This last identity follows by differentiating the polynomial Laguerre representation or integrating its generating function; the \((-1)^k\) from the real Hermite basis converts \((b-1)^k\) to \((1-b)^k\) in (1).

Put
\[
 b_0=(1-iy)/2,\quad
 \rho_0=(1+iy)/(1-iy),\quad
 L=\frac4{1+y^2}.
\]
The local analytic logarithm satisfies
\[
 \log(\rho(s)/\rho_0)=-Ls+O(s^2).
\]
The derivative follows by adding the two logarithmic derivatives \(-1/(1-b_0)-1/b_0\). All bounds are uniform on the compact set of parameters. For small fixed \(s_0>0\) we have \(\operatorname{Re}\log(\rho(s)/\rho_0)\le -c s\) for \(0\le s\le s_0\). Taylor comparison with \(\exp(-kLs)\) bounds the local error by \(Cks^2 e^{-c k s}\). The amplitude \(e^{-s}b(s)^{-h}\) differs from \(b_0^{-h}\) by \(O(s)\). Integrating these errors against \(s^{\operatorname{Re}a-1}\) gives \(O(k^{-\operatorname{Re}a-1})\), uniformly on the compact set. For \(s\ge s_0\), the exact identity
\[
 |\rho(s)|^2=1-\frac{2s}{(s+1/2)^2+y^2/4}
\]
implies \(|\rho(s)|^k\le\exp[-c k/(1+s)]\). Splitting that integral at \(s=\sqrt k\) and retaining \(e^{-s}\) proves an exponentially small \(O(e^{-c'\sqrt k})\) bound, allowing harmless fixed powers of \(k\). The leading endpoint integral on the whole half-line is \(\Gamma(a)(kL)^{-a}\), using the real logarithm of \(L>0\).

Together with the Gamma ratio asymptote \(\sqrt{\Gamma(k+h)/k!}=k^{(h-1)/2}[1+O(k^{-1})]\), this proves
\[
 \langle h_{2k+\varepsilon},\Phi_{\varepsilon,y,\mu}\rangle
    =C_\varepsilon(y,\mu)\rho_0^k k^{-1+i\mu/2}+O(k^{-2}),
 \qquad C_\varepsilon=b_0^{-h}L^{-a}.
\tag{2}
\]
All remainders have uniform constants on compact real \((y,\mu)\). Complex powers of \(b_0\) use the branch in its right half-plane. The factor \(C_\varepsilon\) is smooth and nonzero. Its modulus is particularly simple,
\[
 |C_\varepsilon(y,\mu)|^2=L^{h-2\operatorname{Re}a}
                       =\frac{1+y^2}{4}.
\tag{3}
\]
The \(O(k^{-2})\) remainder belongs uniformly to the oscillator graph domain. Adding the graph-bounded difference between \(\Phi\) and \(\phi\) shows that (2), with a uniformly \(D(W)\)-bounded remainder in place of pointwise \(O(k^{-2})\), applies to the cutoff chirp itself.

## Matching the characteristic and its dynamic phase

In the real radiation chart let \(A(t)\) have Weyl symbol \(P_{4,t}(q,\xi)+P_{2,t}(q,\xi)+g(t)\), and write \(p(t,y)=P_{4,t}(1,y)\). The outgoing configuration slope is the simple real root \(p(t,y_o)=0\) with \(p_y(t,y_o)>0\). The dynamic outgoing reference in the common-domain construction has logarithmic exponent
\[
 \mu(t)=-\frac{P_{2,t}(1,y_o)+y_o'/2}{p_y(t,y_o)} .
\]
If the fixed chart in that construction uses a constant rotation of the oscillator, each Hermite coefficient is multiplied by its corresponding constant unit phase. The parity transfer polynomial and its root acquire the same constant angular translation. We may therefore work in the rotated chart throughout the following argument and conjugate this fixed phase back at the end.

In parity \(n=2k+\varepsilon\), write the occupation row as
\[
 (A(t)u)_k=\sum_{l=-m}^{m}A_l(t,k)u_{k+l},
 \quad A_l(t,k)=\alpha_l(t)k^2+\beta_l(t)k+O(1),
\]
with real angular symbol \(\mathfrak p(t,\theta)=\sum_l\alpha_l(t)e^{il\theta}\) and subleading polynomial \(\mathfrak q(t,\rho)=\sum_l\beta_l(t)\rho^l\). The complex quadrature \(\zeta=(q+i\xi)/\sqrt2\) has polar phase \(\theta/2\). Its classical radius squared is the leading oscillator number \(n\sim 2k\). Thus the quartic row symbol is exactly
\[
 \mathfrak p(t,\theta)=16P_{4,t}(\cos(\theta/2),\sin(\theta/2)).
\]
This can also be verified term by term: the monomial \(\bar\zeta^j\zeta^{4-j}\) has row shift \(l=2-j\), its occupation factor is \(4k^2+O(k)\), and its polar phase is \(e^{il\theta}\). In a finite slope chart, \(y=\tan(\theta/2)\), giving
\[
 \mathfrak p(t,\theta)=\frac{16p(t,y)}{(1+y^2)^2},\quad
 \rho=e^{i\theta}=\frac{1+iy}{1-iy},\quad
 \mathfrak p_\theta(t,\theta)=\frac{8p_y(t,y)}{1+y^2}
                  \quad\text{at a real root}.
\tag{4}
\]
In particular the root \(\rho_o\) from (2) is exactly the outgoing unit root of the recurrence.

We also verify its subleading exponent without dropping the quartic ordering terms. For a degree-four Weyl monomial \(c_j\bar\zeta^j\zeta^{4-j}\), normal ordering of its quantization gives the quartic term \(c_j(a^\dagger)^j a^{4-j}\), a quadratic term with coefficient \(c_j j(4-j)/2\), and possibly a constant. The row at occupation \(n\) of the quartic term has the factor
\[
 \sqrt{\prod_{r=0}^{3-j}(n+4-2j-r)
                       \prod_{r=1}^{j}(n-j+r)}
 =n^2+(5-4j+j^2/2)n+O(1).
\]
The additional quadratic Weyl correction contributes \(j(4-j)n/2\). The combined factor to this order is \(n^2+(5-2j)n\). With \(l=2-j\) and \(n=2k+\varepsilon\), the degree-four Weyl part therefore satisfies
\(\beta_l^{(4)}=(\varepsilon+1/2+l)\alpha_l\). At a unit root, \(\sum_l\alpha_l\rho^l=0\) and \(\sum_l l\alpha_l\rho^l=-i\mathfrak p_\theta\). Hence its contribution to \(\operatorname{Re}\mathfrak q(t,\rho)\) is zero. The degree-two Weyl part contributes
\[
 \operatorname{Re}\mathfrak q(t,\rho)=\frac{4P_{2,t}(1,y)}{1+y^2}.
\]
The factor four is the leading squared coordinate radius \(q^2+\xi^2=4k+O(1)\). The scalar symbol affects only the bounded row term. Since \(\theta'=2y'/(1+y^2)\), the known dynamic occupation exponent is
\[
 \nu=-\frac{\operatorname{Re}\mathfrak q(t,\rho)+\theta'}
                      {\mathfrak p_\theta(t,\theta)}
    =-\frac{P_{2,t}(1,y)+y'/2}{2p_y(t,y)}=\frac{\mu}{2}.
\tag{5}
\]
This matches both the phase and the inverse-occupation exponent in (2).

## Exact outgoing trace and squared norm loss

In a compact strictly postcritical interval with fixed bandwidth and separated transfer roots, take first a source in the dense outgoing graph domain of the common-domain construction. Its real trajectory in a fixed parity can be written
\[
 u(t,q)=c_o(t)\phi_{\varepsilon,y_o(t),\mu(t)}(q)+r(t,q),
 \qquad \sup_t\|Wr(t)\|_2<\infty .
\]
Indeed the minimal-domain part has the oscillator graph estimate of that construction, which is preserved by its real affine slope and logarithmic phase transformations. Those transforms preserve \(D(W)\) because their conjugated second-order coordinate operators satisfy the corresponding graph bounds. The reference's cutoff adjustment in the original position variable is smooth with compact support. The source graph path has a uniformly bounded graph norm and a continuous trace coefficient. Applying (2) and adding its graph-bounded residual gives in occupation coordinates
\[
 u_k(t)=c_\varepsilon(t)\rho_o(t)^k k^{-1+i\nu_o(t)}
                    +e_k(t),\qquad
 c_\varepsilon(t)=C_\varepsilon(y_o(t),\mu(t))c_o(t),
 \qquad \sup_t\sum_{k\ge1} k^2|e_k(t)|^2<\infty .
\tag{6}
\]
Finite occupations can be included arbitrarily in the remainder.

For every fixed \(t\), \(k e_k(t)\to0\), and the graph bound permits dominated convergence in \(L^2_t\). Thus the local \(2m\)-entry transfer block at index \(K\), formed from \((K+r)u_{K+r}(t)\) at fixed shifts \(r\), has its outgoing leading exponential column with coefficient \(\rho_o(t)^K K^{i\nu_o(t)}c_\varepsilon(t)\) plus an error tending strongly to zero in \(L^2_t\). This uses \((K+r)^{i\nu_o}/K^{i\nu_o}=1+O(K^{-1})\) uniformly on the interval. The Vandermonde coordinate projection is uniformly bounded there. Consequently its demodulated outgoing coefficient converges strongly to \(c_\varepsilon\) in \(L^2_t\), and the incoming and nonunit coefficients vanish in the same norm after any unit-modulus demodulator.

The same expansion yields the unsmoothed squared shell saturation on this dense source class. The scaled remainder on \(K\le k\le2K\) has
\[
 K^{-1}\sum_{K\le k\le2K}\int_I k^2|e_k(t)|^2\,dt=O(K^{-1})\to0 .
\]
The bound also holds after every fixed shift and with any bounded smooth radial weight supported in this shell. Cauchy-Schwarz bounds its mixed product with the leading branch, while the leading term gives precisely the shell average of \(|c_\varepsilon(t)|^2\) with the corresponding radial weight.

By the earlier finite Green pairing formula, with antilinear-first inner product, the dynamic occupation distributions of this trajectory are
\[
 B_i=0,\qquad B_o=i\mathfrak p_\theta(t,\theta_o)c_\varepsilon(t).
\tag{7}
\]
For example the boundary commutator \([A,P_K]\) paired against the normalized dynamic branch has leading self-coefficient \(-i\mathfrak p_\theta\). Its sign reverses in the definition \(B=\langle R,u\rangle-i\partial_t\langle\varphi,u\rangle\). Formula (6) removes the other direction by the vanishing crossed-root Green coefficient. The strong local modal convergence just proved permits taking that limit without extra time smoothing.

The configuration norm balance in one parity reads
\[
 \|\psi\|^2-\|V(t,s)\psi\|^2
       =2\int_s^t p_y(r,y_o(r))|c_o(r)|^2\,dr .
\tag{8}
\]
The factor two is the sum over the two configuration ends in the normalized parity convention. Equations (3) and (4) give precisely
\(\mathfrak p_\theta |C_\varepsilon|^2=2p_y\). Thus the occupation distribution has the equality of squared fluxes
\[
 d\mu_{s,\psi}(t)
     =2p_y(t,y_o)|c_o(t)|^2\,dt
     =\frac{|B_o(t)|^2}{\mathfrak p_\theta(t,\theta_o)}\,dt .
\tag{9}
\]

To extend (7)–(9), take an arbitrary initial Hilbert vector at a strictly postcritical source. Approximate it in Hilbert norm by dense outgoing graph-domain inputs. By contraction the corresponding trajectories converge uniformly in Hilbert norm on the forward interval. The configuration trace map in (8) is linear and bounded into \(L^2(2p_y\,dt)\) by the norm identity for differences of graph paths. The occupation distributions
\[
 B_j=\langle (A-i\partial_t)\varphi_j,u\rangle
                -i\partial_t\langle\varphi_j,u\rangle
\]
depend continuously on the initial vector in \(H^{-1}\) on every compact interior time interval, since both fixed test families are continuous in Hilbert norm and the trajectories converge uniformly there. On separated compact intervals, multiplication by the smooth factors \(C_\varepsilon,\mathfrak p_\theta\) is bounded in the relevant spaces. Passing to the limits in (7) therefore identifies the arbitrary-data occupation distributions with the same weighted \(L^2\) configuration trace. Equation (8) extends by Hilbert continuity, and (9) follows for arbitrary initial data. For a source at or before the first threshold use the full composition law and factor through strictly postcritical intermediate times. The local equalities cover the open postcritical time region. The dissipation measure vanishes before the threshold and has no atom at the threshold or source, by the strong continuity already established. Adding the two parity measures gives the full forward squared-norm deficit.

This equality of the dissipation measure and the dynamic occupation boundary intensity applies to all Hilbert inputs. The strong unsmoothed shell and modal coefficient statements above use the dense graph-domain source assumption. An arbitrary Hilbert input has the time-integrated trace defined by density and the linear distributional modal recovery, while its unsmoothed quadratic shell saturation would require a further uniform bound on occupation tails.

## Finite replay

Run the accompanying Python replay with NumPy and SciPy. Supply the earlier frozen-resolvent and outgoing-evolution scripts using the named arguments when needed. The replay verifies both source digests. For each parity, it evaluates the exact normalized coefficient integral (1) by splitting its scaled endpoint integral into three ranges. It checks the convergence to the leading coefficient (2) at indices 128, 256, 512 and 1024 for three real chirp parameter pairs with different signs of frequency and different logarithmic powers. The final relative errors range from 0.00043 to 0.00216. It then checks the dynamic exponent and flux normalization for both actual radiation roots in both parity sectors at conformal times 0.3317 and 0.3320. It extracts the recurrence coefficients independently from the actual five normal-ordered Wick bands. The two equalities in (5) and (9) follow from the analytic proof; the replay verifies the matching factors for these particular finite coefficient fixtures.
