# Short-time Gevrey bounds for the standing-wave radiation occupation dynamics

Use the actual one-standing-mode quartic of the inversion-even marked ADM radiation model in the fixed linear curvature oscillator chart, with the positive free oscillator and pure degree-four Wick term at fixed nonzero real coupling. The time-dependent coefficients are smooth and analytic at positive conformal times. We study the hard occupation-cutoff propagators from a fixed finite Hermite vector at any such source time, in either time direction. [One-mode quartic](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Canonical curvature oscillator](https://github.com/the-omega-institute/trureturing-experiments/blob/dedef9f0f41040ac88bc062ab6ca4ca64b86a491/experiments/quantum-geometry/marked-radiation-coupled-formal/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2473)

The ordered time-Dyson remainder of order \(r\) has a cutoff-uniform norm bound \(A^r r!|t-s|^r\) on each fixed finite input. On its stabilized finite coefficients this gives a Gevrey-1 formal Taylor expansion, with the order sharp when the fourth-creation coefficient at the source is nonzero. In any joint weak Galerkin limit the possible short-time norm deficit is exponentially small in inverse time, and two weak limiting trajectories from the same finite input differ by at most such an exponentially small short-time quantity. The same estimates give a uniform occupation second moment and two-sided energy bound on cutoff-dependent time windows of length proportional to \(1/\log(K+1)\).

The estimates concern the actual finite propagators and their formal expansions at the prescribed finite-support source. The weak-limit existence theorem provides the weak trajectories to which the norm-deficit bounds apply. Differentiability of such trajectories away from the source and norm preservation over a fixed positive time interval remain open.

## Uniform polynomial action on finite occupations

Write \({\cal H}=\ell^2(\mathbb N_0)\) in the fixed oscillator basis \(|n\rangle\), and let \(W=1+{\cal N}\), where \({\cal N}|n\rangle=n|n\rangle\). Denote the full finite-span Hamiltonian by \(H(t)\). Its degree-four Wick term is a sum of the five monomials
\((a^\dagger)^l a^{4-l}\), \(0\le l\le4\), with time-dependent coefficients, and the free oscillator is diagonal. A smooth quadratic term from a linear canonical choice can also be included. Thus the occupation matrix has bandwidth at most \(b_0=4\). On any fixed compact positive-time interval containing the source and target times, its entries are bounded by \(C(n+1)^2\) in column \(n\). The bound follows from the finite products of oscillator square roots, whose total number in each monomial is at most four.

The fixed curvature chart and the principal quartic table give analytic coefficient functions near each positive time. The dimensionless standing amplitudes are obtained from a constant-frequency curvature pair by the linear readout
\[
 A=\alpha\sqrt\omega(\xi-2b(t)q),\qquad
 W_{\rm amp}=-3\alpha\sqrt\omega(\xi-b(t)q),
 \qquad b(t)=1/(\omega t),\quad X=N_{\rm wave}^2t^2 .
\]
Here \(\alpha=(3M_P c a_{\rm rad})^{-1}\sqrt{2/{\cal V}}\), \(\omega=cN_{\rm wave}>0\), \(c=1/\sqrt3\) and \({\cal V}=(2\pi)^3\). The principal quartic is the polynomial of these amplitudes from the actual planar trace jet, multiplied by a constant positive normalization and the fixed coupling squared. Its coefficients extend holomorphically to a complex disk around every positive source time. The finite Wick and Weyl lower-degree conversions preserve this property. On any such closed disk strictly inside the analytic neighborhood, the same fixed-band matrix-entry bound \(C(n+1)^2\) holds, with absolute values of the complex coefficients and a possibly larger \(C\).

Let \(P_K\) project onto \(0,\ldots,K\), with \(H_K(t)=P_KH(t)P_K\) acting by zero on the exterior. For real time the active matrix is Hermitian. Denote its unitary propagator on the common Hilbert space by \(U_K(t,s)\). Fix a vector \(\psi\) supported in \(0,\ldots,n_0\) and take \(K\ge n_0\).

For any vector \(v\) supported in \(0,\ldots,M\), the fixed bandwidth and entry bound imply
\[
 \|H_K(t)v\|\le C_1(M+b_0+1)^2\|v\|,
 \qquad
 \operatorname{supp}(H_K(t)v)\subseteq[0,M+b_0]\cap[0,K].
\]
For example use the row and column bounds of the matrix restricted to the indicated finite set, with at most \(2b_0+1\) nonzero entries in each row or column. The same estimate holds for the full finite-span operator and for complex time in the indicated disk. Repeatedly applying it, any ordered product of \(r\) matrices \(H_K(t_j)\) acting on \(\psi\) satisfies
\[
 \|H_K(t_r)\cdots H_K(t_1)\psi\|
        \le A_0^r(r!)^2\|\psi\|,
 \qquad
 \operatorname{supp}(H_K(t_r)\cdots H_K(t_1)\psi)
                 \subseteq[0,n_0+b_0r].
\]
The constant \(A_0\) depends on the source support and the fixed coefficient bound but is independent of \(K,r\) and the order of the time arguments. Indeed the \(j\)-th support bound uses a factor \(C_1(n_0+b_0j+1)^2\), and \(n_0+b_0j+1\le(n_0+b_0+1)j\) for \(j\ge1\). The product of these factors has the indicated bound. If \(K\ge n_0+b_0r\), the product agrees exactly with the product of the full finite-span operators, since every intermediate vector remains inside the retained interval.

## Exact ordered-time expansion and remainder

Write \(h=t-s\), allowing either sign, with the time segment inside the given compact interval. The source-time derivative of the finite unitary satisfies
\[
 \partial_\tau U_K(t,\tau)=iU_K(t,\tau)H_K(\tau).
\]
Integrating it from \(s\) to \(t\) and iterating the resulting Duhamel formula on the vectors already inserted on the right yields
\[
 U_K(s+h,s)\psi
     =\sum_{r=0}^{n-1}{\cal D}_{r,K}(h)\psi
            +{\cal R}_{n,K}(h)\psi .
\]
Here \({\cal D}_{0,K}=1\). For \(r\ge1\), the ordered Dyson term is
\[
 {\cal D}_{r,K}(h)\psi
    =(-ih)^r
       \int_{0\le\tau_r\le\cdots\le\tau_1\le1}
     H_K(s+h\tau_1)\cdots H_K(s+h\tau_r)\psi\,d^r\tau .
\]
The final remainder has the same ordered simplex with \(n\) inserted factors, multiplied on the left by \(U_K(s+h,s+h\tau_1)\). This identity follows algebraically by iteration of
\[
 U_K(t,s)=1-i\int_s^t U_K(t,\tau)H_K(\tau)\,d\tau.
\]
For \(h<0\) the substitution \(\tau=s+hx\) gives the same unit simplex with the signed factor \(h\). The full leftmost propagator is unitary in either real-time direction.

The simplex volume is \(1/r!\). The product estimate therefore gives
\[
 \|{\cal D}_{r,K}(h)\psi\|
       \le (A_0|h|)^r r!\|\psi\|,
 \qquad
 \|{\cal R}_{n,K}(h)\psi\|
       \le (A_0|h|)^n n!\|\psi\|.
\]
Neither bound depends on the cutoff, and the polynomial-in-insertions terms stabilize as soon as \(K\ge n_0+b_0r\). This is an exact finite-propagator remainder estimate. In particular it does not require summing the infinite time-ordered series. It holds even when no self-adjoint extension domain is chosen for the infinite Hamiltonian.

## Formal time Taylor coefficients and their Gevrey order

The holomorphic coefficient bound on a closed disk \(|t-s|\le R\), for some fixed \(R>0\), gives holomorphic ordered integral terms \({\cal D}_r(h)\psi\) for the uncompressed finite-span products on \(|h|\le R\). Each is a finite-support vector and satisfies
\[
 \|{\cal D}_r(h)\psi\|\le A_1^r r! |h|^r\|\psi\|
\]
on that disk, with \(A_1\) independent of \(r\) and possibly larger than the real-time constant. There are no terms of order below \(h^r\) in the Taylor series of \({\cal D}_r(h)\psi\). For any fixed Taylor order \(j\), the formal coefficient of the time expansion is therefore the finite sum
\[
 a_j=\sum_{r=0}^j [h^j]\,{\cal D}_r(h)\psi .
\]
It equals the Taylor coefficient of every finite-core propagator with \(K\ge n_0+b_0j\), by stabilization of all the contributing products and the exact finite ordered expansion. The equality also follows by the finite-dimensional derivative equation at the source.

Cauchy's coefficient estimate in the finite-support Hilbert spaces gives
\[
 \|[h^j]\,{\cal D}_r(h)\psi\|
       \le A_1^r r! R^{r-j}\|\psi\|,
                 \qquad j\ge r.
\]
Summing over \(0\le r\le j\), and using \(r!\le j!\) and
\((A_1R)^r\le\max(1,A_1R)^j\), proves
\[
 \|a_j\|\le C_2^j j!\|\psi\| \qquad(j\ge1)
\]
after enlarging a constant \(C_2\) depending on the support and the analytic coefficient bounds.

The actual real-time Taylor remainder at finite cutoff has the corresponding estimate. For \(|h|\le R/2\), expand each ordered integral term of degree \(r<n\) in powers of \(h\) through order \(n-1\). The same Cauchy bounds sum its residual Taylor tail to at most
\[
 2 A_1^r r! R^{r-n}|h|^n\|\psi\| .
\]
The sum over \(r<n\) is bounded by \(C_3^n n!|h|^n\|\psi\|\). Combining with the exact ordered-time remainder gives, for \(K\ge n_0+b_0n\),
\[
 \left\|U_K(s+h,s)\psi-\sum_{j=0}^{n-1}a_jh^j\right\|
           \le C_4^n n! |h|^n\|\psi\|.
\]
All constants may be chosen uniformly on compact positive source-time intervals with a common complex analytic neighborhood. This is Gevrey order one in the convention in which the factorial growth is assigned to the ordinary Taylor coefficients, meaning the coefficient of \(h^j\) is bounded by \(C^j(j!)^1\).

The order is sharp for actual finite oscillator data at sources with a nonzero outer raising coefficient. Let the coefficient of \((a^\dagger)^4\) in \(H(s)\) be \(\kappa_4(s)\ne0\) and take \(\psi=|n_0\rangle\). For a fixed formal Taylor order \(j\), the component of \(a_j\) at occupation \(n_0+4j\) can only come from the \(j\)-insertion ordered term at its leading time order. Every term with fewer insertions has smaller possible support. In that leading term the \(H(s)\) factors can reach the maximal occupation only by using \((a^\dagger)^4\) at every insertion. Thus the component is exactly
\[
 \langle n_0+4j|a_j\rangle
 =\frac{(-i)^j\kappa_4(s)^j}{j!}
          \sqrt{\frac{(n_0+4j)!}{n_0!}} .
\]
The product of the creation coefficients follows from the oscillator normalization. The factorial ratio satisfies \((n_0+4j)!/n_0!\ge(4j)!\ge(j!)^4\), by increasing each product factor and then by the multinomial inequality. It follows that
\[
 \|a_j\|\ge|\kappa_4(s)|^j j! .
\]
No coefficient bound of order \(C^j(j!)^\sigma\) with \(\sigma<1\) holds for this vector at such a source. The formal Taylor series has zero radius in Hilbert norm. The actual quartic has a nonzero outer harmonic on the constant-width-two intervals used for its postcritical wall calculation, so these sources give the required sharpness. The upper estimates apply at every positive source time, including times where this particular raising coefficient vanishes.

## A beyond-all-orders bound on weak cutoff ambiguity

Consider any selected joint weak Galerkin subsequential limit \(V(t,s)\), as provided by the prior compactness theorem, and the fixed finite source \(\psi\). Its output is \(u(t)=V(t,s)\psi\). In particular each fixed finite projection of \(U_K(t,s)\psi\) converges in norm along the subsequence, and the original finite norms equal \(\|\psi\|\). [Joint weak Galerkin framework](https://github.com/the-omega-institute/trureturing-experiments/blob/8e2d6b19d20e75f27d520b28017335cd6b963721/experiments/quantum-geometry/radiation-galerkin-weak-dynamics/README.md)

For each fixed \(n\), take the stabilized ordered approximation
\[
 \psi_n(h)=\sum_{r=0}^{n-1}{\cal D}_r(h)\psi ,
 \qquad \operatorname{supp}\psi_n(h)\subseteq[0,n_0+b_0(n-1)].
\]
For all sufficiently large \(K\), the exact remainder implies
\[
 \|U_K(s+h,s)\psi-\psi_n(h)\|
                \le (A_0|h|)^n n!\|\psi\|.
\]
Weak lower semicontinuity gives the same bound for \(\|u(s+h)-\psi_n(h)\|\). In addition, with \(M=n_0+b_0(n-1)\), the norm in the complementary occupation projection of every such finite-cutoff output is bounded by the same remainder, since \(\psi_n\) is supported inside \(P_M\). Therefore
\[
 \begin{split}
 \|\psi\|^2-\|u(s+h)\|^2
 &\le \|\psi\|^2-\|P_Mu(s+h)\|^2\\
 &= \lim_{K\to\infty}\|(1-P_M)U_K(s+h,s)\psi\|^2\\
 &\le (A_0|h|)^{2n}(n!)^2\|\psi\|^2 .
 \end{split}
\]
The limits refer to the chosen weak subsequence and \(M\) is fixed at this step. The same comparison shows that the norm difference between the outputs of any two selected weak Galerkin limits, with the same source, is at most \(2(A_0|h|)^n n!\|\psi\|\), since both have distance bounded by the remainder to the same stabilized finite vector.

For \(0<|h|\) sufficiently small choose the integer
\[
 n=\left\lfloor\frac1{2A_0|h|}\right\rfloor .
\]
Using \(n!\le n^n\) gives \((A_0|h|)^n n!\le 2^{-n}\). In particular there are constants \(C_5,c_5>0\) depending on \(\psi\)'s support and the coefficient bounds, but independent of \(h\) and the selected subsequence, such that
\[
 0\le\|\psi\|^2-\|V(s+h,s)\psi\|^2
            \le C_5e^{-c_5/|h|}\|\psi\|^2 .
\]
The output difference between any two such weak families on the same source likewise has an inverse-time exponential bound, with adjusted constants. Both statements hold in either time direction within the given compact interval. The cutoff-independent Taylor remainder inequalities also pass to any weak limit by weak lower semicontinuity, giving the stated Gevrey asymptotic expansion at the finite-support source. The estimates permit an ambiguity beyond every fixed time power. Showing a nonzero deficit or a nonzero difference for the actual postcritical family remains a separate propagation question.

## Uniform energy on a shrinking cutoff time interval

The remainder also provides a high-occupation estimate on an explicit cutoff-dependent interval without an endpoint energy assumption. Choose a fixed \(B>2/\log 2\) and for large \(K\) let
\[
 n_K=\lfloor B\log(K+1)\rfloor .
\]
Then \(n_0+b_0n_K\le K\) for all sufficiently large \(K\). Choose a fixed \(d>0\) small enough that \(A_0d B\le1/2\), and restrict to \(|h|\le d/\log(K+1)\). For every \(1\le r\le n_K\),
\[
 (A_0|h|)^r r!\le(A_0|h|r)^r\le2^{-r}.
\]
Each stabilized Dyson term of order \(r\) has support at most \(n_0+b_0r\), so
\[
 \left\|W\sum_{r=0}^{n_K-1}{\cal D}_r(h)\psi\right\|
   \le\sum_{r=0}^\infty(n_0+b_0r+1)2^{-r}\|\psi\|,
\]
a finite constant independent of \(K,h\). The full remainder is retained in \(P_K{\cal H}\). Hence its weighted norm satisfies
\[
 \|W{\cal R}_{n_K,K}(h)\psi\|
       \le (K+1)2^{-n_K}\|\psi\|\longrightarrow0 .
\]
The chosen \(B\) even makes this quantity decay faster than \(K^{-1}\). Combining these inequalities proves the uniform occupation second-moment bound
\[
 \sup_{\substack{K\ {\rm large}\\ |h|\le d/\log(K+1)}}
                    \|W U_K(s+h,s)\psi\|^2<\infty .
\]
The argument holds for positive \(h\) and negative \(h\), from the same fixed finite source. The absolute instantaneous Hamiltonian expectation is bounded by \(C\|Wv\|^2\) on finite vectors by the fixed band and quadratic occupation-entry bound. Thus the two-sided endpoint energy bound on this shrinking interval is uniform as well. This gives a direct finite-propagator estimate independent of the sign of the frozen quartic or the location of the volume threshold within the analytic positive-time chart.

The logarithmically shrinking interval and the inverse-time exponential deficit bound address short-time behavior of the genuine occupation sections with finite initial support. Uniform occupation moments over a fixed nonzero interval and norm-preserving propagation through the postcritical regime remain open. [Actual energy-drift criterion](https://github.com/the-omega-institute/trureturing-experiments/issues/2471)

## Replay

Run `python3 ch39-radiation-time-gevrey.py` with NumPy and SciPy. Optional paths select the pinned energy-drift and frozen-resolvent replays, respectively. At source time 0.3335, wave number one and canonical quartic factor 1/2, the script verifies the highest occupation formula through order eight. It integrates the actual finite Schrödinger system and the first four ordered insertions at cutoff 48 in both time directions. Halving the time step from 0.0005 to 0.00025 reduces the order-five remainder by a factor greater than 20. The complementary occupation tail is bounded by the remainder in every case. These numerical checks concern the finite propagators; the uniform estimates above follow from the analytic argument.
