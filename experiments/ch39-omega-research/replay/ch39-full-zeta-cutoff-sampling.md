# Linear and quadratic zeta sampling of a proper-time law

Let \(\gamma_1<\gamma_2<\cdots\) be the distinct positive ordinates of the nontrivial zeros of \(\zeta\). Let \(\nu\) be a Borel probability measure on \((0,\infty)\), and suppose the cutoff is \(F(s)=\int e^{-st}\,d\nu(t)\). Exact values \(F(\gamma_j)\) for every \(j\) determine \(\nu\). For quadratic sampling there is a common sequence of exact values \(F(\gamma_j^2)\) shared by a two-parameter family of positive probability densities. Their two inverse-time moments have an open set of values. This result is a classical written proof with a finite Arb certificate for a quantitative bound.

## The two coefficients

Normalization gives \(F(0)=1\), and differentiation under the integral gives complete monotonicity on \(s>0\). By Tonelli,
\[
 M_1=\int_0^\infty F(s)\,ds=\int t^{-1}\,d\nu(t),\qquad
 M_2=\int_0^\infty sF(s)\,ds=\int t^{-2}\,d\nu(t).
\]
These identities hold in the extended nonnegative reals. If the assumed four-dimensional heat trace has coefficients \(a_0,a_2\) at \(t^{-2}\) and \(t^{-1}\), the bare spectral action with cutoff \(F(D^2/L^2)\) formally weights them by \(L^4 M_2\) and \(L^2 M_1\), respectively, in the convention \(\operatorname{Tr}(e^{-tD^2})\sim a_0t^{-2}+a_2t^{-1}+\cdots\). The construction below has support bounded away from zero and an exponential tail. In particular it has finite inverse moments of every order. Independent variation here means a locally open set of moment pairs in one sample fiber. Global positivity imposes \(M_2\ge M_1^2\).

## Distinct ordinates and linear uniqueness

Write \(N(T)\) for the number of zeros at heights \(0<\gamma\le T\), counted with multiplicity. The Riemann–von Mangoldt estimate
\[
 N(T)=\frac{T}{2\pi}\log\frac{T}{2\pi e}+O(\log T)
\]
gives \(N(2T)-N(T)\gg T\log T\) and \(N(u+1)-N(u-1)=O(\log u)\) for large arguments. In particular the total multiplicity at any one ordinate \(u\) is \(O(\log u)\), even if several zeros have that ordinate. There are therefore \(\gg T\) distinct heights in \((T,2T]\). Each dyadic block contributes a positive constant lower bound to \(\sum_j\gamma_j^{-1}\). The upper bound \(N(2T)=O(T\log T)\) gives a block contribution \(O(\log(T)/T)\) to \(\sum_j\gamma_j^{-2}\). Thus
\[
 \sum_j\gamma_j^{-1}=\infty,\qquad
 \sum_j\gamma_j^{-2}<\infty.
\]
The counting argument applies to all positive nontrivial ordinates without use of a critical-line theorem. When the heights are described through the critical line, the frozen RH statement supplies the identification of the two sets. [Hasanalizade, Shen and Wong, Corollary 1.2](https://arxiv.org/abs/2107.06506v1) · [Frozen critical-line statement](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json)

For two laws with the same linear samples, let \(G\) be the Laplace transform of their signed difference. It is holomorphic in \(\Re z>0\) by local domination of the derivatives and bounded by the total variation. The map \(w=(z-1)/(z+1)\) takes this half-plane to the unit disk. By Jensen's formula, the distinct zeros \(w_j\) of a nonzero bounded disk function satisfy \(\sum_j(1-|w_j|)<\infty\). Indeed, first factor out any zero at the origin, then let the circle radii increase to one in Jensen's formula to bound \(\sum_j-\log|w_j|\). At the sampled points with \(\gamma_j>1\), \(1-|w_j|=2/(\gamma_j+1)\), whose sum diverges. Consequently \(G\equiv0\).

To obtain equality of the measures, push their difference forward by \(x=e^{-t}\) to \([0,1]\). Its polynomial moments all vanish, using \(G(n)=0\) for \(n\ge1\) and equality of masses for \(n=0\). Uniform polynomial approximation gives zero integral against every continuous function, hence zero signed measure. The map \(t\mapsto e^{-t}\) has a Borel inverse on \((0,1)\).

## Positive laws with identical quadratic samples

Set \(\lambda_j=\gamma_j^2\) and work on \(\Re z\ge-1\). Define
\[
 b_j(z)=\frac{\lambda_j-z}{\lambda_j+z+2},\qquad
 B_N(z)=\prod_{j=1}^N b_j(z),\qquad
 H_N(z)=\frac{z}{(z+2)^3}B_N(z)^2 .
\]
Here \(|b_j|\le1\), with equality on the line \(\Re z=-1\). On every compact part of the closed half-plane, \(\sum_j|1-b_j(z)|\) converges uniformly since \(1-b_j(z)=2(z+1)/(\lambda_j+z+2)\). Thus \(B_N\) has a locally uniform limit \(B\), holomorphic in the interior. The infinite product is nonzero wherever no factor vanishes, by the summability of the deviations from one. Put \(H(z)=zB(z)^2/(z+2)^3\). It has \(H(0)=0\), \(H(\lambda_j)=0\), and \(H(s)>0\) for real \(s>0\) outside the sample set. Squaring makes the sign independent of the side of each real zero.

There is a real function \(h\) supported on \(t\ge0\) with Laplace transform \(H\) and \(|h(t)|\le e^{-t}/2\) for \(t\ge0\). To see this, each \(H_N\) is strictly proper rational, with real poles \(-2\) and \(-\lambda_j-2\). Partial fractions give a real inverse \(h_N\) supported on \(t\ge0\), as finite linear combinations of \(t^{k-1}e^{-\rho t}/(k-1)!\) with \(\rho>1\). The Fourier transform of \(e^t h_N(t)\) is \(H_N(-1+iy)\), whose absolute value is \(1/(1+y^2)\). Fourier inversion gives for \(t\ge0\)
\[
 h_N(t)=\frac{e^{-t}}{2\pi}\int_{\mathbb R}e^{iyt}H_N(-1+iy)\,dy,
 \qquad |h_N(t)|\le \tfrac12 e^{-t},
\]
using the continuous inverse representative. Dominated convergence in this Fourier integral gives \(h(t)=\lim_N h_N(t)\) and the same bound. Dominated convergence in the Laplace integral for \(\Re z>-1\) then gives \(H(z)\). In particular \(\int h(t)\,dt=0\).

For \(a=1,2\) write \(h_a(t)=h(t-a)\mathbf 1_{\{t\ge a\}}\). For real \(|u|,|v|<1/2\) take
\[
 d\nu_{u,v}(t)=\left[e^{-(t-1)}\mathbf 1_{\{t\ge1\}}+u h_1(t)+v h_2(t)\right]dt .
\]
The density is bounded below for \(t\ge1\) by
\[
 e^{-(t-1)}\left(1-\frac{|u|+e|v|}{2}\right)>0.
\]
The two shifts have zero mass, so the density integrates to one. These laws have cutoff
\[
 F_{u,v}(s)=\frac{e^{-s}}{1+s}+(u e^{-s}+v e^{-2s})H(s).
\]
Every member has the same exact quadratic samples \(e^{-\lambda_j}/(1+\lambda_j)\), and satisfies \(0<F(s)\le e^{-s}\) for \(s\ge0\). The absolute exponential bound also makes the Laplace transform holomorphic in \(\Re z>-1\).

Write \(A_a=\int_0^\infty e^{-as}H(s)\,ds\) and \(C_a=\int_0^\infty s e^{-as}H(s)\,ds\). These form the columns \((A_a,C_a)\) of the linear change of \((M_1,M_2)\) from varying \((u,v)\). Symmetrizing the absolutely convergent double integral gives
\[
 -D=-(A_1 C_2-A_2 C_1)
 =\int_{0<s<r}(r-s)e^{-(s+r)}(e^{-s}-e^{-r})H(s)H(r)\,ds\,dr>0 .
\]
Every factor in the integrand is positive on a set of positive measure. The invertible moment map sends the open parameter box to an open parallelogram. The construction works for any increasing positive sequence \(\lambda_j\to\infty\) with summable reciprocals. Repeated observations at a height impose the same value equation each time.

## Finite computation and a bound for the infinite determinant

Take \(T=50\). Arb isolates the first ten positive zeros in disjoint height intervals below \(T\), and independently counts ten zeros up to \(T\) with multiplicity. The replay encloses the four shifted integrals using \(H_{10}\) and \(0\le s\le3\). The resulting determinant \(D_{10,[0,3]}\) lies in \((-7.948,-7.947)\times10^{-5}\). All integrated functions are meromorphic, with the real interval away from the poles. [Replay](ch39-full-zeta-cutoff-sampling.py) · [Interval output](ch39-full-zeta-cutoff-sampling.json) · [python-flint integration interface](https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.integral)

Corollary 1.2 of Hasanalizade, Shen and Wong bounds the error in the displayed counting estimate by \(0.1038\log u+0.2573\log\log u+9.3675\) for \(u\ge e\). For \(u\ge50\), use \(2\pi>6\), \(\log\log u\le\log u\), and
\[
 0.1038+0.2573+\frac{9.3675}{\log 50}<\frac{50}{12}
\]
to obtain \(N(u)\le u\log(u)/4\). By integrating the counting function and then dropping its nonnegative initial count,
\[
 \sum_{\gamma_j>50}\frac{1}{\gamma_j^2}
 \le \int_{50}^{\infty}\frac{2(N(u)-N(50))}{u^3}\,du
 \le R:=\frac{\log 50+1}{100}<\frac1{20}.
\]
The first inequality uses the multiplicity count as an upper bound for the distinct-height count. For \(0\le s\le3\) one has
\[
 1-b_j(s)^2\le 4(s+1)/\lambda_j,\qquad
 \prod_{j>10} b_j(s)^2\ge1-4(s+1)R\ge1-16R>\tfrac15.
\]
The product estimate follows by bounding the deficit of a product of numbers in \([0,1]\) by the sum of the deficits. Thus \(H(s)\ge(1-16R)H_{10}(s)\) on \([0,3]\). The nonnegative double integral for \(-D\) implies
\[
 -D\ \ge\ (1-16R)^2(-D_{10,[0,3]})\ >\ 10^{-6}.
\]
The numerical part of this bound uses only the certified prefix and integrals on \([0,3]\). The analytic counting estimate controls all omitted zeros. The proof of strict sign above works even without this quantitative check. [Explicit counting estimate](https://arxiv.org/abs/2107.06506v1)

Run the following with Python and python-flint 0.9.0, from this file's directory.

~~~sh
python3 -B ch39-full-zeta-cutoff-sampling.py
~~~

## Finite atomic laws and Chapter 39 scope

A finite measure has finite total mass. A finite atomic law additionally has finite support. In fact, if one law has finite support, its exact samples on any positive sequence \(s_j\to\infty\) identify it even among all positive probability laws. For a nonzero positive finite measure let \(a\) be the essential infimum of its support. The bounds
\[
 \nu([a,a+\epsilon])e^{-(a+\epsilon)s}\le F(s)\le \nu((0,\infty))e^{-as}
\]
give \(-s_j^{-1}\log F(s_j)\to a\), and dominated convergence gives \(e^{as_j}F(s_j)\to\nu(\{a\})\). When one law has finite support, both laws therefore share its first atom and mass. Subtract the atom from both and apply the same argument to the positive remainders. At the last step one remainder vanishes and the other has zero transform at a positive sample, so it vanishes too. This identifies the atomic law under either sampling scheme. The quadratic counterexample concerns general measures in a continuum completion. It uses infinite exact data and classical analysis, outside the finite Omega certificate.

Prime phase observations specify functions of the heights and primes, for example \(p^{i\gamma_j}\). The values of such bare phases are independent of the choice of \(\nu\) in this model. A sampling law would need to derive the real amplitudes \(F(\gamma_j)\) or \(F(\gamma_j^2)\) from the same microscopic action and fix the scale in their arguments. The Q1 and Q4 overlap here is limited to identifiability of the two bare heat coefficients under the stipulated Laplace-mixture law. Deriving the sampling law, the heat-trace limit, the absolute scale and the renormalized curvature and vacuum terms from a single action remains open. [Chapter 39 research map](../README.md#统一问题研究图谱)
