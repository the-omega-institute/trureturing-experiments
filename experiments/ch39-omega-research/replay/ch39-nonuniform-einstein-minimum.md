# Nonuniform positive Higgs couplings can create an Einstein-frame minimum

**Evidence.** Written proof and exact rational certificate within the bare four-dimensional local spectral action. The derivation from the native shell and physical matching remain open.

## Model and derivative criterion

In units with $\hbar=c=1$, take a product four-dimensional Dirac heat operator with internal squared mass
$Q(s)=B+sD$, $s=H^\dagger H\ge0$, $B\succeq0$ and $D=Y^*Y\succ0$ on 18 internal states. The product and constant background let the external Dirac heat kernel factor from the internal heat trace. The same field-independent probability law $\mu$ on strictly positive heat times determines both local coefficients. Assume the pure bare spectral action, with no added local potential, Einstein term, mass counterterm, or overall adjustable normalization. For constant $s$ the spin trace is four and the first spin heat coefficient is $R/6-R/4=-R/12$ by the Dirac square formula. Retain the four-dimensional curvature term through first order and treat internal masses exactly. With the convention $V-KR$,
$$
V=\frac{4}{(4\pi)^2}\int t^{-2}\operatorname{tr} e^{-tQ(s)}\,d\mu(t),\qquad
K=\frac{4}{12(4\pi)^2}\int t^{-1}\operatorname{tr} e^{-tQ(s)}\,d\mu(t).
$$
In natural units $K=1/(16\pi G)$. These coefficients come from the same heat trace. The following calculation assumes finite support for $\mu$, which suffices for the counterexample.

For each $s$, diagonalize $Q(s)$, writing its eigenvalues as $q_i$, and take $d_i=\langle i,D i\rangle>0$. Normalize the positive weights $t^{-2}e^{-tq_i}\,d\mu(t)$ over time and internal index to a probability $P$. Let $r=t d_i$. The Duhamel trace identity gives $\partial_s\operatorname{tr} e^{-tQ}=-t\operatorname{tr}(D e^{-tQ})$, including when $B$ and $D$ fail to commute. Thus
$$
\frac{d}{ds}\log(V/K^2)
=-\mathbb E_P[r]+2\frac{\mathbb E_P[t\,r]}{\mathbb E_P[t]}
=\mathbb E_P[r]+\frac{2\operatorname{Cov}_P(t,r)}{\mathbb E_P[t]}.
$$
It is negative precisely when
$\operatorname{Cov}_P(t,r)<-\mathbb E_P[t]\mathbb E_P[r]/2$.
At a single time it is strictly positive. For $D=dI$ it is strictly positive even with many times because $\operatorname{Cov}_P(t,r)=d\operatorname{Var}_P(t)\ge0$. Nonuniform couplings permit the required anticorrelation when the strongly coupled modes are heavily suppressed at the long heat times. The common-shift analysis also gives the fixed-curvature forces and a separate replay on a particular grounded shell. [Common-shift proof and replay at e0a5b986](https://github.com/the-omega-institute/trureturing-experiments/blob/e0a5b986dc7583ca10252f26be89f4bcef865da2/experiments/ch39-omega-research/replay/ch39-common-shift-higgs-frames.md)

## Exact witness

Choose two levels of multiplicity nine each,
$$
B=\operatorname{diag}(\log 2\,I_9,\,2\log 2\,I_9),\qquad
Y=\operatorname{diag}(I_9,16I_9),\qquad
\mu=\frac{\delta_1+8192\delta_8}{8193}.
$$
The hand-chosen inputs are two levels of multiplicity nine each, their squared masses $\log 2$ and $2\log 2$ in units of a common mass squared, their diagonal Yukawa values $1$ and $16$ in the same level order, and heat times $1$ and $8$ in the corresponding inverse squared mass unit with weight ratio $1:8192$. The masses make $e^{-B}$ dyadic and the larger coupling is assigned to the heavier level. These are free inputs for an existence witness and use no measured target. The two bracket endpoints below and the point $s=\log 2$ are chosen by hand for rational certification. The stationary field value is determined by the resulting scalar equation.

Put $x=e^{-s}$ and suppress the common multiplicity and normalization in the two time sums. For $t=1,8$ let $w_t=1,8192$ respectively, $z_1=x/2$ and $z_2=x^{256}/4$. Define
$$
v=\sum_t \frac{w_t}{t^2}(z_1^t+z_2^t),\qquad
k=\sum_t \frac{w_t}{t}(z_1^t+z_2^t).
$$
Then $V=c_0v$, $K=c_0 k/12$ with $c_0=9\cdot4/((4\pi)^2\cdot8193)>0$. Write $a=-v'$, $c=-k'$, where primes denote differentiation in $s$. The sign of the Einstein-frame derivative is the sign of $N=2vc-ka$, since $(v/k^2)'=N/k^3$.

At the origin the moments are
$$
(v,k,a,c)=\left(\frac{641}{512},\frac{305}{64},\frac{145}{2},\frac{257}{2}\right),\qquad
N=-\frac{12163}{512}<0.
$$
At the two increasing field values $s_a=\log(256/255)$ and $s_b=\log(1024/1019)$, all heat factors remain rational. Exact rational evaluation gives
$$
-7<N(s_a)<-6,\qquad 4<N(s_b)<5.
$$
Moreover $N'=kv''-2vk''-ac$. Each of $v,k,a,c,v'',k''$ is a sum of positive decreasing exponentials. On the entire bracket,
$$
N'(s)\ge k(s_b)v''(s_b)-2v(s_a)k''(s_a)-a(s_a)c(s_a)>5700.
$$
Consequently there is exactly one zero $s_*$ of $N$ in $(s_a,s_b)$. There $(v/k^2)''=N'/k^3>0$, so $s_*$ is a strict nondegenerate local minimum of $V/K^2$. The derivative is also positive at $s=\log 2$. For a real radial coordinate $h$ with $s=h^2/2$ the second derivative of the Einstein-frame potential at $h=\sqrt{2s_*}$ is positive, before canonical normalization. The certificate evaluates only rational sums and uses the Python standard library.

## Constant-field vacuum and curvature bounds

The common-action calculation gives $V'<0$ and $K'<0$. In the fixed flat metric the Jordan potential decreases strictly. With a dynamical metric, the constant-field metric equation is $K(R_{\alpha\beta}-Rg_{\alpha\beta}/2)=-Vg_{\alpha\beta}/2$, with trace $R=2V/K>0$. The scalar equation at nonzero field is $V'-K'R=0$. Substituting the metric equation gives $V'-2VK'/K=K^2(V/K^2)'$, so the certified $s_*$ satisfies both constant-field equations on an Einstein metric of that curvature. Equivalently, for any constant $K_*>0$ the Einstein-frame potential is $K_*^2 V/K^2$.

For $L_j=\int t^{-j}\operatorname{tr}e^{-tQ}\,d\mu$, Cauchy–Schwarz for the positive measure $\operatorname{tr}e^{-tQ}\,d\mu$ gives $L_1^2\le L_0L_2$. Probability normalization and $Q\succeq0$ give $L_0\le18$. Hence the bare coefficients obey
$$
\frac{V}{K^2}=576\pi^2\frac{L_2}{L_1^2}\ge32\pi^2.
$$
On the constant-field metric solution, $\Lambda=V/(2K)$ in the Jordan metric and $G=1/(16\pi K)$, so $\Lambda G=V/(32\pi K^2)\ge\pi$. This bound is dimensionless and excludes the target scale of order $10^{-122}$ within these assumptions. For a finite maximal heat time, $t^{-2}\ge t^{-1}/t_{\max}$ on the support, so $R t_{\max}=24t_{\max}L_2/L_1\ge24$ in the same metric.

At this witness's certified minimum, $t_{\max}=8$ and $R t_{\max}=192v/k$. Since $v$ and $k$ decrease on the bracket, the certificate compares the exact endpoint ratios $192v(s_b)/k(s_a)$ and $192v(s_a)/k(s_b)$ with 45 and 47. The same endpoint bounds applied to $\Lambda G/\pi=(18\cdot8193/9)v/k^2$ give
$$
45<R t_{\max}<47,\qquad 862\pi<\Lambda G<904\pi.
$$
These curvature values provide no small-$Rt$ control of the heat expansion on the resulting vacuum. A physical vacuum claim requires control of the curvature terms beyond this truncation as well as of the scalar kinetic terms.

## Scope for the four unification problems

For Q1, this witness removes the universal Einstein-frame monotonicity obstruction and gives a local minimum at a nonzero Higgs amplitude in the truncated model. The canonical Higgs mass, electroweak hierarchy, and gauge matching remain open. Q2 still requires a chiral operator and a three-family index, and Q3 still requires Yukawa textures, mixing, and baryon selection rules. For Q4, the bound excludes the target cosmological scale under the pure local assumptions. The observed Newton normalization and Lorentzian helicity-two propagation remain open. All four require a joint derivation of the coefficients and observables from the same native action. Identifying this witness's mass levels, couplings, and heat law with a specific Riemann zero and nineteen-point Behrend shell remains open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L585)

## Replay

From the experiments repository root,

```sh
python3 experiments/ch39-omega-research/replay/ch39-nonuniform-einstein-minimum.py
```
