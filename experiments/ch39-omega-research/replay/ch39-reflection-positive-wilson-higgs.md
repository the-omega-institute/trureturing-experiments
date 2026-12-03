# Reflection positivity leaves both Wilson–Higgs signs on a two-slice action

Two Euclidean actions on a finite bipartite graph have identical complete gauge and Higgs marginal laws and opposite connected Wilson–Higgs responses, both within one time slice and across the reflection plane. Reflection exchanges the two slices and preserves each spatial label and the orientation of each spatial path. The finite-model proof uses exact identities, with a rational and Arb interval replay for the geometry, zero and responses. It uses the conditional field domain of the published full-orbit model. [Fixed source](https://github.com/the-omega-institute/trureturing-experiments/blob/ab5289292c169c77acd7c35600f5f4bb14ddee41/experiments/ch39-omega-research/replay/ch39-higgs-orbit-response.md)

## The actual-zero spatial action

Each slice carries the tetrahedra $PABC$ and $PABD$ at $(P,A,B,C,D)=(11,0,9,2,4)$ on the radius-squared $867$ Behrend shell with squared-chord cutoff $804$. Keep the separate conditioned weak links, trivial color transport and zero fermions of the source. Put $\theta_d=\arccos(1-d/1734)$ and take $p=(\theta_{724}-\theta_{244})\gamma_{11431}$ and $q=(\theta_{804}-\theta_{244})\gamma_{11431}$, where $\gamma_{11431}$ is the 11431st positive zeta-zero ordinate. The two abelian edge phases are $p,q$ on $A\to B,C\to B$. Arb encloses $\gamma_{11431}$ in $(11089.73646463452975,11089.73646463452977)$, $\cos p$ in $(-0.661275,-0.661274)$ and $\cos q$ in $(-0.668613,-0.668612)$. The full-orbit term is $S_0=C_0-2\Re v$, where $H_P=(u,v)\in S^3\subset\mathbb C^2$ and $C_0=S_{\rm Weyl}(p,q)+S_{\rm Regge}+10$. The source geometry and Weyl ledger give $102.17983943791<C_0<102.17983943792$ and the trace ratio $3/8$.

The gauge representatives are indexed by $x=\pm1$ with weak holonomies $W_L=U_{PACP}=\operatorname{diag}(i,-i)$ and $W_R=U_{PBDP}=-xW_L$. The Higgs representatives are indexed by $y=\pm1$ with $H_C=e_2,H_D=0$ for $y=1$ and $H_C=0,H_D=e_2$ for $y=-1$. Use $H_A=H_B=0$ and integrate $H_P$ against the normalized Haar orbit measure $d\sigma$. Define $z=|u|^2-|v|^2$ and $h_a=H_a^\dagger H_a$. The observables $X=\Re\operatorname{tr}(W_LW_R)/2$ and $Y=(m(h_C)-m(h_D))/2$ restrict to $x$ and $y$. Here $m(h)=4h/(1+h^2)-1$, so $Y$ equals the source $h_C-h_D$ on the domain and is globally bounded by one.

Keep the published deformation

$$
K_s=1+s\epsilon\,m(h_D)f(W_R)\Gamma(W_R,H_P),\qquad \epsilon=\tfrac12,\quad s\in\{-1,1\},
$$

where $f(W)=[1-(\Re\operatorname{tr}(W)/2)^2]^2$ and $\Gamma(W,H)=2\operatorname{Im}(H^\dagger WH)/(1+(H^\dagger H)^2)$. The three factors are gauge invariant and bounded by one in modulus. On the domain $K_s=1+s\epsilon xyz\ge 1-\epsilon$. Write $M_0=\int e^{2\Re v}d\sigma$, $M_1=\int e^{2\Re v}z\,d\sigma$ and $d\nu=e^{2\Re v}d\sigma/M_0$. With uniform counting probabilities on each sign, the normalized one-slice law is $d\mu_s=(1+s\epsilon xyz)\,d\mu_0$, where $d\mu_0$ is the product of the two sign laws and $d\nu$. Each separate sector has its $\mu_0$ distribution. In particular $\mathbb E_s X=\mathbb E_s Y=0$ and $\mathbb E_s XY=c_s=s\epsilon M_1/M_0$.

To see $M_1<0$ directly, put $t=|v|^2$. Haar measure makes $t$ uniform on $[0,1]$ and the phase of $v$ uniform on the circle. Integrating the hopping weight over that phase gives $\sum_{n\ge0}t^n/(n!)^2$. The resulting first moment is

$$
M_1=-\sum_{n\ge1}\frac{n}{(n+1)(n+2)(n!)^2}<0.
$$

The support of $z$ and the choice of $\epsilon$ give $0<|c_s|<1/2$.

## Positive transfer with identical marginal laws

Use two copies of this spatial complex, labelled $+$ and $-$, as the two vertices of the time graph. The graph has one time edge between the slice states, with a single gauge-invariant interaction supported on the two pairs of tetrahedra. Use the same time interaction for both $s$:

$$
L(a,b)=1+\kappa\bigl(X(a)X(b)+Y(a)Y(b)\bigr),\qquad \kappa=\tfrac14 .
$$

The action is $S_s^{(2)}(a,b)=S_0(a)+S_0(b)-\log K_s(a)-\log K_s(b)-\log L(a,b)$. Since $|X|,|Y|\le1$, $L\in[1/2,3/2]$ and the action is real. Each variable $a,b$ denotes its full slice state, including the full orbit. Because the means of $X,Y$ vanish, $\int L(a,b)d\mu_s(b)=1$. Thus $d\mathbf P_s=L(a,b)d\mu_s(a)d\mu_s(b)$ is normalized and its one-slice laws are exactly the published deformed laws.

For any square-integrable complex full-slice observable $F$, reflection $\vartheta(a,b)=(b,a)$ gives

$$
\mathbb E_{\mathbf P_s}\bigl[\overline{F\circ\vartheta}\,F\bigr]
=|\mathbb E_{\mu_s} F|^2+\kappa|\mathbb E_{\mu_s}(XF)|^2+
\kappa|\mathbb E_{\mu_s}(YF)|^2\ge0 .
$$

The finite-rank transfer has eigenvalue one on constants and eigenvalues $\kappa(1+c_s),\kappa(1-c_s)>0$ on $X+Y,X-Y$. It vanishes on the orthogonal complement of the three propagated functions in $L^2(\mu_s)$. Since the Gram determinant of $X,Y$ is $1-c_s^2>0$, the rank is exactly three. Changing $s$ interchanges the eigenvalues on $X+Y$ and $X-Y$, leaving the unordered spectrum identical. The reflection quotient is the three-dimensional span of $1,X,Y$. On that quotient the transfer is invertible and $-\log T_s$ is a finite self-adjoint matrix in units of the chosen time step. The centered reflection matrix on $X,Y$ has diagonal $\kappa(1+c_s^2)$, off-diagonal $2\kappa c_s$, and determinant $\kappa^2(1-c_s^2)^2>0$. Both measured channels have positive reflection norm for either sign.

Conditioned on the gauge variable, $\mathbb E_s[Y\mid x]=c_s x$. Conditioned on the complete Higgs profile, $\mathbb E_s[X\mid y,H_P]=s\epsilon yz$. Hence the pure gauge density for both slices relative to their product baseline is $1+\kappa(1+c_s^2)x_+x_-$. The pure Higgs density for both slices relative to their product baseline is $1+\kappa y_+y_-+\kappa\epsilon^2 y_+y_-z_+z_-$. The equality between signs therefore includes arbitrary gauge-only and full Higgs-only functions on the two slices, including Higgs observables that depend on orbit orientation. The time interaction changes the separate sectors' propagation relative to two independent copies.

The same-time response is $c_s$. The reflected-time response is $2\kappa c_s=c_s/2$. Both are connected since the one-point means vanish. For $s=+1$ the reflected-time response is in $(-0.03343628664,-0.03343628663)$. For $X_p=\cos(p)X$ it is in $(0.02211057281,0.02211057282)$. Both intervals reverse sign for $s=-1$.

## The restriction supplied by reflection positivity

For reflection-even source labels in the two-slice convention, Cauchy–Schwarz in the reflection form requires

$$
\big|\mathbb E[X_+Y_-]\big|^2
\ \le\ \mathbb E[X_+X_-]\,\mathbb E[Y_+Y_-]
$$

for the centered sources. If either pure reflected variance is zero then the mixed reflected entry vanishes. At fixed strictly positive diagonal entries this inequality permits either sign. The construction attains the two opposite values $\pm |c_s|/2$ with identical diagonals and full pure-sector laws. The bound describes positivity of the measured $2\times 2$ matrix. The three-square identity supplies reflection positivity on the whole slice algebra.

A distinct reflection prescription would identify the gauge binary variable with the reflected Higgs binary variable. The normalized one-slice $(x,y)$ table would then be the reflection kernel and have eigenvalues $1/2,c_s/2$. This prescription would require $c_s\ge0$ and select $s=-1$ after integrating out the orbit. The actual two-slice time reflection pairs gauge with gauge and Higgs with Higgs. If the sector-exchanging prescription also keeps $H_P$ as a shared reflection-fixed variable and allows arbitrary shared-orbit test functions, the odd eigenvalue in each conditional kernel is $s\epsilon z/2$. It is negative on an open set of positive measure for each sign. The distinction is between a chosen reflection on the particle labels and a time reflection of the copied spatial geometry.

## Scope of the four Chapter 39 questions

1. The model gives a Q1 non-identification result. The real Euclidean transfer positivity condition and the full separate laws allow two distinct finite gauge–Higgs kernels with the same arithmetic and spatial baseline. A derivation from the master action still needs to specify the conditional field measure, allowed interactions and time transfer or a link to its Lorentzian phase. The continuum matching thresholds, running, Higgs mass and electroweak-to-Planck scale remain open.
2. Q2 still requires the dynamical 4D chiral Weyl construction and a derivation selecting three families.
3. Q3 still requires the common-action Yukawa matrices, CKM/PMNS and neutrino readouts and a determination of the baryon-violating coefficient.
4. Q4 still requires continuum Lorentzian helicity-two dynamics, Newton normalization and the sign and magnitude of the cosmological constant.

The two equal copies, their time reflection, the bridge kernel and the rational coefficients $\epsilon=1/2,\kappa=1/4$ are model inputs fixed without experimental fitting. The finite transfer exists for this input and the four-question goal requires a common microscopic derivation of the physical quantities. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

With Python and python-flint 0.9.0, run the module directly from the downloaded archive.

    PYTHONPATH=ch39-omega-math-replay.zip python3 -B -m ch39-reflection-positive-wilson-higgs

The replay uses the full-orbit program, its expected results and the earlier four-state program as fixed at commit `ab5289292c169c77acd7c35600f5f4bb14ddee41`. The rational checks enumerate the two-slice probe law, verify the reflection kernel factorization and transfer action on the two centered modes, and check the full-orbit Higgs marginal pointwise by multi-affinity. The interval checks reconstruct the actual zeta zero, both phases, the baseline action, the orbit moments and the positive transfer eigenvalues using Arb. The command reproduces the certificate on standard output. [Replay code](ch39-reflection-positive-wilson-higgs.py) · [Exact formulas and intervals](ch39-reflection-positive-wilson-higgs.json)
