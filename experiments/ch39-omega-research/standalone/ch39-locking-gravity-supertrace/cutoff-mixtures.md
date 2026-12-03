# The single cutoff is optimal among common positive cutoff mixtures

For each of the six preselected actual zeta zeros numbered 11485–11490, fix the matched $SU(5)\times SU(10)$ locking spectrum and the minimally coupled signed one-loop action at the [single-cutoff pin][single]. Fix $M_P=G_{\rm meas}^{-1/2}$ and set the bare Einstein and volume coefficients and the absolute tree vacuum energy to zero. Let $X=Q^2/M_P^2$ have any probability law $\mu$ on positive finite cutoffs. Use the same law in both Chapter 11 moments. For that zero, the condition $\mathbb E_\mu[A(X)]=2\pi$ gives

$$
\mathbb E_\mu[B(X)]\ \ge\ B(x_*)+124\,\mathbb E_\mu[(X-x_*)^2],
\qquad
\Lambda G\ \le\ -\frac{B(x_*)}{4\pi}
                 -\frac{31}{\pi}\,\mathbb E_\mu[(X-x_*)^2].
$$

Here $A(x_*)=2\pi$ at the unique single cutoff. The minimum of $\mathbb E[B]$ and the maximum of $\Lambda G$ are attained only by $\mu=\delta_{x_*}$. The upper bound at that atom is strictly below $-47.67631$ at all six zeros. The penalty also bounds the loss in terms of $\operatorname{Var}(X)$ when finite. For a law supported on $[1/50,\infty)$ the coefficient $124$ in the first inequality can be replaced by $439/2$. This is a conditional written proof with rational and directed interval replay. [Chapter 11 prescription][ch11] · [Pinned spectrum and one-cutoff proof][single]

## Cutoff moments and endpoints

Write $z_i=m_i^2/M_P^2$. Include multiplicities in the sums below and set $z_c=1/5{,}000{,}000$. The pin supplies $0\le z_i<z_c$. The matched signed census gives

$$
\alpha:=\sum_i\alpha_i=\frac{23}{6},\quad
\alpha_+:=\sum_{\alpha_i>0}\alpha_i=\frac{404}{6},\quad
\alpha_-:=\sum_{\alpha_i<0}|\alpha_i|=\frac{381}{6},\quad
g:=\sum_i g_i=446,\quad g_+=656,\quad g_-=210 .
$$

Here $g_+$ sums the positive $g_i$ and $g_-$ sums the absolute negative $g_i$. For $E_n(u)=\int_1^\infty e^{-ut}t^{-n}\,dt$, the two moments are

$$
A(x)=x\sum_i\alpha_i E_2(z_i/x)
     =\int_{1/x}^\infty t^{-2}F_R(t)\,dt,\qquad
B(x)=x^2\sum_i g_i E_3(z_i/x)
     =\int_{1/x}^\infty t^{-3}F_0(t)\,dt,
$$

where $F_R(t)=\sum_i\alpha_i e^{-z_it}$ and $F_0(t)=\sum_i g_i e^{-z_it}$. The common regulator in dimensionless proper time is $W(t)=\mu([1/t,\infty))$. Integrating the two heat integrands against $W$ agrees with averaging the hard cutoffs. To justify exchange of integrals, each trace is continuous and strictly positive near $t=0$, where it has its positive ultraviolet census. On $t\ge\epsilon>0$ both heat integrands are absolutely integrable because the sums are finite and $z_i\ge0$. Tonelli on the positive near-zero part and Fubini on the remaining part give the identities, including extended integrals.

At $x=0$ the continuous extension is $A(0)=B(0)=0$ by $0\le E_n(u)\le1/(n-1)$. The massless terms give $A(x)/x\to1/3$ and $B(x)/x^2\to-61/2$ as $x\downarrow0$. The theorem also allows an atom at $x=0$, which contributes zero to both moments. At infinity $A(x)/x\to23/6$ and $B(x)/x^2\to223$ by dominated convergence on each $E_n$. Consequently $A$ and $B$ have bounded negative parts, and the finiteness of their means is equivalent to finiteness of $\mathbb E[X]$ and $\mathbb E[X^2]$, respectively. An atom at $x=\infty$ would make the Newton mean infinite. An unbounded law on finite cutoffs is allowed. If its second moment is infinite and its Newton mean is finite, $\mathbb E[B]=+\infty$ and it supplies no finite vacuum coefficient. The minimization can include it with extended value $+\infty$.

## Global supporting line

The pinned argument proves existence and uniqueness of $x_*$. Its replay encloses $1.280270<\sqrt{x_*}<1.280272$. Squaring the exact decimal endpoints gives the coarser rational bracket $L<x_*<U$ with $L=1639/1000$ and $U=41/25$. Differentiation at the proper-time lower endpoint gives

$$
A'(x)=\sum_i\alpha_i e^{-z_i/x},\qquad B'(x)=x\sum_i g_i e^{-z_i/x}.
$$

Let $u_* = z_c/L$. From $0\le1-e^{-u}\le u$,

$$
0<\alpha-\alpha_+u_*\le A'(x_*)\le\alpha+\alpha_-u_*,
\qquad
L(g-g_+u_*)< B'(x_*)< U(g+g_-u_*).
$$

The rational comparisons $L(g-g_+u_*)>190(\alpha+\alpha_-u_*)$ and $U(g+g_-u_*)<192(\alpha-\alpha_+u_*)$ certify $190<\lambda<192$ for $\lambda=B'(x_*)/A'(x_*)$. To bound the intercept $J=B(x_*)-\lambda\,2\pi$, use $0\le 1/2-E_3(u)\le u$, which follows by integrating $1-e^{-ut}\le ut$. The positive weights can only decrease $B$ from its massless value. The negative weights can increase it by at most $g_-z_c x$. Hence

$$
J\le 223U^2+210z_cU-190\cdot2(157/50)<-593 ,
$$

using $\pi>157/50$.

Put $D(x)=B(x)-\lambda A(x)-J$. At $x_*$ both $D$ and $D'$ vanish. For $x>0$ each $\alpha_i$ contributes $\alpha_i(z_i/x^2)e^{-z_i/x}$ to $A''$, so $A''(x)\le\alpha_+z_c/x^2$. In $B''$ each $g_i$ is multiplied by $(1+u)e^{-u}$ with $u=z_i/x$. Since

$$
0\le1-(1+u)e^{-u}=\int_0^u te^{-t}\,dt\le u^2/2,
$$

only the positive $g_i$ can lower $B''$ from $446$, and $B''(x)\ge446-656(z_c/x)^2/2$. With $d=1/50$ the rational lower bound on $[d,\infty)$ is

$$
D''(x)\ge 446-328(z_c/d)^2-192\alpha_+z_c/d^2>439 .
$$

The integral Taylor formula on the segment from $x_*$ to $x$ gives $D(x)\ge(439/2)(x-x_*)^2$ throughout that interval. For $0\le x<d$ the elementary bounds $A(x)\le\alpha_+x$ and $B(x)\ge-105x^2$ give

$$
D(x)>593-192\alpha_+d-105d^2=334.398>124U^2\ge124(x-x_*)^2.
$$

This proves strict support away from $x_*$ and a global quadratic lower bound. Averaging the supporting line at $\mathbb E[A]=2\pi$ gives exactly $B(x_*)$. Averaging the gap gives the stated penalty and forces concentration at $x_*$ at equality. The rational estimates apply over the whole half-line. The three two-atom tests per zero in the replay are numerical checks of the formulas for mean normalization and spread.

## Additive Regge coefficient and scope

For the same additive bare Regge branch, the pin encloses $2.34<b=G_{\rm bare}^{-1}/M_P^2<2.36$. The estimate $1-e^{-ut}\le\sqrt{ut}$ gives $E_2(u)\ge1-2\sqrt u$, while $E_2(u)\le1$. Using these bounds on the positive and negative $\alpha_i$, respectively, gives

$$
A(x)\ge\alpha x-2\alpha_+\sqrt{z_c x}\ge-\frac{\alpha_+^2z_c}{\alpha},
\qquad
\frac{A(x)}{2\pi}>-0.00007 .
$$

Thus $b+\mathbb E[A]/(2\pi)>2.33993$ for every law with a finite Newton coefficient, including the optional zero endpoint. An infinite Newton coefficient also fails measured-$G$ matching. [Pinned bare Regge identification and interval bounds][single]

The law weights the hard cutoffs of the signed determinant with fixed masses and weights. Its positivity acts on the regulator. The underlying $F_0(t)$ approaches $-61$ at large $t$ and takes negative values. An unsigned Laplace trace of a nonnegative mass measure stays nonnegative for all $t>0$. Allowing arbitrarily many cutoff atoms, continuous laws or unbounded cutoff support preserves the fixed census. Allowing extra field degrees of freedom changes the census. For example, $N$ additional massless Weyl singlets formally add $Nx/6$ to $A$ and $-Nx^2$ to $B$. For $N>381$ the modified $A$ is strictly increasing from zero and tends to infinity, since its derivative is at least $(N-381)/6$. The modified $B$ is bounded above by $(328-N)x^2<0$ for positive $x$. That altered spectrum admits positive $\Lambda G$ at measured $G$ under the same pure-induction formulas.

This closes the common positive cutoff-mixture loophole in the specified Question 4 test. Measured $G$ enters as an input. A microscopic derivation of the regulator, the spin-two limit, the absolute volume and curvature terms, and the ultraviolet validity of the one-loop action remains open. Questions 1–3 retain their own derivation gaps, including gauge and Higgs matching, the chiral generation count, and flavor and proton selection. All four questions remain open as a common-action derivation. [Original four questions][questions]

## Replay

Save [replay.py](replay.py) and run the following command with Python, NumPy, SymPy and python-flint. The verified versions are NumPy 2.5.4, SymPy 1.14.0 and python-flint 0.9.0.

~~~sh
python3 -B replay.py
~~~

The program fetches eight small hash-pinned inputs from two fixed commits. With **--pins DIRECTORY** it reads the same eight filenames locally and verifies the same hashes. It repeats the original shell, Hessian, matched-spectrum and bare-branch checks, evaluates each Newton root and vacuum bound in Arb, then checks the support-line constants in exact rational arithmetic and encloses the actual slope and intercept in Arb. It also verifies three Newton-normalized two-atom laws for each zero, one including the $x=0$ endpoint.

[single]: https://github.com/the-omega-institute/trureturing-experiments/blob/8a5804de60e7dc26277c3913c9654073b1be9847/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md
[ch11]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch11-induced-gravity-and-dark-energy.md#sec-ch11-visible-spectrum-gap
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/README.md#L13-L19
