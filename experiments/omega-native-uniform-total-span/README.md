# Sharp native station cutoffs on a common time interval

There is a positive $`T_0`$, independent of the integer period cap $`P`$, such that the first arbitrary-phase window excluding the full normalized arithmetic Gram matrix has $`P+1`$ stations whenever $`0<P\Delta\le T_0`$. The preceding $`P`$-station window is attained by a finite mixture on one original ordered integer table. A reweighted prefix separator gives the upper cutoff. Randomly shifted blocks give the matching construction within a probability budget independent of $`P`$.

This is an extension of the fixed-cap [fixed-cap harmonic separator](https://github.com/the-omega-institute/trureturing-experiments/blob/41c6f84c080a167f5f229cb47a6f66922f9c4ae7/experiments/omega-native-rh-period-cap-extension/all-caps.md). The [pinned native guard and binary-word compiler](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#original-integer-dynamics-normalized-histories-and-simultaneous-cycles) are unchanged. The kernel input is the [pinned local cusp and its derivative bounds](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean#L24), in particular the private derivative identities at lines 36–51 and the bounds at lines 308–337. Write
```math
K(t)=M+\tfrac12 t\log t+ct+\rho(t),\qquad M=K(0)>0.
```
For $`0<t\le1/2`$, the pinned bounds give $`|\rho(t)|\le2t^2`$, $`|\rho'(t)|\le4t`$, and $`|\rho''(t)|\le4`$, with continuity and $`\rho(0)=0`$. Put $`u(t)=1-K(t)/M`$ and $`u_\ell=u(\ell\Delta)`$. Set
```math
T_0=\min\{1/100,\ e^{-60-2c},\ T_1\},
```
where $`T_1\in(0,1/100]`$ is chosen so that $`0\le u(t)<1/2`$ throughout $`0\le t\le T_1`$. Such a choice exists by continuity at zero and the negative sign of $`K'`$ for small positive $`t`$.

## A separator whose negative trace grows with the cap

Let $`m=\lceil P/2\rceil-1`$, $`h=(1,\ldots,1)^T\in\mathbb R^P`$, and $`a_j=\chi_j-(2j/P)h`$, where $`\chi_j`$ indicates the first and last $`j`$ increment positions. Define
```math
w_j=\frac{1}{2j}+\frac2P,\qquad
 W_P=\sum_{j=1}^{m} w_j a_j a_j^T-\frac12hh^T .
```
The form of $`W_P`$ is nonnegative on every space $`E_p`$ of length-$`P`$ vectors repeating a zero-sum $`p`$-block, $`1\le p\le P`$. Indeed, adding entire blocks embeds $`E_p`$ in $`E_q`$ for the largest multiple $`q\le P`$ of $`p`$, and $`q>P/2`$. Reversal preserves $`E_q`$ and $`W_P`$ annihilates its antisymmetric part, so take a symmetric vector $`v\in E_q`$. Put $`r=P-q`$, $`s=h^Tv`$, $`A_j=\sum_{i=0}^{j-1}v_i`$, and $`y_j=A_j-js/P`$. The last $`r`$ entries sum to $`s`$ and reflect to the first $`r`$. Periodicity makes those first $`r`$ entries palindromic. Consequently $`A_r=s`$, $`a_j^Tv=2y_j`$, and $`y_j+y_{r-j}=(1-r/P)s`$ for $`0\le j\le r`$. When $`r=0`$, $`s=0`$ and the form is already nonnegative.

For $`r\ge1`$, set $`x=r/P<1/2`$ and $`d=1-x`$. The function $`w_j^{-1}=j/(1/2+2j/P)`$ is concave as a function of positive $`j`$, since its second derivative is negative. Thus
```math
w_j^{-1}+w_{r-j}^{-1}\le 2w_{r/2}^{-1}=\frac{r}{1/2+x}.
```
Weighted Cauchy–Schwarz gives $`w_j y_j^2+w_{r-j}y_{r-j}^2\ge(1/2+x)d^2s^2/r`$. Summing and adding the endpoint $`w_r y_r^2=(1/2+2x)d^2s^2/r`$ yields
```math
\sum_{j=1}^r w_j y_j^2
 \ge \left(\frac{1/2+x}{2}+\frac{1/2+3x}{2r}\right)d^2s^2
 \ge\frac18s^2.
```
This includes $`r=1`$ with an empty interior sum. The last inequality uses that $`(1/2+x)(1-x)^2`$ decreases from $`1/2`$ to $`1/4`$ on $`[0,1/2]`$, by its derivative $`-3x(1-x)`$. Thus $`4\sum_j w_j y_j^2-s^2/2\ge0`$. The trace is
```math
\operatorname{tr} W_P
 =m+\frac{m(m+1)}P-\frac{4m(m+1)(2m+1)}{3P^2}-\frac P2\le-P/12 .
```
For $`P=2n`$ its value is $`-(n+1)(n+2)/(6n)`$. For $`P=2n+1`$ its value is $`-(2n^2+8n+3)/(6(2n+1))`$. These give the inequality also at caps one and two.

## Uniform exclusion

Write $`T=P\Delta`$, $`L=\log(1/T)-2c`$, $`f(x)=-x\log x`$ with $`f(0)=0`$, and $`G_{ij}=K((j-i)\Delta)/M`$ for $`0\le i,j\le P`$, with the even kernel. On these lags,
```math
u_\ell=\frac{T}{2M}\left(\frac{\ell}{P}L+f(\ell/P)\right)-\frac{\rho(\ell\Delta)}{M}.
```
Let $`R`$ be the adjacent station-difference matrix. If $`H`$ is an admissible expected Gram matrix, every real coordinate of the native increments lies in $`E_p`$ on a path of tagged period $`p`$. Summing the form on four coordinates and taking expectations yields $`\operatorname{tr}(W_P RHR^T)\ge0`$.

For $`t_j=j/P`$ and $`d_j=1-2t_j`$, the station vectors are $`R^Th=e_P-e_0`$ and $`R^Ta_j=e_j-e_{P-j}+d_j(e_P-e_0)`$. Pairing these in the target Gram matrix gives the exact evaluation
```math
\operatorname{tr}(W_P RGR^T)=
 \sum_{j=1}^m w_j[2u_{P-2j}+4d_j(u_j-u_{P-j})+2d_j^2u_P]-u_P.
```
In particular the cross term uses $`2(u_j-u_{P-j})`$ as the inner product of the two station differences. The normalized linear lag profile contributes $`(2/P)\operatorname{tr}(W_P)L`$ after dividing the evaluation by $`T/(2M)`$, since $`-R(|i-j|)R^T=2I_P`$.

For the logarithmic profile define $`g(t)=2f(1-2t)+4(1-2t)(f(t)-f(1-t))`$ for $`0<t<1/2`$. The endpoint terms vanish because $`f(1)=0`$. Since $`f(1-2t)\le2t`$ and $`f(1-t)\ge0`$, one has $`g(t)\le4t(1+\log(1/t))`$. Therefore the contribution is at most
```math
\sum_{j=1}^m w_j g(t_j)
 \le \frac6P\sum_{j=1}^m (1+\log(1/t_j))
 \le 6\int_0^{1/2}(1+\log(1/t))\,dt
 =3(2+\log 2)<9.
```
The integral dominates the right-endpoint sum because its integrand decreases.

To bound the remainder uniformly in $`P`$, write $`x=tT`$ and $`d=1-2t`$. The remainder bracket is
```math
2\rho(T-2x)+4d(\rho(x)-\rho(T-x))+2d^2\rho(T).
```
Regroup the terms to make their cancellation at $`t=0`$ explicit.
```math
2(\rho(T-2x)-\rho(T))
 +4d(\rho(x)-[\rho(T-x)-\rho(T)])
 +2(1-d)^2\rho(T).
```
The bounds $`|\rho'|\le4T`$ and $`|\rho(x)|\le2x^2`$ bound its absolute value by $`T^2(32t+24t^2)\le44tT^2`$. Also $`\sum_j w_j t_j=P^{-1}\sum_j(1/2+2t_j)\le3/4`$. Including the endpoint $`|\rho(T)|\le2T^2`$, the total absolute contribution after normalization by $`T/(2M)`$ is at most $`70T`$.

For $`0<T\le T_0`$ one has $`L\ge60`$. The normalized target pairing is at most $`-L/6+9+70T\le-3/10`$. This excludes exact matching on $`P+1`$ stations. For a quantitative version, the absolute sum of the off-diagonal entries of $`R^TW_PR`$ is at most
```math
1+12\sum_j w_j\le13+6H_m,\qquad H_m=\sum_{j=1}^{m}\frac1j,\quad H_0=0 .
```
This uses at most four unit-bounded coordinates in $`R^Ta_j`$ and the two nonzero coordinates in $`R^Th`$. Both Gram diagonals are one, so every admissible law has maximum pair error at least $`3T/[20M(13+6H_m)]`$. All calculations include $`P=1,2`$, where no prefix terms occur.

## Matching with a bounded probability budget

For $`P\ge2`$, set $`N=P-1`$, $`D_\ell=u_\ell-u_{\ell-1}`$ for $`1\le\ell\le N`$, and $`D_{N+1}=0`$. On $`0<t\le T_0`$ one has
```math
K'(t)=\tfrac12(\log t+1)+c+\rho'(t)<0,\qquad
 K''(t)=\frac1{2t}+\rho''(t)>0
```
by the bounds defining $`T_0`$. Continuity at zero extends the resulting increase and concavity of $`u`$ over $`[0,T_0]`$. Thus $`\beta_k=D_k-D_{k+1}\ge0`$, and telescoping gives $`u_\ell=\sum_{k=1}^N \beta_k\min(\ell,k)`$ for $`0\le\ell\le N`$, including $`\sum_{k=1}^N k\beta_k=u_N`$.

For a fixed $`k`$, partition the integer line into length-$`k`$ blocks with a uniformly random offset modulo $`k`$, and label each of the finitely many blocks that meet the $`P`$-station window independently and uniformly by one of the two orthogonal native labels. The pair of sites at lag $`\ell`$ lies in different blocks with probability $`\min(\ell,k)/k`$. Conditional on different blocks, the loss is one with probability $`1/2`$ and zero otherwise. This mixture has expected loss $`\min(\ell,k)/(2k)`$. Give it weight $`2k\beta_k`$. The total weight over $`k`$ is $`2u_N<1`$. Add a constant observation at the remaining weight.

For each of the finite binary words in this law, use the original two-label native compiler and give it exact tagged period $`P`$. The word can repeat earlier as an observation because the prime addresses still force its full first return at $`P`$. All the words share one table by distinct prime addresses. The constant observation may use the same compiler or a two-address hold cycle. This gives the required exact Gram match on $`P`$ stations and on all shorter windows by restriction. At $`P=1`$ the identity row alone supplies the one-station match. Thus $`P+1`$ is the first excluded window on the entire common total-span range $`0<P\Delta\le T_0`$.

The witness and matching construction depend on the local cusp and its bounded derivatives. The separate universal rank and all-spacing statement in the base proof uses the frozen RH declaration through the strict Gram theorem. This total-span result makes no optimality claim for $`T_0`$.
