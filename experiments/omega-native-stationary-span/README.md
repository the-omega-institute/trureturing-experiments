# Stationary half-windows and the sine separator

This extends the [fixed-cap stationary cutoff](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#exact-short-window-matching-for-every-fixed-cap). For every cap $`P`$, let $`r=\lfloor P/2\rfloor`$. There is a positive $`T_*`$ independent of $`P`$ such that, when $`0<P\Delta\le T_*`$, the first $`r+1`$ stationary observations can exactly match the normalized pinned arithmetic Gram target under one original native table. The earlier sine separator has a parity-dependent sign transition on the exponential scale in the total span. It has the wrong sign at every sufficiently small fixed positive total span for all sufficiently large caps. Exclusion at lag $`r+1`$ on the full common span requires further evidence.

## A property of the target second differences

Use the positive mass $`M=K(0)`$, loss $`u(t)=1-K(t)/M`$, and remainder $`\rho(t)`$ of the [pinned cusp](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelCusp.lean#L24). Write $`u_j=u(j\Delta)`$, $`D_j=u_j-u_{j-1}`$, $`\beta_k=D_k-D_{k+1}`$ for $`k<r`$, and $`\beta_r=D_r`$. The previously used derivative bounds make $`u`$ increasing and concave on a small interval beginning at zero. Thus the $`\beta_k`$ are nonnegative and $`u_\ell=\sum_{k=1}^r\beta_k\min(\ell,k)`$ for $`0\le\ell\le r`$.

For the interior coefficients $`1\le k<r`$, $`k\beta_k`$ is decreasing on a common sufficiently small interval. In fact
```math
k\beta_k=\frac{\Delta}{2M}\int_{-1}^1(1-|v|)\frac{k}{k+v}\,dv
   +\frac{\Delta^2}{M}\int_{-1}^1(1-|v|)k\,\rho''((k+v)\Delta)\,dv .
```
This follows by integrating the second derivative against the tent weights. At $`k=1`$ the factor $`1-|v|`$ cancels the endpoint singularity, so the identity follows by truncating the integrals at the zero endpoint and using continuity and $`t\log t\to0`$. Pairing $`v,-v`$ in the first integral gives $`2k^2/(k^2-v^2)`$, decreasing in $`k`$ at every fixed $`0<v<1`$. For the second, the pinned $`\rho''(0^+)=(M-7)/4`$ is strictly negative by the bound $`M<1`$ in [the pinned source](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/ZeroData/ActualReciprocalSquareBounds.lean#L132). In particular $`\rho''\le-1`$ for sufficiently small positive $`t`$. The pinned formula for $`D_2`$ gives
```math
\rho''(t)=K(t)/4-e^{t/2}+Q(t),\qquad
 Q(t)=\frac{e^{-t/2}}{e^{2t}-1}-\frac1{2t}.
```
The exponential quotient has a simple pole of residue $`1/2`$, so $`Q`$ extends analytically at zero. Since $`K'<0`$ near zero, $`\rho'''=K'/4-e^{t/2}/2+Q'`$ has a finite upper bound $`B\ge0`$ there. At fixed $`v>-1`$, the derivative in real $`k\ge1`$ of $`k\rho''((k+v)\Delta)`$ is at most $`-1+k\Delta B<0`$ if the common span is small enough. This proves the claimed decrease of $`k\beta_k`$ for $`k<r`$.

## Exact matching by cyclic partitions

The case $`P=1`$ uses a constant singleton. Suppose $`P\ge2`$. For $`k<r`$, put $`a_k=\lfloor r/k\rfloor`$ and $`d_k=r-a_k k`$. Partition a $`P`$-cycle into $`a_k`$ contiguous blocks of size $`k`$, a block of size $`d_k`$ when nonzero, and a single block of size $`P-r`$. Assign each block an independent fair label from the two orthogonal native labels. Launch at a uniformly random cyclic phase. A contiguous block of size $`b`$ contributes $`\min(\ell,P-\ell,b,P-b)`$ exits under an $`\ell`$-shift. This follows by subtracting from its size its overlap under the shift, including the possible wrapped overlap. Thus the expected loss of this component at $`0\le\ell\le r`$ is
```math
\frac{a_k\min(\ell,k)+\min(\ell,d_k)+\min(\ell,r)}{2P}.
```
For $`k=r`$ use simply the two blocks $`r,P-r`$, with loss $`\min(\ell,r)/P`$. Fair independent labels account for the factor $`1/2`$.

Set $`z_k`$ for $`k=r-1,\ldots,1`$ in descending order by
```math
z_k=\beta_k-\sum_{j>k,\ d_j=k}\frac{z_j}{a_j}.
```
Whenever $`d_j=k`$ one has $`a_jj=r-k`$, so $`z_j/a_j\le k\beta_k/(r-k)`$, using the monotonicity and the already established $`0\le z_j\le\beta_j`$. The distinct positive integers $`a_j`$ are at most $`(r-k)/(k+1)`$, and the total subtraction is at most $`k\beta_k/(k+1)`$. The descending induction therefore proves $`0\le z_k\le\beta_k`$. Now set $`z_r=\beta_r-\sum_{j<r}z_j/a_j`$. Since $`a_j\ge r/(2j)`$, writing $`x=r\Delta`$ and using $`D_r\ge\Delta u'(x)`$ gives
```math
\sum_{j<r}z_j/a_j\le\frac{2}{r}(u_r-rD_r)
 \le\frac{2}{r}\bigl[u(x)-xu'(x)\bigr]\le\frac{\Delta}{M}(1+12x).
```
The last inequality uses $`|\rho|\le2x^2`$, $`|\rho'|\le4x`$. On the other hand
```math
D_r\ge\frac{\Delta}{M}\bigl[\tfrac12\log(1/T_*)-\tfrac12-|c|-4T_*\bigr].
```
Choosing the fixed $`T_*`$ sufficiently small makes $`z_r\ge0`$. The case $`r=1`$ also has $`z_r=\beta_r`$.

Use weights $`2Pz_k/a_k`$ for the $`k<r`$ partitions and $`Pz_r`$ for the $`r`$-partition. The descending identities give each required coefficient of $`\min(\ell,k)`$ exactly. The total nonconstant weight is at most $`(4P/r)\sum_k k\beta_k\le12u_r`$, since $`P/r\le3`$. Shrink $`T_*`$ if needed so $`12u(T_*)<1`$. Assign the remaining mass to a constant path. All labelings are finite and can be compiled on one table with globally distinct prime addresses for their exact tagged $`P`$-cycles. Uniform phase conditional on each cycle makes the full law stationary, and the paired losses match for all $`\ell\le r`$.

## The sign of the existing stationary separator

For $`P\ge2`$, put $`n=r+1`$, $`s=2n-P\in\{1,2\}`$, $`\alpha=\pi/n`$, and $`\delta_P=\cos\alpha-\cos(2\pi/P)>0`$. The [original stationary separator](https://github.com/the-omega-institute/trureturing-experiments/blob/79228118f70b2c87af69556c0654f08b436b698a/experiments/omega-native-rh-period-cap/README.md#a-stationary-separator-on-the-first-additional-station) is the polynomial
```math
B_P(\theta)=(\cos(2\pi/P)-\cos\theta)
      \left|\sum_{a=1}^{n-1}\sin(a\alpha)e^{i(a-1)\theta}\right|^2.
```
Each permitted stationary law has nonnegative value under the corresponding functional $`\mathcal L_P(U)=t_0U_1+\sum_{k=1}^{n-1}t_k(U_{k+1}-2U_k+U_{k-1})`$, where $`B_P=t_0+2\sum_{k=1}^{n-1}t_k\cos(k\theta)`$. The reason is that the stationary Fourier spectrum is supported on roots of orders at most $`P`$. Away from the root one each such root has angle of absolute value at least $`2\pi/P`$ and hence $`B_P\ge0`$. The functional integrates $`(1-\cos\theta)B_P(\theta)`$, which vanishes at the root one as well.

Let
```math
Q_k=\sum_{a=1}^{n-1-k}\sin(a\alpha)\sin((a+k)\alpha)\quad(0\le k<n),
 \qquad Q_n=0,
```
where an empty sum vanishes. Then $`Q_0=n/2`$ by summing $`\sin^2(a\alpha)=(1-\cos(2a\alpha))/2`$ over the $`n`$ roots. The sine recurrence gives
```math
Q_{k-1}+Q_{k+1}=2\cos\alpha\,Q_k+\sin\alpha\sin(k\alpha)
 \quad(1\le k<n).
```
To see the boundary term, extend the summands of $`Q_{k+1}`$ to the range $`1,\ldots,n-1-k`$ using $`\sin(n\alpha)=0`$. Only $`Q_{k-1}`$ then has one extra summand, $`\sin((n-k)\alpha)\sin((n-1)\alpha)=\sin(k\alpha)\sin\alpha`$. The identity includes $`k=n-1`$ with the central sum empty. Consequently
```math
t_0=-\delta_P n/2,\qquad
 t_k=-\delta_P Q_k-\tfrac12\sin\alpha\sin(k\alpha)\quad(1\le k<n).
```

On the target use $`T=P\Delta`$ and the full local cusp. Let $`g_k=(k+1)\log(k+1)-2k\log k+(k-1)\log(k-1)`$, with $`0\log0=0`$. Then
```math
\frac{2M}{\Delta}u_1=\log(1/T)+\log P-2c+O(\Delta),\qquad
 \frac{2M}{\Delta}(2u_k-u_{k+1}-u_{k-1})
      = g_k+2\Delta\,J_k,
 \quad J_k=\int_{-1}^1(1-|v|)\rho''((k+v)\Delta)\,dv .
```
These apply up to $`k=n-1`$ when $`T\le1/2`$. Here $`|J_k|\le4`$. The $`g_k`$ are positive, $`g_1=2\log2`$, and $`g_k=1/k+O(k^{-3})`$ for $`k\ge2`$, by pairing the tent-integral factors $`(k+v)^{-1}+(k-v)^{-1}=2k/(k^2-v^2)`$. The normalized value of interest is $`A(P,\Delta)=(2MP/\Delta)\mathcal L_P(u)`$. Substitution gives the following form uniform for $`0<T\le1/2`$:
```math
A(P,\Delta)=-a_P[\log(1/T)+\log P-2c+O(\Delta)]
      +\pi\operatorname{Si}(\pi)+o_{P\to\infty}(1)+O(T).
```
Here $`a_P=P\delta_P n/2`$ and $`Pa_P\to\pi^2s`$ along each parity, with $`\operatorname{Si}(\pi)=\int_0^\pi \sin(x)/x\,dx`$.
Here the $`O(T)`$ can be bounded by $`4\pi T`$, with the remaining errors tending to zero uniformly in the specified interval apart from the displayed logarithmic term. Indeed $`0\le Q_k\le Q_0`$ by Cauchy–Schwarz, so the $`P\delta_P Q_k(g_k+2\Delta J_k)`$ terms sum in absolute value to $`O((\log P+T)/P)`$. For the sine terms, $`P\sin\alpha/2\to\pi`$ and $`P\sin\alpha/2\le\pi`$. The $`J_k`$ contribution is at most $`8\pi\Delta(n-1)\le4\pi T`$. In the $`g_k`$ sum replace $`g_k`$ by $`1/k`$: the absolute error tends to zero by $`\sin(k\alpha)\le k\alpha`$ and the summable bounds just given. The sum $`\sum_{k=1}^{n-1}\sin(k\pi/n)/k`$ is a Riemann sum for $`\int_0^1\sin(\pi x)/x\,dx`$, including the continuous extension at zero. Finally
$`\delta_P=2\sin((\alpha+2\pi/P)/2)\sin((2\pi/P-\alpha)/2)`$ and $`2\pi/P-\alpha=2\pi s/[P(P+s)]`$, giving the stated parity limit.

For $`T\to0`$ with $`\log(1/T)/P\to\gamma\ge0`$ along fixed parity,
```math
A(P,\Delta)\longrightarrow\pi\operatorname{Si}(\pi)-\pi^2s\gamma .
```
Define $`\gamma_s=\operatorname{Si}(\pi)/(\pi s)`$, about $`0.295`$ for even $`P`$ and $`0.589`$ for odd $`P`$. The separator excludes the target when $`\gamma>\gamma_s`$ and has positive target value when $`0\le\gamma<\gamma_s`$. More uniformly, for any fixed $`\eta>0`$ the target value is negative throughout $`0<T\le e^{-(\gamma_s+\eta)P}`$ for all sufficiently large $`P`$ of that parity. This follows directly from the uniform formula, using $`a_P>0`$ to bound the logarithmic term by its value at the largest permitted $`T`$. The matching construction above then yields the sharp stationary cutoff $`r+2`$ throughout this range. When $`T`$ is a sufficiently small fixed positive number, the logarithmic term tends to zero and the normalized target value has positive lower limit by the $`4\pi T`$ bound. This sign obstruction applies to the original certificate. Exact matching through lag $`r+1`$ on the wider span, other certificates at that lag, and optimality of the exponential scale remain open.
