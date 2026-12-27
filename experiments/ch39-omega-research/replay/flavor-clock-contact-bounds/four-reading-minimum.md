# Four exact arithmetic readings and flavor stationarity at the least common scale

The minimum in the fixed cut-9 three-window model on classical RH is $41312660.323793619846036\ldots$. The unique probability law is supported on zero indices $8359,1674658651,1674669536,6025351203,6025394141$. Their respective masses are approximately $0.000000002634162360,0.2611727597,0.02072218340,0.5220987495,0.1960063048$. The bound exceeds the continuous relaxation by only $0.0128462322788530\ldots$, compared with an excess near $15.10$ in the older feasible example. The fifth arithmetic reading under the extremal law is $0.9632783066368960249\ldots$.

The quark readouts are evaluated on that unique law. Its effective RMS $|V_{ub}|$ is $43.93555738\%$ below the reference, and mean $|V_{ub}|^2$ is $68.56778274\%$ below. Mean $|V_{cb}|^2$ is $0.46798962\%$ above reference, and mean $J$ is $63.72311149\%$ below. In the former five-site witness at $41312675.40982\ldots$, the RMS deficit was about $8.0003\%$. Lowering the scale selects different sites and different flavor responses.

The two disjoint contiguous scans covered $11,264+43,520$ indexed zeros, with 85 and 326 three-mode candidates and four and thirteen full physical solves. Their sorted accepted hits bracket both interior contacts. All numerical equalities and signs in the endpoint calculation are enclosed at 640 and 896 bits. This is a written extremal argument with interval checks.

Assume classical RH. Use the three fixed cut-9 windows and the same positive spectral law for the four whole-spectrum reference readings and the stationary point of the reference quark-mixing log-determinant. Below, scale and quark-probability values concern that model.

**From four readings to a quartic interpolant.** Put $h_0=\gamma_{8359}$, $b=(A/h_0)^2$, $x=(A/\gamma)^2$, and $D(x)=\prod_{j=1}^4(1+j^2x)$. The four readings and normalization determine the five moments $N_k=\int x^k\,dp/D(x)$, $0\le k\le4$. The mean log-determinant derivative is the mean of $R(x)=D(x)\sum_i s_i x/(1+\lambda_i x)$ in the cleared measure. The pinned model parameters obey $s_1,s_2>0>s_3$ and $0<\lambda_1<\lambda_2<\lambda_3<1$. For any five interpolation nodes $x_j$ the quartic interpolant $Q$ has the exact remainder
$$
 R(x)-Q(x)=\prod_{j=1}^5(x-x_j)
 \sum_{i=1}^3 \frac{s_i\prod_{k=1}^4(k^2-\lambda_i)}
 {(1+\lambda_i x)\prod_{j=1}^5(1+\lambda_i x_j)}.
$$
It follows by division into polynomial and simple-pole terms. Repeated nodes use the corresponding derivatives. If the sum on the right at $x=0$ is positive, multiplying it by $1+\lambda_3 x$ shows positivity for every $x\ge0$.

**Why the continuous endpoint is a lower bound.** At fixed $b$ define the tilted moments $T_k=bN_k-N_{k+1}$, $0\le k\le3$. Solve $c_0 T_k+c_1T_{k+1}=-T_{k+2}$ for $k=0,1$. The roots $a,v$ of $z^2+c_1z+c_0$ are the interior Radau contacts. The quadrature on $a,v,b$ matches moments through degree four. The replay brackets a root $b_c$ of its mean derivative, confirms positive weights and $0<a<v<b_c$, and verifies the positive pole sum at $x=0$ for the multiset $a,a,v,v,b_c$. On $[0,b_c]$ the interpolation remainder is nonpositive. The interpolant has mean zero there for any law with the requisite moments. Every stationary law must therefore be supported on $a,v,b_c$. Moment uniqueness and positivity force mass on $b_c$. This excludes any smaller scale, including laws of unbounded finite support, since their $x$ endpoints would be strictly smaller.

**What the zero gaps contribute.** Certify the two adjacent accepted ordinates around each interior contact using contiguous blocks of actual indexed positive zeta zeros, starting at $\lfloor N_\zeta(A_c/\sqrt v)\rfloor$ and $\lfloor N_\zeta(A_c/\sqrt a)\rfloor$. For any trial $b$, form the five nodes $x_j=b(h_0/\gamma_j)^2$ on the two pairs and the first accepted ordinate. Each pair factor $(x-x_j)(x-x_{j+1})$ is nonnegative on the whole dictionary, and $x-b\le0$. Thus the quartic through the five physical sites majorizes $R$ whenever the pole sum is positive. Its mean is fixed by $N_0,\ldots,N_4$. Lagrange interpolation gives physical weights
$$
 p_i(b)=D(x_i)\,\frac{\sum_{k=0}^4(-1)^k e_k(x_1,\ldots,\widehat{x_i},\ldots,x_5)N_{4-k}}
 {\prod_{j\ne i}(x_i-x_j)}.
$$
The replay evaluates the mean $\sum_i p_i(b)g(x_i)$ after multiplication by the positive factor $b^4\prod_{i,j}(1+\lambda_jx_i)$. Its polynomial numerator is negative at $b_c$ and has positive derivative up to the bracketed root $b_*$. The pole sum stays positive throughout this interval. This excludes every scale strictly below the stated minimum. At the root, the five weights are strictly positive and satisfy all four original clock equations and the stationary derivative. All other physical sites give strict slack, including the limiting point $x=0$. Equality therefore forces exactly these five sites and the stated weights. Over the flavor interval $[-1,1]$, each node's determinant is positive with strictly negative second derivative, so the reference flavor coordinate is the unique maximum of the averaged log-determinant. The clock, determinant and quark readouts were recomputed at two precisions.

[Original limited-precision scale bracket and a separate physical witness](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-physical-shared-scale.py) · [Pinned cut-9 selector](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-joint-flavor-time-prefix.py#L26)

There is a strictly positive extra scale cost if the mean up-transition probability must also equal the reference. The lower exclusion below is conservative.

Write $W(x)=\prod_i(x-x_i)$ for the five sites of the four-reading extremal law at trial squared scale $b$. Let $U(x)$ be the up-transition probability on an actual site, with node values $U_i$. Let $P$ interpolate $D(x_i)U_i$. Since $D$ itself has degree four, Lagrange interpolation gives, at each off-contact site,
$$
 |D(x)U(x)-P(x)|\le |W(x)|\sum_i
 \frac{D(x_i)\sup|U-U_i|}{|x-x_i|\,|W'(x_i)|}.
$$
The four-reading certificate gives $Q-R=|W(x)|S(x)$ with $S(x)\ge S(0)/(1+\lambda_3x)$. The nearest off-contact accepted site to $x_i$ has distance at least $d_i>0$ certified from the scan coverage, or from immediate neighboring indexed ordinates. Hence the ratio of the last absolute error to $Q-R$ is bounded by
$$
 C=\frac1{S(0)}\sum_i \frac{D(x_i)\sup|U-U_i|}{|W'(x_i)|}
 \left[\lambda_3+\frac{1+\lambda_3x_i}{d_i}\right].
$$
Equality of the two interpolated expressions at the five contact sites covers those sites directly. The uniform probability range follows by interval evaluation of the pinned spectral projector on 256 subintervals covering the flavor cosine coordinate $[-1,1]$.

Under a stationary law with the exact four readings, the cleared mean of $Q-R$ equals $E(b)=\sum_i p_i(b)g(x_i)$. The original mean of $U$ thus differs from $\sum_i p_i(b)U_i$ by at most $C E(b)$. On a small interval starting at $b_*$, the replay bounds $E(b)$ by the supremum of the absolute derivative of its cleared numerator times the interval length, divided by its positive denominator. The strict separation of the resulting interval from the target excludes the whole interval for the joint problem.

For these actual contacts, the pointwise interpolation argument excludes a squared-scale increment of $10^{-8}$ above the stationary root, corresponding to a scale increment exceeding $8.6664\times10^{-9}$. The up-probability gap exceeds $9.5499\times 10^{-6}$ on that interval, while the bound for the correction from all off-contact sites is below $9.1814\times10^{-6}$. This is a lower bound on the extra cost of matching the up probability. The seven-site solution at $A=41312680$ is an attainable upper bound for that extra requirement.


[Original derivation and replay](https://github.com/the-omega-institute/trureturing-books/issues/3967#issuecomment-7263943738). See [replay instructions](README.md).
