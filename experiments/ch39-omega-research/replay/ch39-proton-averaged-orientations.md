# Shared and independent orientations in the static contact probe

Fix the 105-winding vacuum, nonzero Wilson factor, contact scales and static single-site Grassmann algebra. Add two explicit candidate measures for the unit auxiliary currents in $\mathbb C^d$, with $d\ge1$. In the shared model all probe sites use the same overlap $c=g_L^\dagger g_D$, with $g_D$ uniform on the complex unit sphere independently of $g_L$. In the local model each site draws a fresh overlap from that same law. There is no intersite hopping. After division by the fixed one-site scale, the top Berezin coefficient is $P(\rho)=1+24\rho+90\rho^2+80\rho^3+15\rho^4$, where $\rho=|c|^2$. [Pinned single-site Berezin calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/ac54bd3d7a08f15c1d8b64b7ba503edd479ebce6/experiments/ch39-omega-research/replay/ch39-proton-current-overlap-static.py)

## Charged insertions and replicated readings

In coordinates with $g_L=e_1$, generate a uniform vector by normalizing $d$ independent complex standard Gaussians. Their squared moduli are independent unit exponentials. The first squared modulus divided by their sum has density $(d-1)(1-\rho)^{d-2}$ on $[0,1]$ for $d\ge2$. At $d=1$, $\rho=1$. The phase is uniform at every dimension, so
$$
 \mathbb E[c^j\bar c^k]=\mathbf1_{j=k}\binom{d+j-1}{j}^{-1}.
$$
A monomial in positive and negative contact insertions must balance its two counts across all sites in the shared model. In the local model it must balance them at each site. In particular, the orientation factor of opposite charged insertions at two different sites is $1/d$ with a shared overlap and zero with independent overlaps. Specific insertions still require nonvanishing Grassmann contractions and the appropriate external fields.

The two unweighted overlap laws have the same vanishing mean $\mathbb E c$. The normalized partition function on $n$ identical sites is $Z_n=\mathbb E[P(\rho)^n]$ for a shared orientation and $Z_n=(\mathbb E P(\rho))^n$ for independent ones. The scale-free ratio $Z_2/Z_1^2$ is strictly greater than one in the shared model whenever $d\ge2$, since $P$ is strictly increasing on the support. The local ratio equals one. At $d=2$, $Z_1=66$ and the shared $Z_2=7936$, giving $1984/1089$. At $d=1$ the static ratio is one for both models, while the two-site charged orientation factors still differ. [Exact moments and partition ratios](ch39-proton-averaged-orientations.py)

## Selection by a common fluctuating orientation

For fixed $d\ge2$, the shared measure weighted by the $n$-site partition function concentrates at parallel magnitude, $\rho=1$. More precisely,
$$
 \frac{Z_n}{210^n}\sim \Gamma(d)\left(\frac{5}{12n}\right)^{d-1},\qquad
 n(1-\rho)\ \Longrightarrow\ \operatorname{Gamma}(d-1,\text{rate }12/5).
$$
Indeed $P(1)=210$, $P'(1)/P(1)=12/5$. Put $y=n(1-\rho)$. For fixed $y$ the rescaled exponential factor $[P(1-y/n)/210]^n$ tends to $e^{-12y/5}$. Since $P'/P$ is continuous and strictly positive on $[0,1]$, the integrand is dominated by $y^{d-2} e^{-a y}$ for $a=\min P'/P>0$, extended by zero for $y>n$. Integration gives both the normalization and the limiting law. The weighted complex phase stays uniform. With sitewise independent orientations the one-site marginal is already proportional to $P(\rho)(1-\rho)^{d-2}$ for every $n$.

These two measures specify different UV assumptions in a controlled probe. Determining which correlations the primary arc-field partition function induces, and whether it sets the physical coefficient of the dimension-six operator to zero, remains open.
