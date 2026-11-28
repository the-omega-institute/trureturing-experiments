# Sharp hidden heat trace at a prescribed common spectral gap

Use the squared chord cutoff $200$ on the nineteen-site shell and the faithful $C_9$ lift. Six hidden Laplacian energies are $8-\lambda_i$, twice for each of the three entries of $\lambda=Cw$, with $w\ge0$, $\sum_j w_j=1$. The same $w$ determines both the adjacency and Laplacian spectra. Set $F=\operatorname{spec}(A)\cup(8-\operatorname{spec}(L))$. Require $\min_i\operatorname{dist}(\lambda_i,F)\ge d$. Write $r$ for the adjacency root in $(-0.429,-0.428)$, $\beta$ for the transformed Laplacian root in $(0.5897,0.5898)$, and $g=(r+2\beta)/3$ for the largest common gap. [Exact graph, spectrum and joint-gap certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/70887161336b967558d18faec9bf578f7e62a12c/experiments/ch39-omega-research/replay/ch39-lifted-shell-hidden-spectrum.md)

For $1/4\le d\le g$, put $x_-=(d-r)/2$ and $x_+=\beta-d$. Define $E(x,t)=2e^{-8t}(e^{-2tx}+2e^{tx})$. At every $t>0$ the possible excess of the lifted internal heat trace over the visible trace is exactly
$$
 [E(x_-,t),E(x_+,t)] .
$$
Each endpoint is attained by one and the same hopping law for every heat time, up to permutation of the Fourier labels. At $d=g$ the interval collapses. For $d=1/4$, $0.33929<x_-<0.33930$ and $0.33974<x_+<0.33975$. Even the least additional heat trace at this gap exceeds the equal-energy value $6e^{-8t}$ at all positive times.

Indeed the published root isolation and the zero sum leave one coordinate $a\in[-1+d,r-d]$ and two coordinates $b,c\in[d,\beta-d]$. Take $a\le b\le c$. Then $a\le-2x_-$ and $c\ge -a/2\ge x_-$. At the other end $c\le x_+$ and $a=-b-c\ge-2x_+$. The three sums agree, so in majorization order
$$
 (-2x_-,x_-,x_-)\ \prec\ (a,b,c)\ \prec\ (-2x_+,x_+,x_+).
$$
For $x\in[x_-,x_+]$, the candidate $(-2x,x,x)$ lies in the required gaps. In particular $x\ge d$ and $1-2x\ge d$ follow throughout the interval from the rational root enclosures. The other endpoints follow from the definitions of $x_-,x_+$. The inverse weights for negative coordinate $k$ are $w_j=(1-xC_{kj})/3$ and are strictly positive, since $x\le\beta-1/4$ and every $C_{kj}<1.54$. This realizes the whole interval by continuity. Strict convexity of $z\mapsto e^{tz}$ gives equality only at the corresponding permutations. [Root enclosures and feasibility inequalities](ch39-hidden-heat-gap.py)

The same two spectra minimize and maximize the sum of any convex function of the hidden Laplacian energies, whenever the sum is defined. In particular a positive mixture of heat profiles attains its integrated bounds with a single common hopping law, for every finite mixture or positive measure giving finite integrals. The statement concerns the extra internal spectral trace. A four-dimensional gravitational coefficient also depends on the spacetime operator and its normalization.
