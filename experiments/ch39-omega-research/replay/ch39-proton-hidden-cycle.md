# A weak microscopic cycle can hide a charged moment on every proper subset

Give each of $N\ge3$ hidden sites an angle $\phi_i$, with indices taken modulo $N$, and attach one observed angle $\theta_i$ to each site. Use product normalized Haar measure. Choose $\nu_i=1$ for every site except that $\nu_N=-1$ when $3\mid N$. Then $m=\sum_i\nu_i$ is not divisible by three. For $0<a<1/6$ use the positive microscopic density proportional to
$$
 \prod_i [1+2a\cos(2\phi_i+\phi_{i+1})]
         [1+2a\cos(\nu_i\theta_i-3\phi_i)] .
$$
Every factor involves two neighbors. The graph has maximum degree three, independent of $N$.

The one-site conditional law changes little when one neighbor changes. The ratio of the new pair factor to the old one lies between $1/L$ and $L$, where $L=(1+2a)/(1-2a)$. Tilting any probability law by a function $Z\in[b,B]$, then normalizing, changes it in total variation by at most $(\sqrt B-\sqrt b)/(\sqrt B+\sqrt b)$. Indeed, with $z=\mathbb E Z$, the chord bound for $|Z-z|$ gives $\mathbb E|Z-z|/(2z)\le(B-z)(z-b)/(z(B-b))$, maximized at $z=\sqrt{bB}$. Thus each neighbor has influence at most $2a$. The maximum row sum of the Dobrushin influence matrix is at most $6a<1$, uniformly in the ring length.

## Integrating the hidden angles

Expand each edge and leaf factor into its constant and two Fourier terms. Write $\ell_i,c_i\in\{-1,0,1\}$ for the indices on the edge out of site $i$ and on its leaf. Haar integration over $\phi_i$ requires $\ell_{i-1}+2\ell_i=3c_i$. Reduction modulo three forces $\ell_{i-1}=\ell_i$, since $-1,0,1$ represent distinct residues. Hence all edge and leaf indices equal the same value. The constant term of the full density integrates to one, and the normalized visible density is
$$
 p(\theta)=1+2\epsilon\cos u,\qquad u=\sum_i\nu_i\theta_i,\qquad \epsilon=a^{2N}.
$$
Every proper marginal is product Haar. The moment $\mathbb E e^{iu}=\epsilon$ is nonzero and has total charge $m\bmod3$. Thus even this uniformly weak pair interaction needs all $N$ sites for an exact marginal symmetry test. The complete static charged and neutral probes of the joint-harmonic model can recover this moment. Whether the primary arc action contains such a hidden cycle, or enforces a microscopic symmetry excluding it, remains open. [Joint phase readouts](ch39-proton-joint-phase-triality.md)

## Precision and independent full-configuration samples

Let $q$ be the law after rotating every observed phase by $2\pi/3$ and set $\delta=2\pi m/3$. The angle $u$ is uniform under product Haar. Therefore
$$
 \operatorname{TV}(p,q)=\frac{2\sqrt3}{\pi}\epsilon,\qquad
 \int(p-q)^2\,d\theta=6\epsilon^2
$$
with normalized Haar as the integration measure. Consider distinguishing these two specified laws from independent full configurations, requiring both error probabilities to be at most $1/3$. Since $q\ge1-2\epsilon$, the relative entropy satisfies $D(p\Vert q)\le\int(p-q)^2/q\le6\epsilon^2/(1-2\epsilon)$. For $n$ samples a successful test requires joint total variation at least $1/3$. Entropy additivity and Pinsker's inequality give $n\ge(1-2\epsilon)/(27\epsilon^2)$.

Conversely, project $e^{iu}$ onto the real direction joining its two possible means, $\epsilon$ and $\epsilon e^{i\delta}$. The resulting real observation lies in $[-1,1]$, and its means differ by $\sqrt3\,\epsilon$. Thresholding the sample mean at their midpoint gives each error probability at most $\exp(-3n\epsilon^2/8)$ by Hoeffding's inequality. Thus the independent-sample cost is of order $a^{-4N}$ at these fixed error thresholds. This cost concerns direct samples of all visible phases. Inferring the charged moment indirectly from noisy partition readings requires the corresponding source and normalization error model. [Fourier constraints and direct quadrature](ch39-proton-hidden-cycle.py)
