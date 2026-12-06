# How soon can two strictly time-limited quadrupoles entangle their path qubits?

Let $D$ be the distance between two point quadrupoles in Minkowski space and $T$ the length of a common interval containing both real, branch-dependent drives. For the weak-field vacuum model with a fixed path bit at each source, **every initially equal product superposition remains separable at the endpoint if $T\le(100/97)D/c$**. This includes an interval after the first light signal could arrive. Later entanglement is possible in this model. One explicit pulse pair at $T=(20/3)D/c$ admits entanglement at sufficiently weak drive. These results bracket the earliest possible entangling time. They allow unequal amplitudes, relative timing and time-dependent quadrupole orientation within the common window. [Two-source interaction](https://github.com/the-omega-institute/trureturing-experiments/pull/1408) · [Five tensor components and the unequal-drive criterion](https://github.com/the-omega-institute/trureturing-experiments/pull/1413)

## Retarded interaction and vacuum correlation

Measure time in units of $T$, positive angular frequency in units of $1/T$, and put $\ell=D/(cT)$. For each real component $f$ of a symmetric trace-free tensor set $F(x)=\int_0^1 f(s)e^{ixs}ds$ and $I_f=\int_0^\infty x^5|F(x)|^2dx$. Assume smooth compact support, or its zero-extended finite-energy limit for the estimates below. For a pair of components $f,g$ with nonzero norms, $K$ and $A$ denote respectively the controlled intersite phase and the real radiation-tag covariance, divided by the geometric mean of the two emitted numbers. The two-qubit partial-transpose criterion allows entanglement at some common strength exactly when $|K+iA|>1$ for the full tensor pair. This follows by comparing $\sin^2(\Phi/2)+\sinh^2(a/2)$ to $\sinh(N_1/2)\sinh(N_2/2)$, where $\Phi,a$ are the unnormalized phase and real covariance.

About the separation axis the sectors $|m|=0,1,2$ have multiplicities 1,2,2. The angular polynomial $w_m(\mu)$ is respectively $\tfrac32(1-\mu^2)^2,\ 1-\mu^4,\ 2\mu^2+(1-\mu^2)^2/4$. Its normalized density on $[-1,1]$ is $5w_m/8$. At $y=\ell x$, the outgoing transfer is
$$Z_m(y)=\tfrac54e^{iy}\sum_{j=0}^4 i^j w_m^{(j)}(1)y^{-j-1}.$$
Its imaginary part is the cosine average under that angular density. The normalized component response averages $Z_m(y)$ with signed weight $x^5\operatorname{Re}(\bar F G)/\sqrt{I_fI_g}$. The real part in this weight retains the reciprocal cross action for arbitrary real drives.

## A bound uniform in both waveforms

Write $\epsilon=(1-\ell)_+$. In real time the term of order $j$ in the retarded phase contains a derivative of order $4-j$ on one waveform delayed by $\ell$, paired with the other waveform. There are two reciprocal terms with weight one half. This follows from Parseval on positive frequencies for real waveforms: $x^5/(\ell x)^{j+1}=x^{4-j}/\ell^{j+1}$, and $i^j=(-i)^{4-j}$. The magnitude coefficient after the transform is $5\pi|w_m^{(j)}(1)|/(4\ell^{j+1})$. The overlap is confined to the final $\epsilon$ of one support and the initial $\epsilon$ of the other.

For $h=f''$ extended by zero, Plancherel and $\int_{\mathbb R}(1-\cos x)/x^2\,dx=\pi$ give
$$\iint_{\mathbb R^2}\frac{|h(s)-h(t)|^2}{|s-t|^2}\,ds\,dt=2I_f.$$
The pairs with one point outside the support contribute $2\int_0^1|h(s)|^2(1/s+1/(1-s))ds$. Therefore on either end interval $\|f''\|_2\le\sqrt{\epsilon I_f}$. Integrating from the endpoint gives $\|f^{(2-p)}\|_2\le\epsilon^p\sqrt{\epsilon I_f}/p!$ for $p=0,1,2$ by the convolution bound. For each delayed term transfer derivatives by parts so the two ends use $p=\lfloor j/2\rfloor$ and $q=\lceil j/2\rceil$. Vanishing boundary traces justify this for smooth compact pulses. Cauchy–Schwarz then gives
$$|K_m|\le \tfrac{5\pi}{4}\sum_{j=0}^4
 \frac{|w_m^{(j)}(1)|}{p!\,q!}\left(\frac{\epsilon}{\ell}\right)^{j+1}.$$

To bound $A_m$ one must also control low frequencies, where the angular correlation approaches one. Since $|F(x)|\le\|f\|_2$ for unit support and $\int_0^\infty|F|^2=\pi\|f\|_2^2$, one has $I_f\ge\alpha^5(\pi-\alpha)\|f\|_2^2$ for $0<\alpha<\pi$. Consequently the fraction of $I_f$ with $y<1$ is at most $p_{\rm low}=1/[6\ell^6\alpha^5(\pi-\alpha)]$. Take $\alpha=5\pi/6$. For $y\ge1$, subtract a constant density $w$ on $[-b,b]$ from $5w_m/8$. The remaining positive measure and $|\operatorname{sinc}(by)|\le\operatorname{sinc}(b)$ for $0<b\le1$ give $|\operatorname{Im}Z_m|\le1-2bw[1-\operatorname{sinc}(b)]$. Use $(b,w)=(1/2,135/256),(1/2,75/128),(1,5/32)$ in sector order. For unequal waves, Cauchy–Schwarz with the absolute angular factor gives
$$|A_m|\le1-(1-p_{\rm low})\,2bw[1-\operatorname{sinc}(b)].$$

Both bounds decrease or stay constant as $\ell$ increases in $[0.97,\infty)$. At $\ell=0.97$ the resulting upper bounds on $|K_m+iA_m|$ are 0.978369, 0.976104 and 0.985171 respectively (rounded up). Summing the five components costs no further factor: $\sum_m\sqrt{I_{f_m}I_{g_m}}\le\sqrt{\sum_m I_{f_m}\sum_m I_{g_m}}$. Zero components drop out. This proves the claimed separable interval under arbitrarily shaped classical controls of the specified quantum interaction. The constant $100/97$ is sufficient. Optimizing the joint phase and covariance over the compact pulses is open.

## An explicit causal pulse

At both sites take the aligned $|m|=2$ component $f(s)=[4s(1-s)]^4$ on $[0,1]$ and zero outside. For $0<\ell<1$ define the real overlap
$$B=\int_\ell^1 f(s)\left[f^{(4)}+\tfrac2\ell f^{(3)}
+\tfrac3{\ell^2}f''+\tfrac3{\ell^3}f'+\tfrac3{\ell^4}f\right](s-\ell)\,ds.$$
The phase is $K=5\pi B/(2\ell I_f)$, and $B=0$ for $\ell\ge1$. The [replay](tt_compact_front.py) computes $B$ and the two derivative norms by exact rational polynomial integration. With $\ell=3/20$, Cauchy–Schwarz in frequency gives $I_f\le\pi\|f''\|_2\|f'''\|_2$ and hence $|K|>7.42$. This alone proves entanglement at some strength. The polynomial is $C^3$ after zero extension and has finite $I_f$. One can shrink its support slightly around the center and mollify within $[0,1]$ to obtain smooth pulses with the same strict inequality by convergence of the derivative norms and overlaps.

Independently the magnitude of its Fourier transform is $384|j_4(x/2)|/(x/2)^4$. Spectral quadrature gives $K=7.814692$ and $A=0.496883$ at $\ell=0.15$. At $\ell=1$ the time-domain phase vanishes exactly and quadrature gives $A=0.004850$. The surviving radiation overlap at first light cannot produce the two-qubit entanglement by itself. For $t=x/2\ge400$, the explicit sine and cosine expression bounds $|j_4(t)|$ by $(1+10/t+45/t^2+105/t^3+105/t^4)/t$. The tail past $x=800$ contributes less than $0.000097$ to the unnormalized number integral (approximately 8738.13). The same bound applies to either unnormalized cross integral here, since both transfer magnitudes are below one throughout that tail.

The model assumes pointlike separated conserved sources, a common vacuum, coherent product input and no additional quantum channel. A timing experiment would have to bound branch-dependent drives outside the declared support, spatial extent and any direct material or electromagnetic interactions. Finite-bandwidth pulses with long tails do not obey the strict support premise. The duration bound concerns this pair of path controls and their linearized gravitational coupling.
