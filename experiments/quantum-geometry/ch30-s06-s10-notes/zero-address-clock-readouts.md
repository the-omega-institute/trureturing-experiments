# Zero addresses read through two-sided gates

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing* (chapter 30, page "Information generability and missing-arc gaps"), the three paragraphs after the definition of the six-clock zero addresses: the upper bounds $0$, $(4,7,11)$, $(12,22,34)$ for the empty addresses, the two-setting recovery with noise radii $0.134192$ and $0.060573$, and the two-probe Hopf experiment with $107$ jointly blind neighbouring pairs among $379$.

Program: [`zero-address-clock-readouts.py`](zero-address-clock-readouts.py) with the certificate file [`zero-address-certificates.json`](zero-address-certificates.json).

## 1. Setting

Let $\gamma_{270},\dots,\gamma_{649}$ be the positive ordinates of the zeros of $\zeta$ with these indices (counted with multiplicity, in increasing order). For each $\gamma$ form the six-bit address
$$w(\gamma)=\sum_{t=0}^{5}2^t\,[\cos(\gamma\log p_t)<0],\qquad (p_0,\dots,p_5)=(2,3,5,7,11,13).$$
Let $n(w)$ be the number of the 380 ordinates with address $w$. The program encloses every ordinate with `acb.zeta_zeros` at 176 bits and decides all $2280$ cosine signs (no enclosure contains $0$). Exactly the addresses $0$ and $1$ are empty.

A word $w$ also names a gate. Bits $0,1,2$ choose the signs of $L=(1\pm i\pm j\pm k)/2$ and bits $3,4,5$ those of $R=(1\pm i\pm j\pm k)/2$, a one meaning a minus sign. The gate sends a unit quaternion $q$ to $Lq\bar R$. We use two endpoints $q_0\propto 745+144i$ and $q_1\propto 756+65i$ (both have squared norm $3181\cdot 181$ up to the common factor; only their directions matter).

A *readout* $\rho$ is a function of the gate output: the signed spinor $s=Lq\bar R$ itself; its class $\pm s$ (projective); the Hopf vector $s u\bar s$ for the pole $u=i$; or the same for $u=(i+2j+4k)/\sqrt{21}$. The readout partitions the 64 words into fibres $C$ (words with the same readout value).

For each XOR offset $v$ the experiment reports the histogram
$$h_v(C)=\sum_{w\in C} n(w\oplus v)\qquad(C\text{ a fibre}).$$

## 2. Upper bounds for the empty addresses (book, first paragraph)

**Question.** Among nonnegative integer tables $t:\{0,\dots,63\}\to\mathbb Z_{\ge0}$ with $\sum_{w\in C}t(w\oplus v)=h_v(C)$ for all $v$ and all fibres $C$, how large can $t(0)$, $t(1)$, $t(0)+t(1)$ be?

**Walsh form of the constraints.** Write $\chi_m(w)=(-1)^{|m\wedge w|}$ for the 64 characters of $\mathbb F_2^6$ and $\hat f(m)=\sum_w f(w)\chi_m(w)$. The histogram $v\mapsto\sum_{w\in C}t(w\oplus v)$ is the XOR convolution of $t$ with the indicator $1_C$, so its transform is $\hat t(m)\,\hat 1_C(m)$. Since the transform is invertible, the constraints are equivalent to
$$\hat t(m)\,\hat 1_C(m)=\hat n(m)\,\hat 1_C(m)\quad\text{for all }m,C,$$
that is, $\hat t(m)=\hat n(m)$ for every *visible* mask $m$ (one with $\hat 1_C(m)\ne0$ for some fibre $C$), and no condition on the other masks.

**Upper bound by duality.** If rational numbers $y_m$, supported on visible masks, satisfy $\sum_m y_m\chi_m(w)\ge e(w)$ for all $w$, where $e$ is the 0/1 weight of the target ($e=1_{\{0\}}$, $1_{\{1\}}$ or $1_{\{0,1\}}$), then for every admissible $t\ge0$
$$\sum_w e(w)t(w)\le\sum_w t(w)\sum_m y_m\chi_m(w)=\sum_m y_m\hat t(m)=\sum_m y_m\hat n(m).$$

**Attainment.** The certificate file stores, for both endpoints, all four readouts and all three targets (24 cases), a nonnegative integer table $t$ and a dual vector $y$. The program checks: $t$ reproduces every histogram at every offset (checked directly, not through the transform); $y$ uses only visible masks; $y$ is dual feasible at every address; and $\sum_m y_m\hat n(m)=\sum_w e(w)t(w)$. Together these prove that the stored value is the exact maximum. The maxima are

| readout | $t(0)$, $t(1)$, $t(0)+t(1)$ |
| --- | --- |
| signed spinor | $0,0,0$ |
| projective $\pm s$ | $4,7,11$ |
| Hopf, pole $i$ | $12,22,34$ |
| Hopf, pole $(i+2j+4k)/\sqrt{21}$ | $4,7,11$ |

and they are the same for $q_0$ and $q_1$. All arithmetic is exact (integers and fractions).

## 3. Two settings recover every count for the signed spinor (book, second paragraph)

Put $h(v)=v_0\oplus v_3$, the XOR of the first sign bits of $L$ and $R$. For each endpoint the program checks, by computing all $64$ outputs exactly:

* the outputs form $32$ singletons and $16$ two-element fibres;
* word $w$ is a singleton exactly when $h(w)=1$ (so after the offset $v$, address $w$ is alone exactly when $h(w\oplus v)=1$);
* partners in a two-element fibre differ by one of $27,29,43,45$.

Hence for offsets $v,v'$ with $h(v)\ne h(v')$, every address is a singleton in exactly one of the two histograms, so each count $n(w)$ appears alone once. The program confirms that the pairs $(v,v')$ with this property are exactly the $1024$ pairs with $h(v)\ne h(v')$.

**Coincidences for a coaxial input.** Take $q=(a,b,0,0)/\sqrt{a^2+b^2}$ with integers $a>b>0$. Every output coordinate is an integer combination of $a,b$ divided by $2\sqrt{a^2+b^2}$. The program lists, for all $\binom{64}{2}$ pairs, the squared difference of the two outputs as a quadratic form $\alpha a^2+\beta ab+\gamma b^2$ over $4(a^2+b^2)$. There are $16$ pairs whose form is identically zero (the two-element fibres above) and the other forms vanish only at slopes $b/a\in\{0,\pm1,\infty\}$. There are 24 distinct nonzero forms. With $x=\tan\theta\in[0,1]$, every one of them is at least $\min(32x^2,16(1-x)^2)$ on $[0,1]$, and the two envelope forms are each attained by 40 pairs. Dividing by $4(a^2+b^2)$ and using $a=\cos\theta$, $b=\sin\theta$ gives the least chord
$$d(\theta)=\min\bigl(\sqrt2\sin\theta,\ \cos\theta-\sin\theta\bigr),\qquad 0<\theta<\pi/4 .$$
The first branch increases and the second decreases; they meet where $2\tan^2\theta=(1-\tan\theta)^2$, i.e. $\tan^2\theta+2\tan\theta-1=0$, $\tan\theta=\sqrt2-1$, $\theta=\pi/8$.

**Noise radii.** Let each report be any point of $\mathbb R^4$ whose Euclidean distance to the true output is $<d/2$. The balls of radius $d/2$ about distinct outputs are disjoint, so the nearest output is the true one. At distance exactly $d/2$ the midpoint of two closest outputs is a common report. For $q_0$ ($\tan\theta=144/745$) the first branch is active and $d^2=2\cdot144^2/(745^2+144^2)$; for $q_1$ ($\tan\theta=65/756$) also, $d^2=2\cdot65^2/(756^2+65^2)$. The program checks these exact values and $d/2=0.134192\ldots$ and $0.060573\ldots$.

## 4. Two Hopf probes can both miss (book, third paragraph)

Rotate the common axis of the endpoints to the $k$ axis (the program uses the relative spin $(756+65i)(745-144i)=3181(180-19i)$, exact). The Hopf probe with direction $v$ through the gate reads $\bar R v R$ against the axis. If $\bar R vR$ is aligned with the axis both routes give the same reading; if it is perpendicular, the two outputs are at chord $38/181$ (the program computes the squared chords of all distinguishing probes directly from the gate outputs and gets the single value $(38/181)^2$).

Let $B_j$ be the parity of the number of negative cosines among the clocks $7,11,13$ (the right-gate bits) at the $j$-th zero. The program checks that at every one of the 380 addresses exactly one of the poles $i,j$ is blind, the $i$ pole being blind exactly when $B_j=0$. Reading $i$ at index $j$ and $j$ at index $j+k$ is therefore blind twice exactly when $B_j=0$ and $B_{j+k}=1$. For $k=1$ the program counts $107$ such pairs among the $379$ neighbouring pairs (the first is zeros $272,273$ at addresses $29,17$). The $i$ probe is blind $191$ times and the $j$ probe $189$ times.

## 5. The torus formula used in the next paragraph of the book

For a shift vector $\lambda=(\lambda_7,\lambda_{11},\lambda_{13})$, let $x$ be uniform on the torus $(\mathbb R/\mathbb Z)^3$ and $\sigma_p(y)=\operatorname{sign}\cos(2\pi y)$. The single-clock autocorrelation is $\mathbb E\,\sigma(x)\sigma(x+s)=1-4\|s\|$, where $\|s\|$ is the distance to the nearest integer (the two square waves disagree on a set of measure $2\|s\|$). Independence of the coordinates multiplies the three correlations, so the parity $B$ has $\mathbb E(-1)^{B(x)+B(x+\lambda)}=\prod_p(1-4\|\lambda_p\|)$ and $P(B(x)\ne B(x+\lambda))=[1-\prod_p(1-4\|\lambda_p\|)]/2$. Translating one coordinate by $1/2$ flips both bits, so the two directions of change are equally likely, and
$$P(B(x)=0,\ B(x+\lambda)=1)=\frac{1-\prod_{p}(1-4\|\lambda_p\|)}{4}.$$
The program checks this exactly on $343$ rational shift triples by integrating over the grid cells on which the integrand is constant, and checks that $\lambda_p=\log p/(4\log7)$ gives $1/4$ (the clock-7 factor vanishes).

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/zero-address-clock-readouts.py
```

Needs python-flint (0.9.0 was used). It finishes in a few seconds; the last line is `PASS 63 checks`.

First posted as a discussion comment on the book repository.
