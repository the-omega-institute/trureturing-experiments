# Where a zero-frame ray separates two addresses and where a gate ray is lowest

Supports two sentences of §30.12.1 of *Geometric Intuition for Quantum Computing*:

- for the three-frame addresses $u=267855$, $v=267856$ and $2\delta=1.65845719$, only frame $5$ gives strict separation;
- repeating gate $1$ or gate $63$ of §39.11 for $69$ frames, the ray first reaches its least Robin margin after $2$ and $1$ extra frames; at $7236$ frames, after $2$ and $3$ extra frames.

The program [`ray-minimum-positions.py`](ray-minimum-positions.py) checks both, including every frame beyond the finite range.

## Notation

Let $C=e^\gamma$, $h=\ln64$ and $R(n)=C\ln\ln n-\sigma(n)/n$. For $n=2^am$ with $m$ odd put $H(n)=2\sigma(m)/m$ and $d_n=H(n)/2^{a+1}$. Then $\sigma(64^kn)/(64^kn)=H(n)-d_n64^{-k}$, because appending a zero frame multiplies $n$ by $64$.

## Part A: only frame 5 separates

Put $f_k=R(64^kv)-R(64^ku)$, $y=\log_{64}u$ and $\delta_{uv}=\log_{64}(v/u)>0$. As in [the note on zero-frame endpoints](uniform-zero-frame-cutoff.md),

$$
f_k=f_\infty+\mathrm{ex}(k),\qquad f_\infty=H(u)-H(v),\qquad \mathrm{ex}(k)=C\ln\Bigl(1+\frac{\delta_{uv}}{k+y}\Bigr)+(d_v-d_u)64^{-k}.
$$

This is `ray_pair` of [`../replay/robin-earliest-frame-readout.py`](../replay/robin-earliest-frame-readout.py).

**Frames $0\le k\le119$.** The program evaluates $|f_k|$ in Arb ball arithmetic at 220 bits. Every ball lies strictly on one side of $1.65845719$, and only the ball for $k=5$ lies above it.

**Frames $k\ge120$.** Since $\ln(1+x)\le x$ for $x\ge0$,

$$
|f_k|\le|f_\infty|+\frac{C\,\delta_{uv}}{120+y}+|d_v-d_u|\,64^{-120}.
$$

The right side is $1.6584570144\ldots<1.65845719$, so no later frame separates.

## Part B: the lowest point of a gate ray

For gate $g\in\{1,63\}$ repeated $t$ frames the address is $q=64^t+g(64^t-1)/63$, which is odd. Write $L=\ln q$ and $s=\sigma(q)/q$. Then $\sigma(64^kq)/(64^kq)=2s-s\,64^{-k}$, and the increment along the ray is

$$
\Delta_k=R(64^{k+1}q)-R(64^kq)=g_k-c_k\,s,\qquad g_k=C\ln\Bigl(1+\frac{h}{L+kh}\Bigr),\qquad c_k=\frac{63}{64^{k+1}}.
$$

Let $K$ be the claimed position and $\mathrm{lo}\le s\le\mathrm{hi}$ a certified bound. The program checks $g_k<c_k\,\mathrm{lo}$ for $k<K$ and $g_K>c_K\,\mathrm{hi}$. So the margin decreases strictly up to $k=K$ and increases at $k=K$.

**Every later increment is positive.** Let $x_k=h/(L+kh)$. Since $L\ge h$, we have $(L+kh)/(L+(k+1)h)\ge1/2$, so $x_{k+1}\ge x_k/2$. Concavity of $\ln(1+x)$ with value $0$ at $0$ gives $\ln(1+x_k/2)\ge\ln(1+x_k)/2$, hence $g_{k+1}\ge g_k/2$. Since $c_{k+1}=c_k/64$, from $g_k>c_k\,\mathrm{hi}$ we get

$$
g_{k+1}\ge\frac{g_k}{2}>\frac{c_k\,\mathrm{hi}}{2}=32\,c_{k+1}\,\mathrm{hi}>c_{k+1}\,s .
$$

By induction $\Delta_k>0$ for every $k\ge K$. Therefore the least margin on the ray is attained at $k=K$ and only there.

**Bounds on $s$.** For three of the four words the bound comes from `trial_ratio_bounds` of [`../replay/robin-hurwitz-products.py`](../replay/robin-hurwitz-products.py). It factors out every prime up to $10000$ exactly and bounds the remaining cofactor through its number of prime factors. For $t=7236$ and $g=1$, $q=(64^{\ell}-1)/63=\Phi_\ell(64)$ with the prime $\ell=7237$. Since $\Phi_\ell(64)\equiv\ell\pmod{63}$ and $\ell\nmid63$, no prime factor of $q$ divides $63$, so every prime factor $p$ has multiplicative order $\ell$ modulo $p$ and $p\equiv1\pmod\ell$. The distinct prime factors are then at least $1+\ell,1+2\ell,\dots$, and there are fewer than $6\ell$ of them because $q<2^{6\ell}$. Hence $\ln s\le\sum_{p\mid q}1/(p-1)\le\sum_{j=1}^{6\ell}1/(j\ell)\le(1+\ln(6\ell))/\ell$, and $1\le s\le\exp((1+\ln(6\ell))/\ell)$. This is the bound used by the same replay.

## Kind of evidence

The two tail arguments are written proofs. The finite ranges are checked with Arb ball arithmetic. None of this has been checked by the Lean kernel.
