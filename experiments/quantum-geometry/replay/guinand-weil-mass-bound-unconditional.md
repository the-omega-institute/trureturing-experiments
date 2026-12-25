# An unconditional Guinand-Weil bound for the remaining spectral mass (Lemma U), and the explicit $N_0$ on the unconditional track

Companion note of `explicit-truncation-per-zero-and-n0-certificate.md` (cited below as "the note") and of the program `explicit-truncation-per-zero-and-n0-certificate.py`, which this work extends, and of `guinand-weil-mass-bound-under-rh.md` (cited below as "the RH note"), whose Lemma C2 bounds the same mass under RH. Section and lemma numbers such as "Theorem C", "Proposition B" and the assumptions (Z) and (H) refer to the note; "Lemma C2" and its steps refer to the RH note.

The checking program is `guinand-weil-mass-bound-unconditional.py` in this directory. It loads the archived program `explicit-truncation-per-zero-and-n0-certificate.py` from the same directory after checking its SHA-256 `ec5c320c07308d5821ce50825978b07a580d96c2938e71911327fe29c3ab5071`. The per-interval certificate of Section 8 is computed by the driver `explicit-truncation-per-interval-unconditional.py`, which loads the same program, and `guinand-weil-mass-bound-unconditional-float-crosscheck.py` is an independent floating-point cross-check of the kernel constants.

Evidence is marked as follows: *manual derivation*, derived here with the steps written out; `NUM`, ball arithmetic or exact computation, with the program named; *floating point*, floating-point evidence only; *not checked*, not checked here. *Consistency only* marks a computation that checks a step proved by hand and is not part of the proof.

## 1. Results

Notation as in the note and in Appendix M of *Geometric Intuition of Quantum Computing*: $R(T)=\sum_{\lvert\operatorname{Im}\rho\rvert>T}m_\rho\operatorname{Re}\frac{1}{\rho(1-\rho)}$, summed over the nontrivial zeros $\rho$ with multiplicity $m_\rho$, and $h_0=\frac12\log2$.

**Lemma U (unconditional track).** Let $\delta\in\Delta=\{20,25,30,35,40,50,60,80,100,150\}$, $T\ge\delta+500$, $s_0=T-\delta$ and $L_0=\log\frac{s_0}{2\pi}+1$. Without RH,

$$
\begin{aligned}
R(T)&\le\bar R_U(T,\delta):=\frac{\frac{\bar M}{m}\,(1+2\times10^{-6})\,\frac{L_0}{\pi s_0}+\mathrm{NEG}\,\frac{\log(s_0+2)}{\frac14+s_0^2}}{1-\tau_\delta(T)},\\
\tau_\delta(T)&=\Bigl(1+\frac{3}{4T^2}\Bigr)\frac{I_0(\delta)+4I_1(\delta)/T+4I_2(\delta)/T^2+J(T)}{m}.
\end{aligned}
$$

The constants are given in Section 6. The proof (Section 5) is a manual derivation; the constants are `NUM` (ball arithmetic).

**Corollary (unconditional track).** Without RH,

- for $T\ge520$, $R(T)\le1.0031\,\frac{\log\frac{T}{2\pi}+1}{\pi(T-20)}$;
- for $T\ge530$, $R(T)\le1.0006\,\frac{\log\frac{T}{2\pi}+1}{\pi(T-30)}$.

Since $\log\frac{T}{2\pi}+1<\log T$, the second bound gives $R(T)\le1.0006\,\frac{\log T}{\pi T}\cdot\frac{T}{T-30}$. So for $T\ge530$ the constant in front of $\frac{\log T}{\pi T}$ is $1.0006$, up to the factor $\frac{T}{T-30}$, where the frozen unit-window count gives about $800$.

**Ratio to the main term** $\frac{\log(T/2\pi)+1}{\pi T}$, with the best $\delta$ of $\Delta$ (`NUM`):

| $T$ | $1000$ | $2000$ | $5000$ | $2\times10^4$ | $10^5$ | $10^6$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lemma U (unconditional) | $1.01971$ | $1.01105$ | $1.00525$ | $1.00144$ | $1.00036$ | $1.00005$ |
| Lemma C2 (under RH) | $1.02139$ | $1.01240$ | $1.00543$ | $1.00151$ | $1.00040$ | $1.00006$ |

The frozen unit-window count is $996.95$ times the main term at $T=5000$. At these points Lemma U is slightly better than Lemma C2: the windows no longer overlap, and the Jensen step uses $m_{400}$, the mass of $K$ on $[-400,400]$, which is the whole mass of $K$ up to a relative $3.4\times10^{-13}$, instead of the mass on $[-\delta,\delta]$.

**Theorem C with Lemma U (unconditional track, `NUM`).** Replace the mass bound in Theorem C by Lemma U; nothing else changes. The program gives:

| $c$ | $1.5$ | $2$ | $3$ | $4$ | $6$ | $8$ | $16$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $N_0$ | $16318$ | $8674$ | $6223$ | $5665$ | $5389$ | $5346$ | $5303$ |
| $T_{N_0}$ (rounded) | $52854$ | $28400$ | $20551$ | $18784$ | $17958$ | $17882$ | $17967$ |

With the frozen count the smallest $N_0$ of the unconditional track was $32345971$ ($c=16$). The $\lambda\ge60$ majorant is below $h_0$ at each of the seven values of $c$ in the table and at $c=0.85$, where it is $0.343951<h_0=0.346574$; that it stays below $h_0$ for every $c\ge0.85$ would follow from its monotonicity in $c$, which was not checked term by term. The asymptotic limit is $c>0.834$.

**Per-interval certificate on $[2,5302]$ (unconditional track, `NUM`).** Under assumption (Z) with $K'=20400$, the threshold of $[2,5302]$ on the unconditional track is $18518$; it meets $N_0=5303$. See Section 8.

## 2. Frozen declarations used

All five declarations are cited at trureturing commit `af912644e6e8a4fab744c88699ad78ad3b30a2e9`, the commit pinned by the book. Their statements and the definitions quoted below were read at commit `1457a6389f7ac67fd95bc0650ab251ff3f7fbcec`, the commit pinned by the book at the time of reading and an ancestor of `af912644e6e8a4fab744c88699ad78ad3b30a2e9`. The command

    git diff --stat 1457a6389f7ac67fd95bc0650ab251ff3f7fbcec af912644e6e8a4fab744c88699ad78ad3b30a2e9 -- D5/S3/Weil

prints nothing: the directory `D5/S3/Weil`, which holds the source files of the five declarations and of every definition quoted below, is the same Git tree at both commits. The same command prints nothing for the four frozen state files of the five declarations (`Golden/Frozen/state/D5/S3/Weil/Separator/UnconditionalExplicitFormula.lean.json` and `Golden/Frozen/state/D5/S3/Weil/ZeroData/{UnconditionalCanonicalZeroData,ActualReciprocalSquareBounds,ExplicitLargeHeightZeroCount}.lean.json`), nor for `lake-manifest.json`, `lean-toolchain` and `lakefile.toml`. So the statements, the statement digests given below and the definitions are the same at both commits. Each of the five declarations has a frozen row with `kind = "theorem"` and no `axioms` field.

1. `D5.S3.Weil.Separator.UnconditionalExplicitFormula.explicitFormula_unconditional` (statement digest of the module `sha256:34072176757931dd29476f494af8cef0afcb6952713b54fc67bd82a701a10864`):

   ```
   theorem explicitFormula_unconditional (Z : ZeroData) (g : WeilTestFunction) :
       zeroSum Z g (symmetricConvergent_of_zeroData Z g) =
         poleTerm g - primeTerm g +
           archimedeanTerm g (archimedeanConvergent_of_weilTestFunction g)
   ```

   Definitions read: a `WeilTestFunction` is a function $\mathbb R\to\mathbb C$ that is $C^\infty$, compactly supported and even. `fourierLaplace g z = ∫ x, exp(-I*z*x) * g x`. `spectralParameter ρ = -I*(ρ - 1/2)` and `ZeroData.gamma n = spectralParameter (zero n)`. `zeroSum` is the limit as $T\to\infty$ of `∑ n ∈ symmetricIndices T, multiplicity n * fourierLaplace g (gamma n)`, where `symmetricIndices T = {n | ‖gamma n‖ ≤ T}`. `primeSummand g n = Λ(n) * n^(-1/2) * (g (log n) + g (-log n))`, and `primeTerm` is its sum. `poleTerm g = fourierLaplace g (-I/2) + fourierLaplace g (I/2)`. `archimedeanTerm g _ = (1/(2π)) * ∫ t, ((digamma (1/4 + I*t/2)).re - log π) * fourierLaplace g t`.

2. `D5.S3.Weil.ZeroData.UnconditionalCanonicalZeroData.nonempty_zeroData` (`sha256:a71a76215cfec9f535c767e38d463bf0078d1f38958dd72b84626f05ee376176`): `theorem nonempty_zeroData : Nonempty ZeroData := ⟨zetaZeroData⟩`.
   `ZeroData` (`D5/S3/Weil/ZeroSum.lean`): `zero` is injective, every value is a nontrivial zero (`classicalZeta ρ = 0 ∧ 0 < ρ.re ∧ ρ.re < 1`), and no zero is missed; `multiplicity_spec` gives `HasZetaZeroMultiplicity`, that is, $0<m$ and $\zeta(z)=(z-\rho)^m u(z)$ near $\rho$ with $u$ analytic and $u(\rho)\ne0$; the reflection permutation `zero (reflection n) = 1 - zero n` and the conjugation permutation `zero (conjugation n) = conj (zero n)` both preserve the multiplicity; and `locallyFinite`.

3. `D5.S3.Weil.ZeroData.ActualReciprocalSquareBounds.actual_height_gt_ten` (`sha256:1c3416ed0d204411540d4b911935ddc310a3a8647f468d22d94a4f6b2696a5b1`): `theorem actual_height_gt_ten (rho : ℂ) (hrho : IsNontrivialZero rho) : 10 < |rho.im|`.

4. `actual_complex_pairWeight_hasSum` of the same module:
   `theorem actual_complex_pairWeight_hasSum : HasSum (fun n : ℕ => (actualData.multiplicity n : ℂ) * (1 / (actualData.zero n * (1 - actualData.zero n)))) (firstLiMass : ℂ)`,
   where `actualData = zetaZeroData` and `firstLiMass` is $2+\gamma_E-2\log(2\sqrt\pi)$, with $\gamma_E$ Euler's constant.

5. `D5.S3.Weil.ZeroData.ExplicitLargeHeightZeroCount.zetaZeroConfig_large_count_explicit` (`sha256:a60b16a51a5acbf306995a7b311652b686b8d5a6b6605e9558493928f122dcea`):
   `theorem zetaZeroConfig_large_count_explicit (t : ℝ) (ht : 4 ≤ |t|) : (zetaZeroConfig.N t (t + 1) : ℝ) ≤ 128 * Real.log (|t| + 3)`.
   `ZeroConfig.N T₁ T₂` sums the multiplicities of the zeros with $T_1<\operatorname{Im}\rho\le T_2$. For `zetaZeroConfig` the carrier is the set of all nontrivial zeros and the multiplicity is `zeroMult`, the analytic order of `riemannZeta`; `classicalZeta = riemannZeta`.

The two multiplicities are the same number: `HasZetaZeroMultiplicity ρ m` says exactly that the analytic order is $m$ (manual derivation). So items 4 and 5 concern the same set of zeros, counted with the same multiplicities.

Two standard facts are also used (manual derivation): in $\mathbb C$, `HasSum` implies absolute summability; and an absolutely convergent double series can be summed in either order.

## 3. Notation

- $\rho=\frac12+i\gamma$, $\gamma=t+i\eta$, $t=\operatorname{Im}\rho$ and $\eta=\frac12-\operatorname{Re}\rho\in(-\frac12,\frac12)$. By item 3, $\lvert t\rvert>10$.
- $\rho(1-\rho)=\frac14+\gamma^2$. Write $w(z)=\frac{1}{1/4+z^2}$ and $W_\eta(\sigma)=\operatorname{Re}w(\sigma+i\eta)$. Then $R(T)=\sum_{\lvert t\rvert>T}m_\rho W_\eta(t)$.
- Kernel: $a=\frac{69}{200}$, $\beta(z)=\prod_{j\ge1}\operatorname{sinc}(az/2^j)$ and $K=\beta^2$. $\bar M\ge\int_{\mathbb R}K$ and $m=m_{400}\le\int_{-400}^{400}K$.
- For $y\ge0$, $A(y)=\sup_{\lvert\eta\rvert\le1/2}(\operatorname{Re}K(y+i\eta))_+$ and $\nu(y)=\sup_{\lvert\eta\rvert\le1/2}(\operatorname{Re}K(y+i\eta))_-$.
- $I_n(\delta)$ is an upper bound for $\int_\delta^\infty y^nA(y)\,dy$; $J(T)=4\int_{T/2}^\infty(\frac14+4y^2)A(y)\,dy$; $G(y)=\int_y^\infty\nu$, $G_0=G(0)$ and $M_1=\int_0^\infty y\,\nu(y)\,dy$.

## 4. Elementary facts used

**(W1) Two bounds for $W_\eta$.** Let $e=\eta^2\in[0,\frac14)$, $p=\frac14+t^2-e$ and $q=2t\eta$. Then $W_\eta(t)=\frac{p}{p^2+q^2}$, and the denominator equals $(\frac14+t^2)^2+e(2t^2-\frac12)+e^2$. For $t^2\ge\frac14$, $W_\eta(t)$ decreases in $e$. The value $e=0$ gives $w(t)$, and $e=\frac14$ gives $\frac{1}{t^2+1}$. Hence

$$
\begin{aligned}
\frac{1}{t^2+1}&\le W_\eta(t)\le w(t),\\
w(t)&\le\Bigl(1+\frac{3}{4t^2}\Bigr)W_\eta(t).
\end{aligned}
$$

The last inequality follows from $\frac{t^2+1}{t^2+1/4}=1+\frac{3/4}{t^2+1/4}$. (manual derivation)

**(W2) Convexity.** For $\lvert\sigma\rvert\ge10$ and $\lvert\eta\rvert\le\frac12$, $W_\eta''(\sigma)>0$. Proof: with $z=\sigma+i\eta$, $w''=\frac{6}{u^2}-\frac{2}{u^3}$ where $u=\frac14+z^2=p+iq$. Hence $\lvert u\rvert^6\operatorname{Re}w''=6\lvert u\rvert^2(p^2-q^2)-2(p^3-3pq^2)$. Here $p\ge\sigma^2\ge100$ and $\lvert q\rvert=2\lvert\sigma\eta\rvert\le\lvert\sigma\rvert\le\sqrt p$. So $p^2-q^2\ge p^2-p>0$, and the right side is at least $6p^2(p^2-p)-2p^3=2p^3(3p-4)>0$. (manual derivation) The program rechecks $\operatorname{Re}w''>0$ on 4959 balls in $[10,10^4]\times[-\frac12,\frac12]$ (consistency only).

**(W3) Ratio inside a window.** Let $0<r\le t$ and $y=t-r\le\frac t2$. Then $\frac{w(r)}{w(t)}\le\frac{t^2}{r^2}\le\bigl(1+\frac{2y}{t}\bigr)^2$. The first step holds because $r\le t$; the second because $\frac{t}{t-y}\le1+\frac{2y}{t}\iff y\le\frac t2$. Moreover $w\le4$. (manual derivation)

**(K1) and (K2) The kernel.** As in Step 2 of Lemma C2 (RH note, reread for this note): $\lvert\beta(s+iv)\rvert\le e^{a^2v^2/6}P(\lvert s\rvert)$ with $P(u)=\prod_{2^j<au}\frac{2^j}{au}$, so $\lvert K(x+i\eta)\rvert\le e^{a^2/12}P(\lvert x\rvert)^2$ for $\lvert\eta\rvert\le\frac12$. For $au>2^7$, $P(u)\le(au)^{-3}$: if $2^\mu<au\le2^{\mu+1}$ with $\mu\ge7$, then $P(u)=2^{\mu(\mu+1)/2}(au)^{-\mu}\le(au)^{-3}$, because $(au)^{\mu-3}>2^{\mu(\mu-3)}\ge2^{\mu(\mu+1)/2}$. $\beta$ is the Fourier transform of a smooth, even, nonnegative density $b$ on $[-a,a]$, so $K$ is the Fourier transform of $b*b$, which is supported in $[-2a,2a]$, and $K$ is nonnegative and even on the real line. Since $K(\bar z)=\overline{K(z)}$, $\operatorname{Re}K(y+i\eta)$ is even both in $y$ and in $\eta$. (manual derivation, reused)

**(K3) Maximum principle.** $\operatorname{Re}K$ is harmonic, so its maximum and minimum on a rectangle $[x,x']\times[-\frac12,\frac12]$ are attained on the boundary. Since $\operatorname{Re}K$ is even in $\eta$, the two vertical edges $\{x\}\times[0,\frac12]$ and $\{x'\}\times[0,\frac12]$ and the top edge $[x,x']\times\{\frac12\}$ suffice. The program cuts $[0,400]$ into 6400 cells of width $\frac1{16}$ and covers each vertical edge by 8 balls and each top edge by 2 balls, at 64-bit precision. Beyond $400$ the envelope of (K1) is used. (`NUM`)

## 5. Proof of Lemma U

**Step 1 (windows and test functions).** Take $t_k=s_0\cdot1024^k$ ($k\ge0$) and $w_k=w\cdot1_{\{t_k\le\lvert r\rvert<t_{k+1}\}}$. The windows are disjoint, and their union is $\{\lvert r\rvert\ge s_0\}$. Let $\hat w_k(x)=\int w_k(r)e^{irx}\,dr$ (real, even and smooth) and $g_k=\hat w_k\,(b*b)/m$. Then $g_k$ is smooth, even and supported in $[-2a,2a]$, so it is a `WeilTestFunction`. By Fubini,

$$
h_k(z):=\texttt{fourierLaplace}\,g_k(z)=\frac1m\int w_k(r)K(z-r)\,dr.
$$

(manual derivation)

**Step 2 (the explicit formula).** For each $k$ apply items 1 and 2 (with $Z=$ `zetaZeroData`). Since $2a=0.69<\log2$, $g_k(\pm\log n)=0$ for $n\ge2$, and the prime term vanishes. Write $Z_k$ for the zero side; then

$$
Z_k=\mathrm{Pole}_k+\mathrm{Arch}_k.
$$

Since $h_k$ is real on the real line, $\operatorname{Re}\mathrm{Arch}_k=\frac1{2\pi}\int\Omega(t)h_k(t)\,dt$ with $\Omega(t)=\operatorname{Re}\psi(\frac14+\frac{it}2)-\log\pi$. (manual derivation)

**Step 3 (merging the windows).** Let

$$
H(\gamma):=\sum_k\operatorname{Re}h_k(\gamma)=\frac1m\int_{\lvert r\rvert\ge s_0}w(r)\operatorname{Re}K(\gamma-r)\,dr.
$$

The sums converge absolutely: by (K1), $\sum_k\lvert h_k(t+i\eta)\rvert\le\frac{e^{a^2/12}}m\int w(r)P(\lvert t-r\rvert)^2\,dr=O(t^{-2})$, and by item 4 and (W1), $\sum_\rho m_\rho t^{-2}<\infty$. Hence

$$
\sum_\rho m_\rho H(\gamma_\rho)=\sum_k\operatorname{Re}Z_k=\sum_k\operatorname{Re}(\mathrm{Pole}_k+\mathrm{Arch}_k).
$$

Here the sum over the zeros is absolutely convergent, and it equals the symmetric limit `zeroSum`. (manual derivation)

**Step 4 (contour shift).** Let $\gamma=t+i\eta$ with $\lvert\eta\rvert<\frac12$. The function $w(r)K(\gamma-r)$ is analytic between $\mathbb R$ and $\mathbb R+i\eta$ (the poles $\pm\frac i2$ of $w$ are not in this strip) and decays rapidly in the horizontal direction. Moving the line of integration to $r=\sigma+i\eta$ gives

$$
\int_{\mathbb R}w(r)K(\gamma-r)\,dr=\int_{\mathbb R}w(\sigma+i\eta)K(t-\sigma)\,d\sigma.
$$

$K$ is real on the real line, so taking real parts gives $\int w(r)\operatorname{Re}K(\gamma-r)\,dr=(W_\eta*K)(t)$. (manual derivation) The program evaluates both sides separately at $\gamma=40+0.3i$; they differ by $1.2\times10^{-18}$, and the real part exceeds $m\operatorname{Re}w(\gamma)$ (consistency only).

**Step 5 (Jensen).** Let $\lvert t\rvert\ge410$. Since $W_\eta>0$ and $K\ge0$, $(W_\eta*K)(t)\ge\int_{-400}^{400}W_\eta(t-y)K(y)\,dy$. By (W2), $W_\eta$ is convex on $[t-400,t+400]$, and $K\,dy$ is symmetric about $0$ on $[-400,400]$. Jensen's inequality gives

$$
(W_\eta*K)(t)\ge m\,W_\eta(t).
$$

(manual derivation)

**Step 6 (zero by zero).** By Steps 4 and 5, for $\lvert t\rvert\ge410$,

$$
mH(\gamma)\ge mW_\eta(t)-\int_{\lvert r\rvert<s_0}w(r)A(\lvert t-r\rvert)\,dr.
$$

$H(\gamma)=H(-\bar\gamma)$ (substitute $r\to-r$ and use the evenness of $K$ and the conjugation symmetry of (K1) and (K2)), so it suffices to consider $t>0$. Split $r<s_0$ into $r\in[\frac t2,s_0)$ and $r<\frac t2$. In the first range $y=t-r\le\frac t2$, and (W3) applies; in the second $y>\frac t2$, and $w(r)\le4\le4(\frac14+4y^2)w(t)$.

(a) $t>T$. Then $y>t-s_0>\delta$, and the part cut off is at most $w(t)[I_0(\delta)+4I_1(\delta)/t+4I_2(\delta)/t^2+J(t)]$. Then use $w\le(1+\frac{3}{4t^2})W_\eta$ from (W1). Every term decreases in $t$, so

$$
H(\gamma)\ge(1-\tau_\delta(T))\,W_\eta(t).
$$

(b) $s_0\le t\le T$. The same estimate holds with the lower limit replaced by $y\ge0$. Claim P:

$$
m\ge\Bigl(1+\frac{3}{4s_0^2}\Bigr)\Bigl[I_0(0)+\frac{4I_1(0)}{s_0}+\frac{4I_2(0)}{s_0^2}+J(s_0)\Bigr].
$$

The right side decreases in $s_0$; at $s_0=500$ the program finds it at most $7.84852$, while $m=14.731311$ (`NUM`). Hence $H(\gamma)\ge0$.

(c) $t<s_0$. The contour is not shifted. $\operatorname{Re}K(\gamma-r)\ge-\nu(\lvert t-r\rvert)$, and $w(r)\le w(s_0)$ for $\lvert r\rvert\ge s_0$, so

$$
H(\gamma)\ge-\frac{w(s_0)}{m}\bigl[G(s_0-t)+G(s_0+t)\bigr].
$$

(manual derivation) The program evaluates $H$ directly by quadrature at 16 sample points; the inequalities of all three cases hold there (consistency only).

**Step 7 (summing the negative contributions).** Cut $10<t<s_0$ into the unit windows $(s_0-j-1,s_0-j]$, $j\ge0$, at most $s_0$ of them. For a window whose lower end is at least $4$, item 5 bounds its count by $128\log(s_0+2)$; a window whose lower end is below $4$ lies below $10$ and contains no zeros. In window $j$, $s_0-t\ge j$, so $G(s_0-t)\le G(j)$; also $G(s_0+t)\le G(s_0+10)$. The zeros with $t<0$ are paired with these by conjugation, which gives a factor $2$. Since $G$ decreases, $\sum_{j\ge0}G(j)\le G_0+\int_0^\infty G=G_0+M_1$. For $y\ge400$, $\nu(y)\le e^{a^2/12}(ay)^{-6}$, so $s_0G(s_0+10)\le e^{a^2/12}a^{-6}s_0^{-4}/5\le c_{\mathrm{tail}}:=e^{a^2/12}a^{-6}/(5\cdot500^4)$. Altogether

$$
\begin{aligned}
\mathrm{Neg}&:=\sum_{\lvert t\rvert<s_0}m_\rho\bigl(-H(\gamma_\rho)\bigr)_+\le\mathrm{NEG}\,\frac{\log(s_0+2)}{\frac14+s_0^2},\\
\mathrm{NEG}&=\frac{256\,(G_0+M_1+c_{\mathrm{tail}})}{m}.
\end{aligned}
$$

(manual derivation)

**Step 8 (pole and archimedean terms).** As in Steps 4 to 7 of Lemma C2, except that the windows no longer overlap (the overlap term $B$ is $0$) and their end points are $s_0\,1024^k$. These steps use only facts on the real line ($K\ge0$ and $\Omega\le U$), not RH. The sum over $k$ and the integral over $t$ may be interchanged: $\sum_k\lvert h_k(t)\rvert\le\frac1m\int w(r)\lvert K(t-r)\rvert\,dr=O(t^{-2})$ and $\lvert\Omega(t)\rvert=O(\log(2+\lvert t\rvert))$, so the product is integrable (dominated convergence and Fubini). (manual derivation)

- Pole terms: $\lvert K(\pm\frac i2-r)\rvert\le e^{a^2/12}P(\lvert r\rvert)^2$, so $\sum_k\lvert\mathrm{Pole}_k\rvert\le\frac4m\,e^{a^2/12}P(500)^2/s_0$.
- Archimedean terms: by Fubini and $\Omega\le U$ (the digamma bound of Step 1 of Lemma C2), $\sum_k\operatorname{Re}\mathrm{Arch}_k\le\frac{1}{\pi m}\int_{s_0}^\infty(K*U)(s)\,w(s)\,ds$; then use $(K*U)(s)\le\bar ML(s)+\varepsilon_{\mathrm{tail}}(s)$ from Step 5 of Lemma C2 and $w(s)\le s^{-2}$.

Altogether

$$
\sum_k\operatorname{Re}Z_k\le\frac{\bar M}{\pi m}\Bigl[\frac{L_0}{s_0}+\frac{19/72}{s_0^3}\Bigr]+\frac{Q}{s_0}=\frac{\bar M}{m}\,\frac{L_0}{\pi s_0}\bigl[1+A+C'\bigr],
$$

with $A=\frac{19/72}{s_0^2L_0}$ and $C'\le\pi Q/L_0$. Both decrease in $s_0$. At $s_0=500$ the program finds $A+C'\le1.963\times10^{-7}<2\times10^{-6}$, and $Q\le2.1\times10^{-11}$ (`NUM`).

**Step 9 (combination).** By Step 6,

$$
\begin{aligned}
(1-\tau_\delta(T))\,R(T)&\le\sum_{\lvert t\rvert>T}m_\rho H\\
&\le\sum_\rho m_\rho H-\sum_{s_0\le\lvert t\rvert\le T}m_\rho H+\mathrm{Neg}\\
&\le\sum_k\operatorname{Re}Z_k+\mathrm{Neg}.
\end{aligned}
$$

Substituting Steps 7 and 8 gives Lemma U. The program checks $\tau_\delta(T)<1$ at every point where it uses the bound. QED. (manual derivation)

**Proof of the corollary.** $L_0\le\log\frac{T}{2\pi}+1$; $\tau_\delta$ decreases in $T$; and $\frac{\log(s+2)\,s}{(1/4+s^2)\,L_0(s)}$ decreases on $s\ge500$ (a product of two positive decreasing factors). Hence for $T\ge\delta+500$, $R(T)\le C_\delta\,\frac{\log(T/2\pi)+1}{\pi(T-\delta)}$ with

$$
C_\delta=\frac{\frac{\bar M}{m}(1+2\times10^{-6})+\pi\,\mathrm{NEG}\,\frac{500\log502}{(1/4+500^2)\,L_0(500)}}{1-\tau_\delta(\delta+500)}.
$$

The program finds $C_{20}\le1.003089$ and $C_{30}\le1.000561$ (`NUM`).

## 6. Constants (program output, `NUM`)

- $\bar M=14.7313110625\pm1.41\times10^{-12}$; $m=m_{400}=14.7313110625\pm6.29\times10^{-12}$; $\bar M/m-1\le3.4\times10^{-13}$.
- Grid: $\operatorname{Re}K>0$ on $[0,17.625]\times[-\frac12,\frac12]$.
- Upper bounds for $I_n(\delta)$:

| $\delta$ | $I_0$ | $I_1$ | $I_2$ |
| ---: | ---: | ---: | ---: |
| 20 | $3.241\times10^{-2}$ | $8.01\times10^{-1}$ | $2.03\times10^{1}$ |
| 25 | $1.202\times10^{-2}$ | $3.37\times10^{-1}$ | $9.71$ |
| 30 | $1.330\times10^{-3}$ | $5.06\times10^{-2}$ | $2.02$ |
| 35 | $6.126\times10^{-4}$ | $2.84\times10^{-2}$ | $1.33$ |
| 40 | $6.012\times10^{-4}$ | $2.79\times10^{-2}$ | $1.31$ |
| 50 | $6.500\times10^{-5}$ | $3.61\times10^{-3}$ | $2.05\times10^{-1}$ |
| 60 | $1.269\times10^{-5}$ | $8.54\times10^{-4}$ | $5.92\times10^{-2}$ |
| 80 | $2.189\times10^{-6}$ | $2.01\times10^{-4}$ | $1.85\times10^{-2}$ |
| 100 | $2.855\times10^{-7}$ | $3.04\times10^{-5}$ | $3.26\times10^{-3}$ |
| 150 | $2.440\times10^{-9}$ | $4.39\times10^{-7}$ | $7.97\times10^{-5}$ |

- $G_0\le1.813\times10^{-4}$, $M_1\le3.297\times10^{-3}$, $G_0+M_1+c_{\mathrm{tail}}\le3.478\times10^{-3}$ and $\mathrm{NEG}\le6.043\times10^{-2}$.
- $\tau_{20}(520)\le2.64\times10^{-3}$ and $\tau_{30}(530)\le1.19\times10^{-4}$; at $s_0=500$ the negative contribution is at most $4.40\times10^{-4}$ times the main term.

Independent floating-point cross-check (`guinand-weil-mass-bound-unconditional-float-crosscheck.py`: numpy, a separately written $\beta$, $21$ samples of $\eta$, the midpoint rule with step $\frac1{128}$): $\int_{-400}^{400}K$ agrees to $10^{-6}$; the floating-point values of the ten $I_0(\delta)$ are $0.978$ to $0.986$ times the upper bounds; those of $G_0$ and $M_1$ are $0.876$ times the upper bounds; and the first sample with $\operatorname{Re}K<0$ is at $x=17.652$. (floating point)

## 7. The explicit $N_0$

The function $\Phi$ of Theorem C, the ball-arithmetic grid of step $\frac1{500}$ on $[\lambda_0,60]$ and the $\lambda\ge60$ majorant are those of the archived program; only the mass bound is replaced by $\bar R_U$, with the $\delta$ that minimizes a floating-point model of the bound (the choice of $\delta$ does not affect correctness). The program copies the three functions `Phi`, `lambda0` and `phi_tail_bound` and adds the branch `GWU`.

The $\lambda\ge60$ majorant. Take $\delta=150$. For $T\ge2\delta$, $\frac{1}{T-\delta}\le\frac{1+2\delta/T}{T}$. On the unconditional track $T=\pi N(1+2\theta)$, and $\log\frac{T}{2\pi}+1\le\lambda+1-\log2+2\theta=:\mathrm{num}$. The negative-contribution term uses $\log(T+2)<2\,\mathrm{num}$ and $\frac{1}{s_0^2}\le\frac{(1+2\delta/T)^2}{T^2}$. Hence

$$
\begin{aligned}
R(T)&\le\frac{\mathrm{main}\cdot\mathrm{num}\cdot(1+\rho)}{\pi T},\\
\mathrm{main}&=\frac{\frac{\bar M}{m}(1+2\times10^{-6})}{1-\tau_{150}(T_{60})},\\
\rho&=\frac{2\delta}{T}+\frac{2\pi\,\mathrm{NEG}\,(1+2\delta/T)^2}{T}.
\end{aligned}
$$

This is the shape of the bound of the note under (H), so the majorant of the note applies unchanged. The program checks the premises used ($\rho<10^{-10}$, $s_0>500$, $\tau<10^{-6}$ and $\log(T+2)<2\,\mathrm{num}$). (manual derivation and `NUM`)

The results are in the table of Section 1. For every $c$ the program checks that $\Phi(\lambda_0)<h_0$, that every grid ball on $[\lambda_0,60]$ is below $h_0$, that the $\lambda\ge60$ majorant is below $h_0$, and that the cell at $\lambda_0-\frac1{500}$ is no longer entirely below $h_0$. The note's values of $N_0$ under assumption (H) are $16286, 8674, 6223, 5654, 5389$ ($c=1.5,2,3,4,6$); Lemma U gives the same numbers, or numbers larger by a few to a few tens.

Check against the zeros: the first 1200 zeros (Arb) give $R(\gamma_K)=(\text{frozen total mass})-\sum_{j\le K}\frac{2}{1/4+\gamma_j^2}$, and for each of the 916 indices $K$ with $\gamma_{K+1}\ge521$, $R(\gamma_K)<\bar R_U(\gamma_{K+1})$; the smallest ratio is $1.0124$, at $K=1195$. This step uses assumption (Z) and is a consistency check only.

## 8. The per-interval certificate on $[2,N_0-1]$

Result (`NUM`, under assumption (Z)): with termwise moduli, on the unconditional track and with $K'=20400$ ($\gamma_{20400}=18361.699\ldots$), the threshold of $[2,5302]$ is $18518$ ($\gamma_{18518}=16872.4605\ldots$). At $K=18518$ every node passes: $199$ nodes use the per-zero part, namely $198$ of the scanned nodes $2,\dots,5301$ (all in $(5000,5301]$) and the node $5302$, for which the supremum-times-mass certificate at $K=18518$ fails for all eight parameter sets; the others use the supremum-times-mass certificate (the count $198$ printed by the program covers the scanned nodes only). Every node passes the latter at $K'$, so every $K\ge18518$ is covered. At $K=18517$ the node $5302$ fails strictly for all eight parameter sets and both certificates (all lower end points are above $h_0$), so $18518$ is the smallest threshold for these eight kernels. One scan suffices: the threshold of the node $5302$ is that of the whole interval.

This meets $N_0=5303$ for $c=16$, so on the unconditional track every $N\ge2$ has an explicit number of zeros. For $N\le5302$ every $K\ge18518$ makes all nodes of $[2,N]$ pass (for $N\le1000$ the thresholds in the table of Appendix M are smaller); for $N\ge5303$ it suffices that $\gamma_K\ge\pi N+g_N$ (with the $g_N$ of the unconditional track and $c=16$).

Cost: the first 20400 zeros took 1198 s of wall time, and the certificate 8124 s of wall time, about 57 minutes of CPU (a 4-core machine with a load of 12 to 22 from other jobs). The driver first reproduced the threshold $161$ of Appendix M for $[2,100]$ on the unconditional track, with $K'=226$.

Method: Proposition B of the archived program, with termwise moduli, on the unconditional track, with the eight kernel parameter sets and the first $K'$ zeros (Arb, 200 bits). Assumption (Z) is the one used for the existing rows of the table of Appendix M, here with $K'=20400$: the first $K'$ zeros are simple zeros on the critical line, and they exhaust $(0,\gamma_{K'}]$. Zeros above $\gamma_{K'}$ may lie off the critical line (the supremum of the unconditional track and the factor $\sqrt{1+1/T^2}$). The tail mass $R(\gamma_K)$ is the frozen total mass minus the computed zeros; no mass bound is used. Driver: `explicit-truncation-per-interval-unconditional.py`.

## 9. Evidence and what was not checked

- The proof (Sections 4 and 5): manual derivation, written out by the author of this note; the only review is the second reading recorded in Section 11.
- Step 8 reuses Steps 1 and 4 to 7 of Lemma C2: the RH note derives them, and they were reread for this note and do not use RH; the digamma bound was not re-derived line by line.
- Constants: `NUM`, ball arithmetic with python-flint 0.9.0. The correctness of `acb.integral` and of Arb was not checked (not checked).
- The structure of Theorem C and its majorants are reused from the note; their evidence is as stated there (partly not checked).
- The per-interval certificate uses assumption (Z); the guarantees of Arb's `acb.zeta_zeros` were not checked (not checked).
- Lemma U does not use RH, so it also holds on the RH track; the $N_0$ of the RH track was not recomputed with it.

## 10. Recomputation

From the root of the experiments repository, with the programs in `experiments/quantum-geometry/replay/` (python-flint 0.9.0 and the standard library; the floating-point cross-check uses numpy). Every run prints one line per check (the driver also prints progress lines); the last line is `RESULT: as stated` (exit code 0) or `RESULT: FAILED` (exit code 1), and a failure prints `FAIL [...]`.

    python3 experiments/quantum-geometry/replay/guinand-weil-mass-bound-unconditional.py
    python3 experiments/quantum-geometry/replay/guinand-weil-mass-bound-unconditional.py --constants
    python3 experiments/quantum-geometry/replay/guinand-weil-mass-bound-unconditional-float-crosscheck.py
    python3 experiments/quantum-geometry/replay/explicit-truncation-per-interval-unconditional.py N KP --cache DIR
    python3 experiments/quantum-geometry/replay/explicit-truncation-per-interval-unconditional.py 5302 20400 --cache DIR
    python3 experiments/quantum-geometry/replay/explicit-truncation-per-interval-unconditional.py 100 226 --cache DIR

* default run: the constants, claim P, the values of Section 1, the two corollaries, the consistency checks of Sections 4, 5 and 7, and the $N_0$ table. About 5 minutes, longer under load (the final run: 367 s of wall time and 138 s of CPU on a loaded 4-core machine).
* `--constants`: only the constants, claim P, the values of Section 1 and the two corollaries (10 s of wall time, 5 s of CPU). `--quick` is the default run without the consistency checks.
* the floating-point cross-check: the comparisons of Section 6 (4 s and 12 s of wall time in two runs).
* `N KP`: the per-interval certificate on $[2,N]$ with the first `KP` zeros; `N = 0` only computes and caches the zeros. The zeros are cached in the file `zeros-KP.txt` of the directory `DIR`, by default the current directory, so `DIR` should be outside the repository. An existing cache file is reused.
* `5302 20400`: the run of Section 8. The zeros take about 20 minutes (1198 s of wall time) and are cached; the certificate takes about 2.3 hours of wall time (8124 s; about 57 minutes of CPU).
* `100 226`: control run; it reproduces the threshold $161$ of Appendix M for $[2,100]$ on the unconditional track (17 s of wall time, 9 s of CPU).

`--orig PATH` gives the checking program and the driver another location of `explicit-truncation-per-zero-and-n0-certificate.py`; by default both load it from their own directory.

The runs reported in Sections 1 to 8 were made with the same programs before they received their archived names. Archiving changed only the file names, the default locations of the loaded program and of the zero cache (with the new option `--cache`), and the documentation; the computations are unchanged. The archived programs were rerun with `--constants`, with `100 226` and as the floating-point cross-check; each printed `RESULT: as stated`, with the values reported above.

## 11. Review

A second reader read the proof and, from a clean copy, reran the checking program and the floating-point cross-check; both passed. The same reader checked the two corollaries with a separately written program against the first 1500 zeros: over 2426 pairs, the smallest ratio of the bound to $R$ is $1.0128$.

The second reader also reran the per-interval certificate of Section 8 in full from a clean copy, with freshly computed zeros (the file of zeros was byte-identical to that of the first run), after the control run `100 226` (threshold $161$). The result is the same: threshold $18518$, strict failure of the node $5302$ at $K=18517$, and `RESULT: as stated` (4581 s of wall time, of which 4293 s for the certificate).

A third reader, reading adversarially, re-derived the interface with the frozen declarations and Steps 3 to 9 of Section 5 and found no error and no use of RH. The same reader derived the four items of Theorem C that had not been checked before (the coefficients of the cutoff polynomial, $E_{\max}$, the prefactor of the narrow nodes and the monotonicity of the majorant for $\lambda\ge60$), and made three numerical checks with separately written programs. In floating point and under assumption (Z), Lemma U holds on all $20117$ gaps between consecutive zeros with $\gamma_{K+1}\ge520$ among the first $20400$ zeros, and the smallest ratio of the bound to $R$ is $1.001513$. Direct integration of $H$ at hypothetical zeros off the critical line, for four pairs $(s_0,\delta)$, left a positive margin in every case of Step 6, the smallest being $9.5\times10^{-6}$. At the node $5302$ the certificate value is $0.34574696<h_0$ at $K=18518$ and $0.34878830>h_0$ at $K=18517$, and nine further nodes pass from $K=18518$. That reader did not rerun the full interval, did not check the guarantees of Arb, and did not replay the Lean proofs.
