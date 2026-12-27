# Paired readings on the outer rim: coefficient classes and sharp error thresholds

Supports Section 30.6.3 of *Geometric Intuition for Quantum Computing*, the two paragraphs on paired readings at the conjugate zeros $1/2\pm i\gamma_1$ with the prime $17$: the coefficient example $(0,-1)\mapsto(-1,0)$, the classes of $16$ zero, $16$ full-gain and $32$ half-gain rows, the common report near $(0.103268,0.017057)$ with $32$ rows, the bound for $33$ rows with sharp threshold in $(0.008936,0.008937)$, and the zero-error distinction with $17$ rows at $H=3/4$.

Program: [`bridge-paired-readout.py`](bridge-paired-readout.py).

## Model (as in the book)

The classical Riemann hypothesis (frozen theorem `D5/S3/Zeros/GRH.riemannHypothesis`) gives $\rho_\pm=1/2\pm i\gamma_1$, with $14.134725139<\gamma_1<14.134725145$. Both histories receive $e^{\pm i\gamma_1\log(17)/2}$. Spins $s_1=(745+144i)/\sqrt{575761}$, $s_2=(756+65i)/\sqrt{575761}$; the bridge acts on $s_2$ alone by $(1-iu)/(1+iu)$, $u=H/57$. A report is the multiset of ordered pairs of absolute contrasts, with address names and signs erased; rival fits choose their own installation phase and mask; gains are calibrated; raw squared projections are unclipped with independent additive errors at most $\varepsilon$.

## Derivation

1. **Coefficients.** $\operatorname{Re}G(x+iy)=ax+by$ with $a=L\cdot R$, $b=(Li)\cdot R$. The difference of the two squared readings of unit spins is $(a^2-b^2)\operatorname{Re}W+2ab\operatorname{Im}W$, where $W$ is half the difference of the squared phased spins. The program checks that $\operatorname{Re}(Lq\bar R)$ at $q=1$ is $L\cdot R$ for all $64$ pairs, the book's example $L=(1+i+j+k)/2$, $R=(1-i-j+k)/2$ with raw pair $(0,-1)$ and contrast pair $(-1,0)$, and the class sizes: contrast coefficients $(0,0)$ for $16$ addresses, $(\pm1,0)$ for $16$, $(0,\pm1/2)$ for $32$.
2. **Rows.** With $F_\tau(t)=(|\cos t|,|\cos(t+\tau)|)$ and $\tau$ near $-2\gamma_1\log17$, the rows are $0$, $rF_\tau(t)$ and $(r/2)F_\tau(t-\pi/2)$, where $r=|\operatorname{Im}(s_2B(H)\bar s_1)|=[19(1-u^2)+360u]/[181(1+u^2)]$. So $R_0=19/181$ intact and $S=6840/32761$ at full severance, and $R_0<S<2R_0$.
3. **Common report with 32 rows.** Since $\cos^2t+\cos^2(t+\tau)=1+\cos\tau\cos(2t+\tau)$, a row of radius $a$ has norm between $\sqrt{1-k}\,a$ and $\sqrt{1+k}\,a$, $k=|\cos\tau|$. When $\sqrt{1-k}\,S<\sqrt{1+k}\,R_0$ the two folded curves (intact full gain and severed half gain) intersect; the program constructs the intersection explicitly and replays $16$ blind rows plus $16$ copies of the row near $(0.103268027,0.017057266)$ for both settings.
4. **Thresholds.** Each contrast moves by at most $2\varepsilon$, so two reports can be made equal exactly when the ideal rows can be matched within maximum-coordinate distance $4\varepsilon$. Blind-to-blind matches carry at most $16$ rows, and among the other edges only intact full gain to severed half gain can be close; it carries at most $16$ rows. Hence with $33$ rows some matched pair has distance at least $[\sqrt{1-k}\,S-\sqrt{1+k}\,R_0]/(2\sqrt2)$, attained on the diagonal with $16$ blind and $17$ half-gain rows on each side, and the reports meet at their midpoint at the sharp threshold. Over the whole ordinate enclosure (rational bounds for $\pi$, $\log17$ and the sine) the program places this threshold in $(0.008936,0.008937)$ and replays the midpoint collision at $\varepsilon=0.008936574319$.
5. **Milder attenuation.** At $H=3/4$ the program checks that $17$ surviving rows already give different reports at zero error.

## Running

```sh
python3 experiments/quantum-geometry/ch30-s06-s10-notes/bridge-paired-readout.py
```

Standard library only; under a second. Last line `PASS 189 checks`.

First posted as a discussion comment on the book repository.
