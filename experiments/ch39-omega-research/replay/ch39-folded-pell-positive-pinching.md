# Two label-retained J.5 beats from one Pell seed

For the supplied bank $`\{(2,1)\}`$ and $`\eta=1/10`$, the sharp
absolute fixed-readout score through two preparation beats is
$`604588860/215166211`$. The gain over the all-finite-word coherent
ceiling $`14/5`$ is $`10617346/1075831055`$. The source, gate addresses
and terminal parities are those of the coherent experiment.
[Experiments #3743](https://github.com/the-omega-institute/trureturing-experiments/pull/3743) · [Pinned protocol and coherent proof](https://github.com/the-omega-institute/trureturing-experiments/blob/5410d67d9a828d5536a6b3002f414f1ab811867a/experiments/ch39-omega-research/replay/ch39-folded-pell-preparation.md) · [Chapter 39 Q2](https://github.com/the-omega-institute/trureturing-books/issues/10341)

## Preparation and gate

The seed $`(m,n)=(2,1)`$ obeys $`m^2-2mn-n^2=-1`$. It starts on the
first sheet with payload $`ww^{\mathsf T}/10`$, where $`w=(2,1,1,-2)`$
in slot order $`(1,i,j,k)=(00,01,10,11)`$. For each retained address,
write $`G(q)=\overline{u q\bar v}\,i`$. The orthogonal step is
$`O=X_{\mathrm{sheet}}\otimes G`$. Apply $`O\rho O^{\mathsf T}`$, keep
its diagonal entries and multiply every off-diagonal entry by $`9/10`$.
Call the resulting matrix $`A`$. The state after the beat is
$`A^2/\operatorname{tr}(A^2)`$. The occupied sheet therefore swaps
on each beat. [Appendix J.5, retained-label recurrence](https://github.com/the-omega-institute/trureturing-books/blob/dbffb3806abff0345b038d1a06543f289edff88b/books/quantum-geometry/en/appendix-j-s05-klein64-two-sheet-beat.md#L33-L40)

Repeat the address $`u=(1-i-j+k)/2,\ v=(1-i+j+k)/2`$ twice. Under
independent uniform J.5 addresses this word has probability $`1/4096`$.
Accept the word before choosing the terminal setting and use that common
accepted state in all four contexts. The output of the exact quaternion
gate construction is the doubled matrix $`B=2G`$.

~~~text
 1  1 -1 -1
 1  1  1  1
-1  1  1 -1
-1  1 -1  1
~~~

For an integer payload $`P`$ representing $`P/\operatorname{tr}P`$,
multiply $`BPB^{\mathsf T}`$ entrywise by 10 on the diagonal and 9
off it to obtain $`C`$. The true pinched matrix on the occupied sheet
is $`C/(40\operatorname{tr}P)`$. Thus $`C^2/\operatorname{tr}(C^2)`$
implements the required normalized square. Start with $`P=ww^{\mathsf{T}}`$
and remove the common entry factor after each square to obtain these
exact denominators.

| Beat | Occupied sheet | $`\operatorname{tr}(C^2)`$ | Entry gcd of $`C^2`$ | Primitive payload trace | $`\operatorname{tr}(A^2)`$ |
| --- | --- | --- | --- | --- | --- |
| 1 | second | 139936 | 16 | 8746 | $`4373/5000`$ |
| 2 | first | 106722440656 | 4 | 26680610164 | $`6670152541/7649251600`$ |

The replay emits both primitive matrices and compares them entry by entry
with the full eight-slot normalized recurrence. Both payloads have rank
four. The repeated gate fixes $`w`$, so the first pinch adds a positive
diagonal to a positive semidefinite matrix. Orthogonal conjugation,
pinching at this retention, and squaring then preserve positive
definiteness on the occupied sheet.

## Terminal plus probabilities and score

The sheet-blind terminal analyzer applies the listed gate and assigns a
sign to every slot. Supply its address for each setting, or draw the
address independently with positive probability for each required label
and match on the label. Terminal slot probabilities are the rotated
diagonal entries. A terminal slot pinch preserves them. The normalized
square is a preparation step.

Put $`s_0=(1-i-j-k)/2`$, $`s_1=(1-i-j+k)/2`$. The plus probabilities
have common reduced denominator $`13340305082=26680610164/2`$.

| Parity | Address | Signs in slot order | Plus numerator |
| --- | --- | --- | --- |
| $`ZZ`$ | $`(s_0,s_0)`$ | $`(-1,1,-1,1)`$ | 10947472021 |
| $`ZX`$ | $`(s_0,s_1)`$ | $`(1,1,-1,-1)`$ | 11775569581 |
| $`XZ`$ | $`(s_0,s_1)`$ | $`(1,-1,1,-1)`$ | 11775569581 |
| $`XX`$ | $`(s_1,s_0)`$ | $`(1,-1,-1,1)`$ | 2416051441 |

For each parity $`E=2P(+)-1`$. The signed score
$`E_{ZZ}+E_{ZX}+E_{XZ}-E_{XX}`$ is
$`74969018640/26680610164=604588860/215166211`$ after division by 124.

Run from the experiment repository root with the #3743 dependency present.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-positive-pinching.py
~~~

The exact replay checks all 64 one-beat and all $`64^2=4096`$ ordered
two-beat words. The one-beat maximum is $`12255/4373`$. At depth two
there are 32 maximizers of each sign. Every common mixture of completed
histories of depth at most two obeys the same absolute bound by linearity
of the terminal score. This is finite-horizon mixed-state reachability
in the label-retained J.5 model with a joint fixed terminal analyzer.
At arbitrary finite depth the witness gives a lower bound, with the
sharp value open. A physical realization of the stipulated normalized
square and access to separated regional detectors are outside this result.

## Exact response of the first beat

Use just the first occurrence of the address above. It has IID uniform
preparation probability $`1/64`$. Set $`\lambda=1-\eta`$ and keep the
same seed, pre-setting acceptance, and four terminal parities.
The gate fixes $`w`$. In the ordered Bell basis
$`(\Phi^-,\Psi^+,\Phi^+,\Psi^-)`$, the pinched seed has a symmetric
block with entries $`a=2(1+\lambda)/5`$, $`b=2\lambda/5`$ and
$`d=(1+\lambda)/10`$. The other diagonal entries are
$`2(1-\lambda)/5`$ and $`(1-\lambda)/10`$.

The pinched state's purity is $`(17+33\lambda^2)/50`$. On the squared
block the unnormalized CHSH numerator is $`2(a^2-d^2)+4b(a+d)`$.
Dividing by the purity gives the signed score and its excess.

~~~math
C(\lambda)=\frac{5(3+14\lambda+11\lambda^2)}{17+33\lambda^2},
\qquad
C(1-\eta)-\frac{14}{5}=
\frac{\eta(24-187\eta)}{5(17+33(1-\eta)^2)}.
~~~

The score is positive on $`0\le\eta\le1`$. Its absolute value exceeds
$`14/5`$ exactly for $`0<\eta<24/187`$, with equality at both ends of
that open interval. At $`\eta=1/10`$ the score is $`12255/4373`$ and
the gain is $`53/21865`$. The derivative in $`\lambda`$ has the sign
of $`119+88\lambda-231\lambda^2`$. Over real strengths in $`[0,1]`$
the fixed address therefore attains its unique maximum
$`(715+25\sqrt{1177})/561`$ at $`\lambda=(44+5\sqrt{1177})/231`$.

The same replay checks the trace and CHSH numerator of the first square
at $`\eta=0,1/10,24/187,1`$ using exact rational matrix arithmetic.
Each quantity is quadratic in the strength, so agreement at three
distinct values determines it identically. The interval and the optimum
apply to the prescribed one-beat address. The bank enumeration above
compares all the tested words at the fixed strength $`1/10`$.

## Calibrating the fixed first beat with its existing parity readouts

Use the same seed, retained address and terminal $`ZZ`$ and $`XX`$ effects as
the first-beat response. Put $`Z_0=E_{ZZ}`$, $`X_0=E_{XX}`$, and
$`d_\lambda=17+33\lambda^2`$ for $`\lambda=1-\eta`$.

In the first Bell block $`(\Phi^-,\Psi^+)`$, $`ZZ`$ has signs $`(1,-1)`$
and $`XX`$ has signs $`(-1,1)`$. The difference of the squared block
diagonal entries is $`a^2-d^2=3(1+\lambda)^2/20`$; the off-diagonal
entry contributes the same square to both diagonal entries. On the two
remaining Bell states, both parities have signs $`(1,-1)`$ and the
difference of the squared diagonal entries is $`3(1-\lambda)^2/20`$.
Dividing the corresponding sums and differences by the purity gives

~~~math
Z_0=\frac{15(1+\lambda^2)}{d_\lambda},\qquad
X_0=-\frac{30\lambda}{d_\lambda}.
~~~

The $`ZZ`$ expectation alone determines $`\lambda\in[0,1]`$:
$`33Z_0-15=240/d_\lambda>0`$ and
$`\lambda^2=(15-17Z_0)/(33Z_0-15)`$.
With both contexts the recovery is rational,
$`\eta=1+8X_0/(33Z_0-15)`$. The pair must obey

~~~math
64X_0^2=(15-17Z_0)(33Z_0-15),\quad
3/5\le Z_0\le15/17,\quad X_0\le0.
~~~

These conditions also suffice for some strength in the model's allowed
range. At $`\eta=1/10`$ the pair is $`(2715/4373,-2700/4373)`$.
This determines the supplied strength from ideal expectations under the
specified preparation and readout.

The replay checks both parity numerators and the recovery identity at the
same exact strengths as the first-beat score. The parity numerators are
quadratic in the strength before normalization.
