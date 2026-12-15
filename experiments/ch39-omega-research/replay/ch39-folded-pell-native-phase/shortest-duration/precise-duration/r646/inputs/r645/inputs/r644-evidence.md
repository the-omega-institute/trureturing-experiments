# Least physical budget at the R643 duration

Fix `eta = 2^-30` and `n = 6940592359`. For each degree $d\in\{38,39\}$ and loss $D\in\{D_+,D_{\rm abs}\}$, let $b^*_{d,D}$ be the minimum of $\lvert D-P_d(\eta)\rvert$ over the $64^n$ chronological native words. The seed is $ww^{\mathsf T}/10$ for $w=(2,1,1,-2)^{\mathsf T}$, the reader is $B=ZZ+ZX+XZ-XX$, and every address uses retention $1-\eta$ before normalized squaring. The alphabet is the pinned rational gate table at model revision `33b070763fe518b562f133e8d4abe9b2ea54f734`. [Pinned model](inputs/pinned-model.lean)

| Polynomial | Strict lower bound on $b^*_{d,D}$ | Strict upper bound on $b^*_{d,D}$ |
| --- | ---: | ---: |
| $P_{38}$ | $2^{-(136\cdot2^n+2378)}$ | $3443\cdot 2^{-200}$ |
| $P_{39}$ | $2^{-(136\cdot2^n+2438)}$ | $3443\cdot 2^{-200}$ |

The unresolved gap for degree $d$ and either loss has width $3443\cdot 2^{-200}-2^{-(136\cdot2^n+c_d)}$, where $c_{38}=2378$ and $c_{39}=2438$. The lower bounds separate every physical score from the target algebraically. The optimal word and the value of the least budget within the gap remain unknown. In particular, the lower endpoint of R643's certified interval $2^{-56}\eta^4$ is strictly above the least budget. [R643 interval](inputs/r643-audit.md)

The independent count arithmetic and the inherited R642 all-word envelope exclude every shorter word for budgets $b\le 2^{-11}\eta^4$. Thus the exact minimum duration is $n$ throughout the closed interval $[3443\cdot 2^{-200},2^{-11}\eta^4]$. At the true least fixed-length budget, some word of length $n$ attains the budget by finiteness, and the same exclusion applies to shorter words. [All-word envelope](inputs/r642-envelope.md) · [Exact replay](runs/certificate/stdout)

## Integer score separation

Let $X_0=ww^{\mathsf T}$, an integral positive semidefinite matrix of trace 10. Write a gate as $G=A/2$ with integral $A$ and $A^{\mathsf T}A=4I$. If $X$ is the current integral matrix and $T=\operatorname{tr}X$, form $Y=AXA^{\mathsf T}$ and $Z=(2^{30}-1)Y+\operatorname{diag}Y$. Here the diagonal map retains the diagonal and sets all other entries to zero. Dividing $Z$ by $2^{32}T$ gives the exact dephased, conjugated state. Take the next integral representative to be $Z^2$. Since $Z\succeq0$ and its trace is $2^{32}T$, $T'\le 2^{64}T^2$. Hence $T_n < 2^{68\cdot 2^n-64}$.

The score for either convention has the form $s/T_n$, where $s\in\mathbb Z$ is the trace of $BX_n$ or its absolute value. The pinned matrix satisfies $B^3=8B$ and is symmetric, so $|s/(\sqrt8 T_n)|\le 1$. Write $1-P_d(\eta)=a_d/h_d\in(1/2,1)$ in lowest terms. The exact coefficient arrays give $h_{38}=2^{1251}$ and $h_{39}=2^{1281}$. The integer $8a_d^2T_n^2-h_d^2s^2$ is nonzero since $\sqrt8$ is irrational and $a_dT_n>0$. The difference of squares gives
\[
 |D-P_d(\eta)| > \frac{1}{16 h_d^2 T_n^2}
 > 2^{-(136\cdot2^n+2\log_2 h_d-124)}.
\]
The proof covers all words of length $n$, regardless of reader compatibility or suffix. [P38 coefficients](inputs/c38-jets.json) · [P39 coefficients](inputs/c39-jets.json)

## Three words of length `n`

All three witnesses have the form $C_{2107599937}A^aF^fW$, with chronological address blocks $A=(0,10)$, $F=(1,26)$, $C_j=(11)A^{(j-1)/2}(16)$, and $W=(0,0,0)(8)^{34}(1,37)$. The exact matrix checks give rows $00$, $10$, and $2^j0$ for the first three blocks, each with identity product. The attachment has one center, a $+B$ terminal pullback, and the winning suffixes of depths 37 and 38 for $P_{38}$ and $P_{39}$, respectively. Both loss conventions agree on these words. [Original near word](inputs/r639-result.json) · [Original alternate](inputs/r643-crosscheck.md)

| Word | $a$ | $f$ | $(y-Y_{20})/\eta^3$ in millionths | $D-P_d$ in units of $2^{-80}\eta^4$, for either $d$ |
| --- | ---: | ---: | ---: | ---: |
| Near | 2335649131 | 80847060 | $[838185,838187]$ | $[91815,92356]$ |
| Phase-band alternate | 2067213675 | 349282516 | $[-134217727393116,-134217727393115]$ | $[2354265691116899113860,2368100749047073070874]$ |
| Two further $A$-to-$F$ replacements in the near word | 2335649129 | 80847062 | $[-161815,-161813]$ | $[3421,3443]$ |

The retuned word is strictly closer to both loss polynomials than the archived near witness. The alternate stays in the closed phase band $\lvert y\rvert\le\eta^2/5$ and exceeds each polynomial and the near witness by more than $2^{-11}\eta^4$. The retuned witness provides the common upper bound, with no claim of optimality among all words. [Exact intervals](runs/certificate/stdout)

## Phase calculation for the compressed words

Use the chart of the R639 signed phase estimate. In unit trace the plus and minus blocks have traces $p=1-q$ and $q$, and take the form
\[
 \tfrac12\begin{pmatrix}p+V&U\\U&p-V\end{pmatrix},
 \qquad \tfrac12\begin{pmatrix}q+T&0\\0&q-T\end{pmatrix}.
\]
Write $y=\log(V/U)$, $t=T/V$, $e_i\in\{1,-1,0\}$ for the sign of row $i$, and $\kappa=\eta/(2-\eta)$. Subscripts on states refer to the cut just after that row. For a side row of sign $e$, the phase increment is
\[
 \ell+\log(1+e\kappa t),\qquad
 \ell=\log((1-\eta/2)/(1-\eta)).
\]
The side update for $t$ is $AB$, where $A=q_{\rm pin}/(1-q_{\rm pin})$, $B=(t+e\kappa)/(1+e\kappa t)$, and $q_{\rm pin}=\eta/2+(1-\eta)q$. In this calculation $A,B$ denote scalar factors. A center contributes exactly $\log(1-\eta)$ to phase. The inherited prefix bounds are $b_++q\le2\eta^2$ for the smaller plus eigenvalue $b_+$, $|t_i|\le\eta^2$, and $|t_i-e_i\eta^2/4|\le3\eta^3$. For every side the error of the leading phase correction $e_ie_{i-1}\eta^3/8$ is at most $8\eta^4/5$. [Recurrences and prefix bounds](inputs/r639-phase.md)

For two consecutive side rows, this calculation also keeps the cubic term of $t_i$. In the first of the two, let $v=V_{i-2}$ denote its inlet coordinate. After the first side,
\[
 \left|q_{i-1}-\tfrac18(1+v^2)\eta^2\right|\le3\eta^3.
\]
Indeed $q'=(q_{\rm pin}^2+T_{\rm pin}^2)/(2\operatorname{tr}M_{\rm pin}^2)$ and $T_{\rm pin}=(1-\eta/2)T+e\eta V/2$. The numerator before division by $\operatorname{tr}M_{\rm pin}^2$ differs from $(1+V^2)\eta^2/8$ by at most $(3+5\eta)\eta^3/2$. The denominator is in $[1-3\eta,1]$ by the largest-eigenvalue bound. Combining these gives the displayed error for $\eta\le1/100$.

At the second side, expand $A$ about $\eta/2+(3/8+v^2/8)\eta^2$ and $B$ about $e_i\eta/2+(e_i+e_{i-1})\eta^2/4$. Their errors are at most $8\eta^3$ and $4\eta^3$, respectively. For $A$, expand $q_{\rm pin}/(1-q_{\rm pin})$ through its square. If $x=q_{\rm pin}$, the combination $x+x^2-\eta/2-q-\eta^2/4$ is $-\eta^2 q+(1-\eta)^2q^2$, bounded in magnitude by $6\eta^4$. Use the preceding bound on $q_{i-1}$ and bound the remaining geometric tail by $x^3/(1-x)$. For $B$, use the inherited bound on $t_{i-1}$ and $|\kappa-\eta/2-\eta^2/4|\le\eta^3/(4(2-\eta))$. The replay checks the rational constants giving $|B|\le0.53\eta$. The product satisfies
\[
 \left|t_i-e_i\eta^2/4-
   \eta^3\bigl(e_i(5/16+v^2/16)+e_{i-1}/8\bigr)\right|
 \le 8\eta^4.
\]

For row $j=i+1$ in either constant-sign or alternating bulk run, put $\sigma=e_je_{j-1}$. Then $e_je_{j-2}=1$. Its phase correction is
\[
 \frac{\sigma\eta^3}{8}
 +\frac{\eta^4}{32}\bigl(7\sigma+2+\sigma L(y_{j-1}^{(0)})\bigr)
 +E_j,
 \qquad |E_j|\le 5\eta^5.
\]
Here $y^{(0)}$ uses only the phase increments $\ell$ and $\log(1-\eta)$, and $L(y)=e^{2y}/(1+e^{2y})$. The logarithm error follows from the preceding $t$ expansion, the expansion of $\kappa$, and $|\log(1+x)-x|\le x^2/(2(1-|x|))$. For replacing $V_{j-3}^2$ by $L(y_{j-1}^{(0)})$, use $V^2=R_+^2 L(y)$ with $R_+=1-2b_+-q\ge1-4\eta^2$. The inherited lag estimate gives $|y-y^{(0)}|<\eta^2$ at any cut through $n$, and the two intervening baseline side steps have size $\ell<\eta$. Since $|L'|\le1/2$, the substitution error is bounded by $8\eta^2+(\eta^2+2\eta)/2<2\eta$. The sum of these errors is below $5\eta^5$ by the exact scalar inequalities in the replay.

The bulk of the $A$ run has $\sigma=1$, and the bulk of the $F$ run has $\sigma=-1$. For the first two rows of each run, use their actual leading lag with the R639 bound, and absorb the magnitude of the added quartic term into the error. Its absolute coefficient is at most $5/16$ per row. Do the same leading-lag calculation without a quartic correction on the side after the long center block and the 38 sides in $W$. The cluster contributes $2107599937\log(1-\eta)$ before its final side. The leading term for the complete word is
\[
 -\log(4/3)+k\ell+m\Delta+\eta^3 J/8,
 \qquad \Delta=\log((1-\eta/2)^2/(1-\eta)),\quad
 J=2(a-f)+J_W .
\]
To sum the bulk quartic terms, use monotonicity of $L$. Each left Riemann sum on the baseline progression of step $\ell$ differs from its integral divided by $\ell$ by at most one. For $r=e^{y^{(0)}}$, the antiderivative in $y^{(0)}$ is $\log(1+r^2)/2$. This reduces the calculation to three potential values at the bulk start, split, and end. The total phase interval pads the result by
\[
 \Bigl(43\cdot\tfrac85+4\cdot\tfrac5{16}+\tfrac2{32}\Bigr)\eta^4
 +2(a+f)\cdot5\eta^5,
\]
with outward arithmetic rounding. The script uses 300-bit dyadic intervals, binary exponentiation for the baseline ratios, and a rational log series with a geometric tail. [Exact phase implementation](certify.py)

For the physical loss, use the R635 matched pure-inlet comparison at the common depth-38 suffix. Its jets at $Y_{20}$ agree with $P_{39}$ through degree 39, and the slope jets vanish through degree 20. On the small phase intervals above, the R635 curvature bound around $1/4$ yields the phase-square interval, with a linear slope error at most $768(\eta/2^{-16})^{21}|y-Y_{20}|$. The transfer and series tails are bounded by $9\cdot3^{38}\eta^{40}+6(\eta/2^{-16})^{40}$. Adding the exact positive increment $P_{39}-P_{38}$ gives the corresponding $P_{38}$ interval. The use of the R635 estimates is local to this common suffix. The all-word duration exclusion uses R642's envelope, which covers the specified dyadic defect. [Matched geometry](inputs/r635-geometry.md) · [All-word envelope](inputs/r642-envelope.md)

## Reproduction

Run `python3 -I -B certify.py` with Python 3.11 or newer from this directory. The certificate uses the standard library and checks the copied input hashes. The replay also checks the quartic correction against direct integer matrix evolution on short constant and alternating native side runs. The recorded invocation, input and output streams, and exit are in [runs/certificate](runs/certificate). Source origins and SHA-256 digests are in [provenance.json](inputs/provenance.json). Tracked delivery belongs to root. Book validation uses hosted CI and Pages.
