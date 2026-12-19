# Finite Pell bound for the rooted suffix `122`

Fix one rational retention $c\in[81/100,163/200]$ for the whole history, so the strength $\eta=1-c$ lies in $[37/200,19/100]$. Start from the native seed $(2,1,1,-2)$. Let any finite native gate prefix reach DFA tag 0, including the empty prefix, and append gates whose chronological co-moving retained rows are `122`. For every such realization,
$$
 0.0089<-h_2<0.0115,\qquad |h_3|<0.014,\qquad
 |S_{\rm lab}|<2799/1000 .
$$
Here $h_i$ is the signed relative-minus coordinate after row $i$ of the suffix, and $S_{\rm lab}$ uses the four fixed laboratory settings from the native model. The per-retention cap for $|h_3|$ strictly improves the threefold sign-blind composition on the same chart box.

## Transport and the invariant at entry

In the positive chart of the coefficient source, write
$$
 (u,v,t,h)=\left(\frac{2x}{w+z},\frac{a+b}{w+z},
 \frac{w-z}{w+z},\frac{a-b}{a+b}\right).
$$
Thus the seed with $w=1$ has $(x,a,b,z)=(4/5,3/5,3/5,1)$ and chart $(4/5,3/5,0,0)$. The two PSD blocks give $u^2+v^2\le1$ and $t\ge |h|v$. The trace-one payload is one quarter of the coefficient expansion in the representative $w=1$ used below. The square formulas and positive retention preserve $w,x,a,b>0$ and $z\ge0$. For the native matrix operation, positive weights $(d,o)=(\operatorname{den} c,\operatorname{num} c)$ implement a common positive scaling of the pinch with retention $c=o/d$. This common scale cancels in trace normalization. Convex interpolation of dephasing and the identity preserves PSD. A pinched state with positive trace has a square with positive trace. Both block trace weights are strictly positive after a side pinch because $0\le z\le1$ and its retained $z$ becomes $cz<1$. The initial seed has a zero minus-block weight and its chart remains well-defined. The first side pinch makes both weights positive before the first square.

For a side row put $e=(1-c)/(1+c)$, $\phi_e(x)=(e+x)/(1+ex)$, and $\sigma=1$ for row 1 and $-1$ for row 2. Lean uses indices 0 and 1. The pinched coordinates are
$$
 U=\frac{(1-e)u}{1+et},\quad V=\frac{(1+\sigma eh)v}{1+et},\quad
 J=\phi_e(t),\quad G=\phi_e(\sigma h).
$$
The square gives
$$
 N=1+U^2+V^2,\qquad t'=\frac{J^2+G^2V^2}{N},\qquad h'=\sigma JG.
$$
For row 3 the pinched chart is $(u,cv,t,h)$ and the square uses $\sigma=1$. The stored doubled frame evolves as $2\Gamma_i$ with $\Gamma_i=g_i\Gamma_{i-1}$. Pulling the laboratory diagonal pinch back by that cumulative frame gives the co-moving row at beat $i$. Thus the suffix uses signs $+,-,-$. The exact quotient takes $0\to1\to5\to10$. Tag 0 describes a class of endpoint subsets and can occur with a nonseed payload. Tag 10 admits the common-sign Bell form and the center form $x+z$.

Let $M=3/200$, $e_0=37/363\le e\le E=19/181$, and $p=\phi_E(M)^2=18861649/1314570049<M<e_0$. Every rooted prefix stays in $0\le t\le M$, $|h|\le M$. Indeed the seed lies there, each side row sends these quantities to at most $\phi_e(M)^2\le p$, and row 3 sends them to at most $M^2$. The positivity and PSD properties hold for the same prefixes by the matrix and coefficient arguments above.

## Signed interval and stronger terminal cap

Write $P=\phi_e(M)$, $L=\phi_e(-M)>0$, and define the sign-blind single-step cap $F_c(x)=\phi_e(x)^2$ for side rows. The first row gives $h_1=AB>0$ with $A=\phi_e(t)\in[e,P]$, $B=\phi_e(h)\in[L,P]$. As $AB\le P^2\le p<e$, row 2 gives $h_2=-\phi_e(t_1)\phi_e(-AB)<0$. With $m=\max(A,B)$, we have $t_1\le m^2$, $AB\ge mL$. It follows that
$$
 e\phi_e(-P^2)\le -h_2\le
 \max_{e\le m\le P}\phi_e(m^2)\phi_e(-mL)=U(c,M).
$$
The right side is the positive-$L$ branch of the registered envelope. On the chosen band it equals $\phi_e(P^2)\phi_e(-PL)$. In fact the derivative numerator of the maximand is proportional to
$$
 -eL+2em-3L(1+e^2)m^2+2eL^2m^3-eLm^4 .
$$
Using $L\le e$, $m\ge e$, $P<1/8$, and $1/10<e<11/100$, its ratio to $e$ is bounded below by
$$
 1/10-3(1+(11/100)^2)/64-(11/100)/4096>0 .
$$
The sharpness argument for the larger chart varies its plus coordinates. The transfer of the registered envelope uses its upper inequality. At the literal seed one can set $M=0$ for the first pair, and
$t_1=e^2(1+(3/5)^2)/(1+((1-e)4/5)^2+(3/5)^2)<e^2$.
The actual $-h_2=\phi_e(t_1)\phi_e(-e^2)$ is strictly below $U(c,0)$.

The row-2 orientation at entry to the third pinch is $s=-h_2>0$. Put $Q_2=F_c(F_c(M))=\phi_e(P^2)^2$. Then $t_2\le Q_2\le P^2$, and $U(c,M)<Q_2$. Consequently
$$
 |h_3|=\phi_e(t_2)\phi_e(s)
 \le\phi_e(Q_2)\phi_e(U(c,M))<F_c(Q_2).
$$
For uniform rational constants take
$$
 s_0=e_0\phi_{e_0}(-p),\qquad
 s_1=\phi_E(p)\phi_E(-e_0\phi_{e_0}(-M)).
$$
Monotonicity of $\phi_e(x)$ in $e,x\in(-1,1)$ gives $s_0\le s\le s_1$. The exact checks give $s_0>89/10000$, $s_1<23/2000$, and $\phi_E(p)\phi_E(s_1)<7/500$.

## Laboratory Bell bound

The Bell denominator uses the square of the oriented minus coordinate. The positive lower endpoint $s_0$ is the part of the signed interval that strengthens its lower bound. PSD gives $U^2+V^2\le1$ immediately before the second square. Its $J\ge e$ therefore gives $t_2\ge e^2/2$. For the final row, write $U,V,J,G$ for its pinched chart and set
$$
 k=1-e_0,\qquad J_0=\phi_{e_0}(e_0^2/2),\qquad G_0=\phi_{e_0}(s_0),\qquad W=U/k.
$$
Then $J\ge J_0$ and $G\ge G_0$. The point $(u/(1+et_2),V)$ is the convex average of $(u,v)$ and $(0,sv/t_2)$ with weights $1/(1+et_2)$, $et_2/(1+et_2)$. Both points lie in the unit disk by PSD. Because $0\le W\le u/(1+et_2)$, also $W^2+V^2\le1$.

At the final square the arm sum is $4(U+V)/D$ with $D=1+U^2+V^2+J^2+G^2 V^2$. Let $B_*=2799/1000$, $\alpha=2/B_*$, $\lambda=29/500$, $a_*=k^2+\lambda$, $b_*=1+G_0^2+\lambda$. Completing squares gives
$$
\begin{split}
 D-2\alpha(U+V)
 &\ge \rho+a_*\left(W-\frac{\alpha k}{a_*}\right)^2+
 b_*\left(V-\frac{\alpha}{b_*}\right)^2+\lambda(1-W^2-V^2),\\
 \rho&=1+J_0^2-\lambda-\alpha^2\left(\frac{k^2}{a_*}+\frac1{b_*}\right)>1/10000 .
\end{split}
$$
The last inequality is a rational comparison checked by the replay. The arm sum is strictly below $B_*$. At tag 10 the absolute laboratory score is bounded by the maximum of the arm sum and $x'+z'\le2$, since every individually normalized Pauli coefficient is at most one in absolute value. The native frame enumeration establishes these terminal forms, including the center form. This proves the asserted bound for every gate realization in scope.

## Reproduction

Run `python3 -EBS experiments/ch39-omega-research/replay/ch39-folded-pell-suffix122/replay.py` from the experiments repository root. The script verifies the rational comparisons, then replays the landed native-language source for all 576 frames and 36,864 transitions. It checks the full matrix evolution of the lexicographically first positive-readout witness at $c=81/100,13/16,163/200$. Using the source's lexicographically sorted eight quaternion addresses, its chronological pairs are `(0,0), (0,1), (1,7)`. Its final frame preserves the center axis up to sign and pulls the fixed laboratory Bell matrix back to the positive original Bell matrix. At $c=13/16$ the exact score is $51793163329399013884180/18525295029113997189529$. The continuous parameter comparison in the proof uses rational inequalities over the entire band.

The expected SHA-256 of stdout is `7930b7bde9ef83bdb06c00e58e0900b4b8f2be092d62d67e92f87265bc676b43`.

[Ordered side-pair experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/3799) · [Coefficient and chart step](https://github.com/the-omega-institute/trureturing/blob/8f0c38f4625661439dff61c924aad0a95b9e48e3/D5/S3/Quantum/AURICOmega/SheetBeat/PellRelativeMinusCap.lean) · [Native language and transport](../ch39-folded-pell-native-language.py)

The [retention boundary certificate](boundary.md) extends the universal bound through `c=0.81916` and gives explicit relaxed-chart and native examples above the score cap.

[First-failure bracket for finite rooted suffix 122](first-failure/README.md)

[Tight retention interval for rooted suffix 122](refinement/README.md)
