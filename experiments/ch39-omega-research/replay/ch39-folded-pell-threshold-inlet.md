# The narrow Pell suffix inlet and a finite threshold witness

Use the fixed preparation, gates and readout from the landed threshold experiment. [Pell threshold experiment](ch39-folded-pell-threshold.md) In the comparison interval \(c\in[16257/20000,203233/250000]\), suppose a nonempty history reaches an absolute score at least \(14/5\). It ends in 132 or 231. Orient the signed difference \(d\) toward the entry side of this suffix, so the suffix is 132 after exchanging sides when required. If \(\rho_0=v_0/u_0\) is the ratio immediately before the first row of the suffix, then
\[
\frac{979}{1000}<\rho_0<\frac{10009}{10000}.
\]
When the preceding row is the same side as the suffix entry, \(\rho_0<624/625\). When it is row 3, \(\rho_0<4997/5000\).

## The final pinch has a narrow slope

Put \(C=203233/250000\), \(e=(1-c)/(1+c)\), \(k=1-e\), \(e_0=(1-C)/(1+C)\), and \(k_0=1-e_0\). Use the closed bounds \(e<E=21/200\), \(t\le T=2/125\), \(|d|\le Dv\) for \(D=3/200\), and \(|d|\le t\). The final row is 2 and its input has \(d>0\) by the signed condition of the threshold experiment. Write
\[
(U,V,J,K)=\frac{(ku,\ v-ed,\ e+t,\ d-ev)}{1+et},
\qquad W=U/k_0,\qquad N=1+U^2+V^2+J^2+K^2 .
\]
The attaining Bell arm sum is \(4(U+V)/N\). Set \(\alpha=5/7\) and \(\Delta=N-2\alpha(U+V)\), so a threshold-reaching word has \(\Delta\le0\).

The quadratic estimate uses only the last three updates. Put \(j=1+e_0^2\) and \(a_0=1+2ET^2\). Because \(J=e+\ell t\) and \(-K=eV-\ell d\) for \(\ell=(1-e^2)/(1+et)\), we have \(N\ge U^2+j(1+V^2)\). Indeed \(t-Vd\ge0\), and the residual equals \(2e\ell(t-Vd)+\ell^2(t^2+d^2)\). Also \(W\le u\) and \(V\le v\). The disk average of \((u,v)\) and \((0,-d/t)\), with weight \(1/(1+et)\) on the first point, has coordinates \((u/(1+et),V)\). The second point is unnecessary at \(t=0\). This gives \(1-W^2-V^2\ge (1-u^2-v^2)/a_0\), using \(t\le2T^2\) after row 3.

Let \((p,r)\) be the plus pair immediately after the entry row 1, \(b=\sqrt{1-p^2-r^2}\), \(s=(1-p^2-c^2r^2)/(1+p^2+c^2r^2)\), and \(Z=(1+s)b\). The row 3 update gives \((u,v)=(1+s)(p,cr)\) and \(1-u^2-v^2=s^2\). With \(g_3=C^{-2}-1\) and \(g_1=k_0^{-2}-1\), we have
\[
2s(1+s)\ge g_3V^2+Z^2,\qquad 2Z(1+s+Z)\ge g_1W^2 .
\]
The first follows from \(2s(1+s)=(c^{-2}-1)v^2+Z^2\). The second follows from \(2b(1+b)\ge g_1p^2\), which is the entry row's disk ellipse \((U_{\rm entry}/k)^2+V_{\rm entry}^2\le1\) after squaring.

Take \(\lambda=307/5000\), \(h=53/10000\), \(m=3/12500\). Add and subtract \(\lambda(1-W^2-V^2)\) in the lower bound for \(\Delta\). Bound its positive occurrence by \(\lambda s^2/a_0\), then subtract \(h\) and \(m\) times the two nonnegative residuals in the displayed inequalities. Minimizing the remaining quadratic in \(s,Z\) gives
\[
\Delta\ge \mu+A(W-w)^2+G(V-v_*)^2
\]
with
\[
\begin{aligned}
H_0&=\lambda/a_0-2h, & I_0&=h-2m, &
R&=(I_0h^2+2hm^2+H_0m^2)/(H_0I_0-m^2),\\
A&=k_0^2+\lambda+mg_1, &
G&=j+\lambda+hg_3, &
w&=\alpha k_0/A,\qquad v_*=\alpha/G,\\
\mu&=j-\lambda-Aw^2-Gv_*^2-R.
\end{aligned}
\]
The replay checks that the quadratic forms are positive definite. For \(q_-=89/100\) and \(q_+=4529/5000\), \(q_-w<v_*<q_+w\). On \(V\le q_-W\) or \(V\ge q_+W\), weighted Cauchy–Schwarz bounds the sum of squares below by \((qw-v_*)^2/(q^2/A+1/G)\) for the corresponding \(q\). Adding \(\mu\) gives strictly positive bounds, above \(3/10^6\) and \(4/10^7\), respectively. Thus \(\Delta\le0\) forces \(q_-<V/W<q_+\).

## Back through the three rows

Each side step multiplies \(v/u\) by \((1+\sigma e d/v)/k\), and row 3 multiplies it by \(c\). With \(\xi_0=d_0/v_0\) and \(\xi_2=d_2/v_2\) before the entry and final row respectively, the slope just bounded is
\[
V/W=\rho_0\,\frac{ck_0}{k^2}(1+e\xi_0)(1-e\xi_2).
\]
Here \(0<\xi_2\le TD\), from the signed condition and the row 3 update \((d'/v')=t(d/v)\). The expression \(ck_0/k^2=k_0(1+c)^2/(4c)\) decreases over the comparison interval and at \(C\) equals \((1+C)/2\). The cap \(|\xi_0|\le D\) gives the general bounds by rational comparison.

If the preceding row was the entry side, its output obeys \(\xi_0=JK/V\ge e_0(e_0-D)/(1-e_0D)\). In that side step \(J\ge e\) and \(K/V=(\xi+e)/(1+e\xi)\), which increases in both \(e\) and \(\xi\) on the allowed range. If the preceding row was 3, then \(\xi_0\ge-TD\). These improve the lower bound for the slope multiplier. The replay checks the resulting upper ratios \(624/625\) and \(4997/5000\).

The bound applies to every threshold-reaching history in this retention window and both suffixes. It covers finite histories and limits with positive coordinates. For a positive finite-depth or joint limiting trajectory with the inherited suffix and signed bounds, the same non-strict projection caps hold by continuity. The positive gaps in the comparisons also exclude any limiting threshold score with final slope outside the displayed open interval.

Four positive reachable period-26 witnesses satisfy these strict bounds
with their respective opposite-side and same-side predecessors.
[Period-26 inlet comparisons](ch39-folded-pell-period26.md#strict-finite-and-inlet-comparisons)

## A finite word tightens the lower endpoint

The chronological row word
\[
\texttt{1331111113221322132322222222222221333333331231}
\]
has 46 beats. Its first twenty rows were taken from a native entry used in the period search. The last twenty-six rows form one of the tested return words. The finite certificate uses this fixed sequence and its addressed lift from the original seed. Over the whole closed strength interval \([0.1870864,0.187087]\), its positively signed Bell score obeys
\[
2.800004596764\le S\le2.800005318240.
\]
In particular, the finite word gives strict excess at \(0.187087\). Continuity in the common strength and the landed uniform ceiling give
\[
0.187087<\eta_{\mathrm{sup}}\le0.1871196 .
\]
The width is less than \(0.0000326\).

The executable tracks \(R=v/u\), \(W_2=u^2+v^2\), \(t\), and \(d/v\) from \((3/4,1,0,0)\). It rounds each bounding endpoint outward on the grid with denominator \(10^{24}\). Each step uses the same closed retention interval \(1-\eta\). It bounds the updated radial square by monotonicity of \(4z/(1+z)^2\) for \(z=U^2+V^2\in[0,1]\), and the squared score by the extrema of \((1+R)^2/(1+R^2)\) on the final interval. The final lower bound for the squared score exceeds \(196/25\). The executable also replays the original coordinates at the two endpoints and midpoint.

The finite language ends in state 4. Using the existing 64 exact gate matrices, the replay constructs an addressed lift and verifies the retained laboratory row at each beat. Its final frame pulls the fixed Bell observable back to \(+B\). The lift applies at every tested strength because the chosen frames depend only on the addresses. [Native terminal language](ch39-folded-pell-native-language.md)

## Reproduce

From the experiments repository root, run both standard-library checks.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-threshold-inlet.py
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-finite-threshold-witness.py
~~~

The inlet replay checks the stated rational comparisons. The finite replay emits both the addressed witness and its exact score enclosure. The inequalities for gate histories follow from the proof above. The relevant reachable-set and row-language inputs were established in the earlier experiments. [Periodic attainment](ch39-folded-pell-periodic-attainment.md) · [Native terminal language](ch39-folded-pell-native-language.md)
