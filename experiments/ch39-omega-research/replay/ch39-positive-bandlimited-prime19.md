# A strictly positive Schwartz probe for the shell's prime-19 return

Fix the dimensionless clock \(t\), the shell return \(P(t)=(145+17\cos(t\log19))/162\), and the center \(c=1024\) and angular bandwidth \(1/32\) of the earlier sinc-fourth-power window. Define
\[
 a=1/128,\qquad a_j=a2^{-j},\qquad
 F(t)=\prod_{j=0}^\infty \operatorname{sinc}(a_jt),\qquad
 U(t)=F(t-c)^2+F(t+c)^2,\qquad
 w(t)=\frac{U(t)}{2\int_{\mathbb R}F(s)^2\,ds}.
\]
Here \(\operatorname{sinc}(v)=\sin(v)/v\) with value \(1\) at \(v=0\). The integral fixes the continuous normalization \(\int w=1\). The actual-zero law has its own normalization by a discrete sum. The factors and shifts above were specified algebraically from the previously prescribed center and bandwidth, before evaluating the new return. [Pinned return and window][window]

## Bandwidth, regularity and the pointwise lower bound

The product converges locally uniformly on \(\mathbb C\) because \(\operatorname{sinc}(a_jz)-1=O(a_j^2)\) on each compact set. It is even and real on \(\mathbb R\). It is also the characteristic function of the sum of independent uniform variables on \([-a_j,a_j]\). The random series converges absolutely with support in \([-2a,2a]\), and bounded convergence gives its characteristic function. The squared product has Fourier support in \([-4a,4a]\) by convolution, and shifts in \(t\) preserve this support. To see the rapid decay on a fixed strip, use any first \(m\) factors with \(\lvert\operatorname{sinc}(a_jz)\rvert\le e^{a_j|\operatorname{Im}z|}/(a_j|\operatorname{Re}z|)\) away from \(\operatorname{Re}z=0\), and bound the rest by \(e^{a_j|\operatorname{Im}z|}\) using their uniform-integral representations. This gives \(O_m((1+|\operatorname{Re}z|)^{-m})\) for every \(m\). Cauchy's derivative estimates on a wider strip give the same rapid decay for every derivative on the real line. In particular, \(w\) is Schwartz and its angular Fourier transform is smooth and compactly supported. Its normalizing integral is finite and positive since \(F(0)=1\).

Let \(d=\operatorname{dist}(2ac,\pi\mathbb Z)=16-5\pi\), so \(0.29<d<0.30\). For each real \(t\), one shift \(s\in\{-c,c\}\) satisfies \(\operatorname{dist}(a(t-s),\pi\mathbb Z)\ge d/2\). Otherwise the difference of the two arguments would have distance less than \(d\) from \(\pi\mathbb Z\). Write \(x=a(t-s)\), \(D=\max(1,a(|t|+c))\), and \(J=1+\lfloor\log_2 D\rfloor\). The distance inequality
\[
 \operatorname{dist}(2^{-j}x,\pi\mathbb Z)\ge 2^{-j}\operatorname{dist}(x,\pi\mathbb Z)
\]
holds because \(2^j\pi\mathbb Z\subseteq\pi\mathbb Z\). The sine lower bound \( |\sin y|\ge (2/\pi)\operatorname{dist}(y,\pi\mathbb Z)\) yields \(\lvert\operatorname{sinc}(2^{-j}x)\rvert\ge d/(\pi D)\) for \(0\le j<J\). For \(j\ge J\) the arguments have absolute value at most \(2^{-(j-J)}\). The real sinc bound \(\operatorname{sinc}(v)\ge1-v^2/6\), obtained by integrating \(\cos\) on \([0,1]\), and \(\prod(1-u_j)\ge1-\sum u_j\) for \(0\le u_j\le1\) give an omitted product at least \(1-\frac16\frac{1}{1-1/4}=7/9\). Consequently
\[
 U(t)\ \ge\ (7/9)^2\bigl(d/(\pi D)\bigr)^{2J}>0 .
\]
Thus \(\log w(t)\ge -O(1+\log^2(2+|t|))\). The bound holds at every height independently of the position of any zeta zero.

## The explicit-formula prime term

Use \(C_f(v)=\widehat f(v)/(2\pi)\) with \(\widehat f(v)=\int f(t)e^{-itv}\,dt\), and set \(\lambda=\log19,\ B=4a,\ h(t)=w(t)\cos(\lambda t)\). Then
\[
 C_w(0)=1/(2\pi),\qquad
 C_h(v)=\tfrac12\bigl[C_w(v-\lambda)+C_w(v+\lambda)\bigr],
 \qquad C_h(\pm\lambda)=1/(4\pi).
\]
The baseband misses every \(\pm\log n\) for \(n\ge2\). Each shifted band intersects the signed integer logarithms only at its center, since \(\log(19/18)\ge1/19>B\), \(\log(20/19)\ge1/20>B\), and \(\log2\ge1/2>B\). The prime sum in the unconditional Guinand–Weil formula therefore vanishes for \(w\) and is precisely \(-\log19/(2\pi\sqrt{19})\) for \(h\), including both signs. The strip estimates verify the test-function hypotheses. The formula sums \(f(\gamma+i(1/2-\beta))\) over zeros \(\beta+i\gamma\). Under RH it equals the corresponding two-sided real-ordinate sum. The real-ordinate definitions and bounds below count multiplicity and apply unconditionally. [Pinned convention and Guinand–Weil formula][window]

The other terms for \(h\) cannot reverse the sign on the complex-parameter side. Since \(C_h(0)=0\), the archimedean formula in the pinned source gives \(A_h=-2\int_{\lambda-B}^{\lambda+B} K(v)C_h(v)\,dv\) with \(K(v)=e^{-v/2}/(1-e^{-2v})\). On this band \(v>\log16\), hence \(K(v)<64/255<1/3\). Positivity and normalization give \(|C_w|\le1/(2\pi)\), so \(|A_h|<B/(3\pi)=1/(96\pi)\). Also \(F(t)\ge7/9\) for \(|t|\le128\) by the same geometric-series bound. This gives \(Z=2\int F^2>300\). At \(z=\pm i/2\) the first sinc factor in each translate has denominator of modulus at least \(ac=8\). The strip product bound gives \(|F(z\pm c)|\le e^{a}/8\). Together with \(\cosh(\lambda/2)<3\), this gives \(|h(i/2)+h(-i/2)|\le3e^{2a}/(16Z)<1/1200\). The magnitude \(\lambda/(2\pi\sqrt{19})>1/(5\pi)\) of the prime term exceeds the sum of these bounds.

## Actual-ordinate law and its \(b\)-moments

List the positive actual ordinates \(\gamma_n\) with multiplicity. Set \(p_n=w(\gamma_n)/\sum_k w(\gamma_k)\). The count \(N(T)=O(T\log T)\) and Schwartz bounds imply \(0<\sum_k w(\gamma_k)<\infty\), for example by a dyadic decomposition. With the pinned cubic response, matching inputs and bare Regge convention, the observable is
\[
 b(\gamma)
 =\frac{2\pi}{(3\sqrt5/2)M_P^2}
 \left(\frac{v}{g_{\mathrm{low}}}\right)^2
 \left(\gamma^2+30+\tfrac14+\tfrac{2}{15}\right),
 \quad
 u(\gamma)=1-\frac{1}{2(\gamma^2+1/4)},\quad
 \frac{v}{g_{\mathrm{low}}}\ \propto\ E_{\mathrm{cub}}(u(\gamma))^{260/7}.
\]
The positive proportionality constant is fixed by those inputs. The pinned response satisfies \(4.60\times10^{-5}<E_{\mathrm{cub}}(u)<4.61\times10^{-5}\) on \(0\le u\le1\), so \(b(\gamma)\) is bounded above and below by positive multiples of \(1+\gamma^2\) on the positive ordinates. For each integer \(k\ge0\), the same count argument with a sufficiently large Schwartz exponent proves \(\sum_n p_n b(\gamma_n)^k<\infty\). [Pinned ordinate convention and cubic bounds][regge]

For every \(s>0\), the summands \(p_n e^{s b(\gamma_n)}\) tend to infinity as \(\gamma_n\to\infty\). The pointwise bound on \(w\) gives this by comparing \(s b(\gamma_n)\gtrsim s\gamma_n^2\) with \(\log^2(2+\gamma_n)\). For \(s\le0\) the moment-generating sum is finite. The characteristic function of \(b\) is \(C^\infty\) on the real axis by differentiation under the sum. The Taylor series of the moment-generating function at zero has radius zero, even if interpreted through derivatives from the left. Indeed its coefficients are \(\mathbb E[b^k]/k!\), and Tonelli gives the divergent sum \(\mathbb E[e^{s b}]\) for any \(s>0\). The characteristic-function Taylor series has the same coefficient magnitudes. For a finite actual-zero cutoff the moment-generating function is entire. These statements concern the law of \(b\), whereas \(w\) itself is entire.

The Fourier uncertainty obstruction used here is the analytic-strip form of Fourier uniqueness. If a nonzero integrable band-limited \(f\) obeyed \(\int |f(t)|e^{\eta |t|}\,dt<\infty\) for any \(\eta>0\), its Fourier transform would be analytic on \(|\operatorname{Im}v|<\eta\). Vanishing on a real interval outside its compact support would force the transform to vanish identically by the identity theorem. That obstruction concerns continuous tails. The explicit lower bound on \(U\) supplies the separate conclusion on the sampled tails. Only the zero-count upper bound and the unboundedness of the ordinates are needed here. For comparison, the original shifted sinc-fourth-power window has a two-sided polynomial bound \(W(t)\asymp(1+|t|)^{-4}\) at large \(|t|\). For the lower bound choose the same shift with distance at least \(d/2\) from a sinc zero. Under that window the first \(b\)-moment converges, and at \(k\ge2\) the terms of the \(k\)-th moment sum fail to tend to zero. The pair comparison below is a finite comparison of two specified sequences. It supplies no sampling-density, equidistribution or reconstruction assertion.

## Finite replay and all-height return bound

The pinned height table consists of ordered dyadic boxes for pairs \((\gamma_n,g_n)\), where \(g_n\) is the smooth theta midpoint defined there. Each entry \(k\) encodes \([k,k+1]2^{-48}\). The smooth statistic uses the same ordinal prefix as the corresponding actual statistic. With the 32 retained factors in the replay, \(|a(t\pm c)|<73\) on both columns of the table. The remaining arguments lie in \((-1,1)\). The omitted product lies between \(1-\epsilon\) and 1, where \(\epsilon=2\cdot73^2/(9\cdot4^{32})\) bounds the sum of \((a_j(t\pm c))^2/6\) over \(j\ge32\). The replay applies this as a squared multiplicative interval for each translate. The fixed-table origin verifier regenerates the critical-line boxes with total zeta counts and verifies the smooth theta bounds. [Pinned paired heights and origin verifier][heights]

| Prefix by actual height | Rows | Actual return | Paired smooth return |
| --- | ---: | --- | --- |
| 2048 | 1561 | \([0.881122869636,0.881122869637]\) | \([0.895061612094,0.895061612095]\) |
| 8192 | 8049 | \([0.881122953858,0.881122953859]\) | \([0.895061625097,0.895061625098]\) |

The return is \((145+17\sum U(t)\cos(\lambda t)/\sum U(t))/162\). For each dyadic annulus \(2^j T<\gamma\le2^{j+1}T\) above \(T=8192\), both \(|a(\gamma\pm c)|\ge56\cdot2^j\). Retaining the first six factors and using \(|\operatorname{sinc}(x)|\le1\) on the remaining real factors gives
\[
 U(\gamma)\le 2L\,2^{-12j},\qquad L=(2^{15}/56^6)^2 .
\]
The pinned bound on \(N(t)\) implies \(N(t)\le t\log t\) for \(t\ge8192\), using \(1/(2\pi)<1/6\) and \(R_0(t)=(2/5)\log t+10\). Since \(\log(2^{j+1}T)<14+j\), the total omitted positive-ordinate mass is bounded by \(4TL\sum_{j\ge0}(14+j)2^{-11j}<60TL=7680/13841287201\). The same mass bounds the absolute omitted real harmonic. Adding both tail intervals gives the unconditional all-actual-positive-ordinate return enclosure \([0.881122953636,0.881122954109]\). [Pinned count bound][window]

The verified finite prefix also links the complex explicit formula to the real-ordinate readout without RH. For a complex zero parameter above the cutoff, the same argument on the first six factors bounds the modulus of the translated square sum by \(2e^{2a}L\,2^{-12j}\), using \(|\operatorname{Im}z|\le1/2\) in all factors. Multiplication by the cosine costs at most \(\cosh(\lambda/2)<3\). Thus the two-sided complex-parameter sum of \(h\) differs from the two-sided real-ordinate sum by less than \(2(1+3e^{2a})\cdot(60TL)/Z<2.8\times10^{-8}\). The analogous bound for \(w\) is \(2(1+e^{2a})\cdot(60TL)/Z<1.2\times10^{-8}\).

Use Python 3.12.13, python-flint 0.9.0 and FLINT 3.6.0. Supply the pinned height file, whose SHA-256 is checked by the replay. The replay and stored interval endpoints validate the computed prefix and tail-bound substitution. The written arguments establish the pointwise lower bound, moment and Fourier properties. [Height file][table] · [Replay](replay.py) · [Certificate](certificate.json)

~~~sh
python3 -B replay.py /path/to/heights.u64be | diff - certificate.json
~~~

## Choice of probe and scope in Chapter 39

The neutral shell spectrum fixes the carrier \(\lambda\) in this site protocol, and integer-logarithm separation permits a range of bandwidths. The values \(c=1024,\ B=1/32\) are inherited probe inputs. Even at the same bandwidth, an open interval of centers about 1024 satisfies \(2ac\notin\pi\mathbb Z\) and gives the same mathematical properties. The normalized Fourier transform has the factor \(\cos(cv)\) multiplying a function nonzero near zero, so different positive centers in that interval give different probes. The shell and the stated constraints therefore do not single out this weight or supply a sampling law. Its explicit choices avoid a fit to the finite return data. A microscopic derivation would require a rule selecting the preparation, clock map and measure, with independent grounds for coupling the measure to the physical action.

1. **Q1.** The neutral return isolates the shell ratio \(19\). Charged thresholds, higher-loop running, Higgs mass and electroweak normalization still need their matching operators and derivation from the common action.
2. **Q2.** The scalar probe supplies a distribution on clock heights. A four-dimensional chiral operator, a non-doubling argument and a topological or spectral mechanism for exactly three families remain open.
3. **Q3.** The neutral return and the \(b\) law supply no charged matrix elements. The common action still has to determine the Yukawa matrices, CKM and PMNS mixing, the neutrino mechanism and the all-orders baryon-violation rule.
4. **Q4.** The prescribed probe makes all polynomial moments of the already specified bare coefficient finite. It fails to give a convergent positive-source expansion in \(b\). This averaging across heights differs from the pinned fixed-height cutoff-law setup. Using it in gravity would require deriving a common height law in the action, justifying averaging of the relevant coefficients, obtaining the Lorentzian massless helicity-two continuum limit and Newton normalization, and deriving the positive vacuum scale without inputting the horizon. [Original four problems][questions]

[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md
[heights]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/README.md
[table]: https://github.com/the-omega-institute/trureturing-experiments/blob/9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb/experiments/ch39-omega-research/standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
