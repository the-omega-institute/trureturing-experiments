# Finite-tube normal form of the four-standing cubic-scale Hamiltonian

At the actual four-standing radiation threshold, the three transverse Williamson frequencies have no integer resonance of length at most eight. On a fixed compact longitudinal tube away from the zero-position line, this permits a unitary normal form through order \(h\) for the full cubic-scale generator. Its divided residual is \(O(h^{1/3})\), uniformly for bounded normalized transverse occupation.

Let \(c\) be the first critical reading in the analytic drift clock, \(h>0\) the source distance, and \(\lambda=h^{1/3}\). Use the fixed critical canonical chart and the cubic scaling \(X=h^{2/3}x,\ P=h^{1/3}\eta,\ Q=h^{1/3}U,\ \tau=(t-c+h)/h\). The longitudinal Weyl parameter is \(\lambda^3\), and the transverse one is \(\lambda^2\). Let \(H\) denote the full symbol of \(h^2 A(t)\). The previously established cubic-scale row is \(C X^3-aX^2P^2-X^2 B(Q)\), with \(a>0\), \(C\ne0\) and \(B>0\) a definite quadratic in the six transverse letters. The Weyl normalization and sign of \(C\) are inherited from the actual four-standing chart. [Exact first critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md) · [Frozen physical ray charts](https://github.com/the-omega-institute/trureturing-experiments/blob/261357fecc0f0ea40964c1a1ce4d937da0450607/experiments/quantum-geometry/radiation-four-standing-frozen-channels/README.md)

## Exact transverse gaps

In the exact rational root chart write \(X_{\rm phys}=s^4,\ A_j=a_j/s\) and let \(r=(1,r_2,\ldots,r_8)\) be the certified first ray in the eight scaled amplitudes. The amplitude pairs have one common positive Poisson factor at the frozen reading. Indeed the physical amplitude changes are separate equal-factor symplectic maps, and \(a_j=sA_j\) gives the same extra positive factor on every pair. Therefore the transverse frequency ratios can be found with the usual unit Poisson form in these scaled pairs. Let \(\omega(v,w)=v^{\mathsf T}\mathbb J w\) for its canonical skew form and let \(f=e_{W_1}\), so \(\omega(r,f)=1\). Lift each of the six other coordinate vectors \(u\) into the symplectic complement by \(u+\omega(u,r)f\). Its pairings with \(r\) and \(f\) vanish, and these six lifted vectors have their usual canonical pairings. The positive sign critical Hessian annihilates \(r\). As a result its restriction to this complement represents the transverse quadratic form on the symplectic quotient of \(r^{\perp_\omega}\) by the line through \(r\). This agrees up to a common positive factor and symplectic congruence with the transverse form \(B\) of either fixed critical chart. The second line is the exact symmetry image.

Compute the \(6\) by \(6\) symmetric matrix \(B_*\) of half this Hessian on the lifted basis, using the exact rational critical root box. Interval \(LDL^{\mathsf T}\) elimination verifies definiteness. Let \(M=\mathbb J B_*\) in the six-dimensional complement. The positive eigenvalues of \(-M^2\), each counted twice, are the squares of the three frequencies up to common normalization. Put \(p_k=\operatorname{tr}((-M^2)^k)/2\) for \(1\le k\le3\). Their monic characteristic cubic has coefficients
\[
 u^3-p_1u^2+\frac{p_1^2-p_2}{2}u
                  -\frac{p_1^3-3p_1p_2+2p_3}{6}.
\]
With rational interval coefficients, the signs at the squared endpoints of the following three disjoint brackets are opposite in each bracket:
\[
\begin{array}{c|cc}
 &\text{lower}&\text{upper}\\ \hline
 \omega_1&0.1006565543824076887&0.1006565543824076888\\
 \omega_2&0.2256256295050611598&0.2256256295050611600\\
 \omega_3&0.3200623918590992441&0.3200623918590992443
\end{array}
\]
There are exactly three roots, so this certifies the enclosures. Interval arithmetic on all 832 signed integer triples \(k\) with \(0<|k|_1\le8\) proves \(|k\cdot\omega|>0.00621\) in this common normalization. The exact Grams and stationarity certification are inputs to this computation, so it does not substitute an approximate physical ray.

## Mixed Weyl expansion on a finite tube

On every fixed compact longitudinal tube with \(|X|\) bounded below, the exact coefficient expansion is
\[
 H=p_0-X^2 B(Q)+\lambda P_1+\lambda^2 P_2+\lambda^3 P_3+O(\lambda^4),
 \qquad p_0=CX^3-aX^2P^2 .
\]
All estimates in this section include fixed longitudinal and \(\tau\) derivatives. The transverse degrees of \(P_1,P_2,P_3\) are bounded by \(3,4,3\), respectively. To verify this, a physical term \(x^i\eta^j U^k\) of total degree \(d=i+j+k\) contributes \(\lambda^{6-d-i}\) before its physical coefficient. Each extra factor \(h\) from time Taylor expansion gives \(\lambda^3\). At degree four the \(x^4\) coefficient vanishes at criticality and first contributes at order \(\lambda\). The \(x^3\)-linear normal coefficient vanishes and starts at order \(\lambda^2\). The \(x^2\) critical normal quadratic gives the leading row and its time variation contributes to \(P_3\). The single-\(x\) and purely normal quartics occur at \(\lambda,\lambda^2\). At degree three the pure cubic is leading, its first time variation has order \(\lambda^3\), and its other position degrees \(2,1,0\) give orders \(\lambda,\lambda^2,\lambda^3\). At degree two the position degrees \(2,1\) give orders \(\lambda^2,\lambda^3\). The remaining degrees are at least order \(\lambda^4\). This includes the actual shifted Weyl free, quadratic and constant rows.

Use a fixed transverse metaplectic Williamson normalization. On a transverse oscillator window with total occupation \(|n|\le M\lambda^{-2}\), every fixed polynomial in the normalized letters \(Q=\lambda U\) and its fixed derivatives has uniform norm on that window enlarged by its finite band width. Weyl calculus in the transverse letters is exactly finite. In each fixed compact longitudinal set, choose smooth position and momentum guards retaining the whole tube. The longitudinal Weyl product is the standard bounded-derivative product at parameter \(\lambda^3\), uniformly in finite matrix size, since the operator-norm seminorms of the matrix symbols are uniformly bounded. For example the localized Weyl kernel is bounded in matrix operator norm by two momentum integrations by parts, giving uniformly integrable row and column majorants. The usual finite product expansion then has the same operator-norm estimates in each matrix size.

At the three successive orders conjugate by
\[
       \exp(i\lambda^{-1}G_1^w),\qquad
       \exp(iG_2^w),\qquad
       \exp(i\lambda G_3^w).
\]
For the first equation choose \(G_1\) real with vanishing transverse torus average and solve
\[
                   P_1+\{G_1,-X^2 B\}_Q=\langle P_1\rangle.
\]
Here the bracket uses the unit transverse symplectic structure on the symbol. In complex Williamson letters, every off-diagonal monomial is divided by its nonzero transverse rotation frequency, and by \(X^2\). Its frequency has the form \(2 k\cdot\omega\) times a common positive factor if the normalized quadratic is written as \(\sum\omega_j(Q_j^2+P_j^2)\). These denominators are bounded away from zero on the guard by the exact interval gaps. The torus average contains the equal occupation shift only. The real solution follows by matching complex conjugate coefficients. Off the tube extend the generators by nested smooth longitudinal guards that equal one on larger neighborhoods of the retained support.

Each commutator of the first generator carries \(\lambda^{-1}\). Its transverse leading bracket gives a gain \(\lambda\); its first longitudinal bracket gains \(\lambda^2\). Only finitely many of these commutators contribute through order \(\lambda^3\). The first transverse Moyal correction uses three transverse contractions and has factor \(\lambda^5\), so contributes beyond the retained order. The same bookkeeping applies to the second unitary with gains \(\lambda^2,\lambda^3\), and to the third with gains \(\lambda^3,\lambda^4\). Include the time connections \(-ih\,J^*\partial_\tau J\) in the exact unitary conjugation. For the first exponential this connection starts at \(\lambda^2\partial_\tau G_1^w\), and its first commutator correction has order \(\lambda^3\). The second exponential connection starts at \(\lambda^3\partial_\tau G_2^w\). The third starts beyond the retained order. The ordinary signs here use \(e^{-iG^w}He^{iG^w}=H+i[H,G^w]+\cdots\) and the same formula for the mixed Weyl parameters.

Choose the second real homological solution by dividing the off-diagonal part of the full order-\(\lambda^2\) row by the transverse frequencies as above, and do the same for the full order-\(\lambda^3\) row. The degree bounds needed for the divisions are respectively \(3,5,7\). At order two the largest bound comes from the longitudinal bracket of \(G_1\) with \(X^2 B\). At order three the largest possible bound comes from the longitudinal bracket of \(G_2\) with \(X^2 B\), which has transverse degree at most seven. Nested transverse brackets reduce combined transverse degree by two, and each longitudinal bracket has the higher power of \(\lambda\) indicated above. The time connections fit the same degree bounds, since the only nested correction in them comes from the transverse commutator of \(G_1\) with its first derivative. This accounts for all coefficient rows, including mixed longitudinal Weyl products. In particular the certified integer gaps suffice without a global frequency separation assumption. Write \(J_h\) for the product of the three unitaries and \(E_h\) for the resulting diagonal transverse comparison symbol.

For clarity the first exponential has a large generator norm on the growing action window. The following localization argument gives the needed uniform estimates. Choose a finite chain of transverse occupation windows with fixed positive margins in \(\lambda^2|n|\), and compress all generators to the largest window. A banded generator whose amplitude on that window is \(O(\lambda^{-1})\) has exponential matrix tail at index distance at least \(d\lambda^{-2}\) bounded by
\[
                 \sum_{m\ge c\lambda^{-2}}\frac{(C/\lambda)^m}{m!}.
\]
In fact each multiplication reaches only a fixed finite number of neighboring levels, so shorter powers give zero there. For \(\lambda\) small this series is smaller than every fixed power of \(\lambda\), since the initial index \(c\lambda^{-2}\) is large compared with \(C/\lambda\). The same bound with fixed auxiliary powers holds after time derivatives, any fixed number of longitudinal differentiated coefficients, and after multiplying by fixed oscillator weights. Differentiating an exponential inserts differentiated banded generators inside its parameter integral, which costs finitely many powers but does not remove the need for arbitrarily many band steps. This allows all finite Weyl commutator expansions to use the interior polynomial expressions with errors smaller than any fixed power, despite the compression. Using the finite transverse windows makes every generator self-adjoint as a bounded matrix Weyl operator, without choosing a self-adjoint extension of an auxiliary cubic.

For the longitudinal cutoff bounds, use nested guards with fixed compact plateau margins. A direct operator argument tracks the first conjugating unitary across these margins. Its commutator with a smooth scalar longitudinal cutoff has norm \(O(\lambda^2)\) over its unit exponentiation time, from the \(\lambda^3\) parameter and the largest \(\lambda^{-1}\) generator. With a second cutoff around the transition, each retained term of this commutator is localized there by finite Weyl products. The error from the separated products is arbitrary-order. Differentiate the squared exterior cutoff norm along this auxiliary unitary, insert the larger exterior guard on both sides of the commutator, and integrate over its bounded exponentiation interval. Each nested layer gains \(O(\lambda^2)\) in the squared norm, as in finite-time longitudinal cutoff propagation. Using sufficiently many layers gives arbitrary-order leakage over any fixed margin. Fixed graph weights are included by taking further layers and estimates for commutators with the corresponding oscillator powers. The remaining two exponentials have the same proof with smaller commutator norms. This argument also covers the differentiated time connections. Thus the finite commutator integrals that give the retained terms may be applied on these guarded interior subspaces. Each further commutator yields the stated positive power on the interior normalized symbols, and the effects of the compressed edges and separated longitudinal supports are arbitrary-order by the preceding bounds. Taking enough finite terms therefore bounds the remainder by \(O(\lambda^4)\).

In particular, for an interior fixed longitudinal cutoff and a transverse input projection \(\Lambda_h\) in the smaller action window, on the matched enlarged support,
\[
        (H^w J_h-J_h E_h^w-ih\,\partial_\tau J_h)\Lambda_h
                                                   =O(h^{4/3}).
\]
After division by \(h\) this is \(O(h^{1/3})\). The diagonal symbol includes all its retained scalar torus averages and has leading row \(p_0-X^2 B^w\) at these normalized actions. Compact scalar transport on any fixed regular tube in \(X\ne0\) thus proceeds separately in the transverse index, with uniform fixed-action error and the ordinary strict-time Duhamel estimate. This is a finite-tube result at fixed source scaling. For a logarithmically varying chart, control of arbitrarily late errors would also need a treatment of the linear piece of \(G_1\). A fixed physical compression based at an earlier scale does not supply that current-scale estimate on an infinite future interval.

## Replay

The standard-library script reconstructs the exact four-standing critical quartic, replays the root box, and checks the interval frequency polynomial and all 832 finite integer gap bounds. The normal form is the written mixed Weyl estimate, with no numerical propagation used for that conclusion.

```sh
python ch39-radiation-four-standing-cubic-normal-form.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-three-standing-critical-geometry/ch39-radiation-three-standing-critical-geometry.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json
```
