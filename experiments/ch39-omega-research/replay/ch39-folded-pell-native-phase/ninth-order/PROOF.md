# Ninth-order minimum in the pinned Pell laboratory

For either the signed or the absolute loss, the infimum over all finite native words, including the empty word, satisfies
\[
\inf_w D(w,\eta)
 =P_8(\eta)+\frac{19062249}{33554432}\eta^9+O(\eta^{10}),
 \qquad \eta\downarrow0,
\]
where
\[
P_8(\eta)=\frac7{32}\eta^2+\frac{19}{64}\eta^3+
\frac{621}{2048}\eta^4+\frac{2269}{8192}\eta^5+
\frac{15985}{65536}\eta^6+\frac{8147}{32768}\eta^7+
\frac{1436639}{4194304}\eta^8.
\]
The lower estimate holds at every depth. The matching finite words have length \(O(\eta^{-1})\) and positive reader. The constants are uniform in the fractional phase. Positivity of the ninth coefficient gives \(D(w,\eta)>P_8(\eta)\) for every finite native word at every sufficiently small positive \(\eta\). The exact eighth-order budget therefore fails at all depths in that interval.

The model uses the fixed seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), the 64 native gates at pinned source commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, and the fixed reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\). Every step uses the same \(c=1-\eta\) after gate conjugation in the laboratory basis, followed by squaring and trace normalization. Write \(D=1-S/(2\sqrt2)\) or \(1-|S|/(2\sqrt2)\), respectively, where \(S=\operatorname{tr}(B\rho)\). On a winning reader, both relevant loss evaluations are \(1-rF(y)\), with \(y=\log(v/u)\), \(r=1-q-2b\) and \(F(y)=\cosh(y/2)/\sqrt{\cosh y}\). For signed loss the winning reader is \(+B\) in the pullback. For absolute loss it can be either sign. [Pinned model](../phase-envelope/model.json) · [Eighth-order lower argument](../eighth-order/PROOF.md#exact-coefficients-and-the-moving-phase)

## Comparison through degree nine

In the R588 lower audit's window \(D\le P_7+\eta^8\), with \(P_7=P_8-(1436639/4194304)\eta^8\), the reader wins and
\[
y=z_0\eta^3+\lambda\eta^4,\qquad z_0=\frac3{16},\qquad |\lambda|\le C_0 .
\]
The suffix of length six belongs to \(\{001021,101021,010120,110120\}\). The seed angle is \(-\log(4/3)\), and the per-row increment has magnitude at most \(-\log(1-\eta)\), so the window requires at least eight rows for small \(\eta\). Backtracking places all recent inlet angles at \(O(\eta)\). The pullback invariant puts \(m=(b,q,t)=O(\eta^2)\) uniformly over arbitrary prefixes. These estimates come from the lower audit and hold for both losses. [Eighth-order lower argument](../eighth-order/PROOF.md#exact-coefficients-and-the-moving-phase)

For the actual last eight rows \(\sigma\), evolve a pure inlet with the same exact terminal angle. The implicit function theorem supplies that inlet near zero angle because the pure angle map at \(\eta=0\) is the identity. The reference trajectories obey the same bounds over their eight steps. The mass map derivatives in \((m,y)\) are \(O(\eta)\) and \(O(\eta^2)\). The angle increment derivatives in \((m,y)\) are \(O(\eta)\) and \(O(\eta^3)\). The minor pinched coordinates are \(O(\eta)\) and then squared with a normalizer bounded away from zero. The side angle correction is \(\log(1+s\eta t/(2av))\), with \(a=1-\eta/2\), on a box with \(v\) bounded below. The center angle increment is constant in the state. These bounds apply on one box containing the segments between both trajectories. [Eighth-order lower argument](../eighth-order/PROOF.md#exact-coefficients-and-the-moving-phase)

Let \(M_i,Y_i\) be the largest mass and angle differences at or after step \(i\). Backward summation from equal terminal angles gives \(Y_i\le C\eta M_i+C\eta^3Y_i\). Forward summation gives \(M_i\le\|\delta m_i\|+C\eta M_i+C\eta^2Y_i\). The fixed length eight is absorbed in \(C\). Absorption now gives \(M_i=O(\|\delta m_i\|)\) and \(Y_i=O(\eta\|\delta m_i\|)\). The one-row mass bound contracts \(\delta m_i\) by \(O(\eta)\), so the initial \(O(\eta^2)\) discrepancy becomes \(O(\eta^{10})\) at the endpoint. Equal terminal angles give \(\delta D=F(y)(\delta q+2\delta b)\) and the same error order in the loss. At seven rows the corresponding bound is \(O(\eta^9)\), and the archived exact arithmetic exhibits different degree-nine coefficients when the eighth-last row is varied. [R590 lower exact output](reviews/lower-exact.stdout.json)

## Exact coefficients and the moving phase

For all 36 eight-row extensions, the two exact recurrences give
\[
D_{\sigma,\mathrm{ref}}
 =P_7+A_\sigma\eta^8+\frac{(\lambda-\beta)^2}{8}\eta^8
  +(B_\sigma+\alpha\lambda)\eta^9+O(\eta^{10}),
\qquad \beta=\frac{15}{64},\quad \alpha=-\frac{301}{8192}.
\]
Here \(A_\sigma\) takes the four audited eighth-order values with denominator \(4194304\) and numerators \(1436639,1436831,1441759,1441951\). The checker matches \(v/u=\exp(z_0\eta^3+\lambda\eta^4)\) modulo \(\eta^{10}\) in projective coordinates and independently in homogeneous square coordinates. Matching by recursion on the coefficients is valid because the terminal ratio equals the input ratio at \(\eta=0\). The analytic reference and Taylor's theorem give the \(O(\eta^{10})\) bound uniformly for bounded \(\lambda\) and the finite set of suffixes. The eighth-order slope contributes to degree nine because the phase moves by \(\beta\eta^4\). [Exact checker](check_exact.py) · [Exact replay output](exact.stdout.json)

Completing the square in \(\lambda\) gives the actual loss in the window as
\[
D=P_7+A_\sigma\eta^8+(B_\sigma+\alpha\beta)\eta^9
  +\frac{\eta^8}{8}\bigl(\lambda-\beta+4\alpha\eta\bigr)^2+O(\eta^{10}).
\]
For the pure reference, the phase Hessian of the loss after subtracting \(P_7\) and dividing by \(\eta^8\) is \(1/4\) at \(\eta=0\). The stationarity equation gives \(\lambda=\beta-4\alpha\eta+O(\eta^2)\). The resulting change in phase center is \(+(301/2048)\eta^5\) in \(y\). For the twelve eighth-order minimizers, the degree-nine coefficients \(B_\sigma+\alpha\beta\) are grouped below.

| Last seven rows | Eighth-last row | Numerator over \(33554432\) |
| --- | --- | ---: |
| `0101021` or `1010120` | Side | 19062249 |
| `0101021` or `1010120` | Center | 19062633 |
| `1101021` or `0010120` | Side | 19076585 |
| `1101021` or `0010120` | Center | 19076969 |

Dropping the nonnegative square gives the asserted lower bound for these suffixes. For any remaining suffix, the positive eighth-order gap dominates the bounded ninth-order term and remainder for small \(\eta\). Outside the localization window the gap between \(P_7+\eta^8\) and \(P_8\) is a positive multiple of \(\eta^8\), giving the same bound. Since \(19062249/33554432>0\), one can shrink the interval to obtain the uniform strict margin \(D-P_8\ge (19062249/67108864)\eta^9\).

## Finite words and fractional phases

The existing R588 construction applies for every sufficiently small real \(\eta>0\), with the same count selection and coarse, medium and fine substitutions. Its nine-address tail is \((60,12,10,8,11,19,16,55,19)\). All preceding blocks reset the prefix to identity. The tail rows are `000101021`, their last eight are `00101021`, and its terminal product preserves \(+B\). That suffix has the minimum ninth-order coefficient. The R588 phase comparison gives \(y=z_0\eta^3+\beta\eta^4+O(\eta^5)\) uniformly across integer count switches and phase resets. Thus \(\lambda-\beta=O(\eta)\), and the displayed square costs \(O(\eta^{10})\). The matched reference supplies the upper estimate with that same error for both loss conventions. The phase residual can affect the degree-ten term while the ninth coefficient holds uniformly. [Uniform native witness](../eighth-order/PROOF.md#uniform-native-witness) · [R590 upper exact output](reviews/upper-exact.stdout.json)

## Scope and replay

The result uses the R588 uniform localization, the audited pullback invariant and the R588 uniform phase-bracketing construction under the pinned model. The existing positive-reader word supplies reachability of a minimizing last-eight string at every sufficiently small retention defect. An explicit certified retention cutoff, the exact ninth-order budget, a tenth-order coefficient, shortest passing lengths for budgets admitting witnesses, attainment of the infimum at fixed retention and the global crossing remain open here. A tenth-order argument needs control of the earlier prefix, for example through a nine-row matched comparison, and of the attainable degree-five phase residual on competing suffixes. The eight-row matched error and the fine-substitution mesh both allow contributions of order ten.

The two R590 reviews independently approved the lower comparison and the phase-uniform finite upper construction. [Lower receipt](reviews/lower.json) · [Upper receipt](reviews/upper.json) · [Replay](README.md)
