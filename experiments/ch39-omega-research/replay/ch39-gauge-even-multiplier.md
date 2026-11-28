# Which center-even mass multipliers can a three-way crossing resolve?

Take the fourteen cut-9 spectra with $\kappa=\bar M_P/724^2$, sixteen heavy scalars and the sharp gauge and Yukawa evolution in the [joint electroweak box](ch39-gauge-ew-box.md). Change the common positive multiplier $M$ of the center-even heavy masses, keeping the odd masses and low-energy inputs fixed. For spectrum $n$ let $h_n$ be the smallest unscaled center-even level. This minimum includes all neutral levels and the heavy levels from index four onwards at charges $2,4,6$. Let $L_n(e,s)$ be the calibrated log scale found with multiplier $32$.

The first center-even mass lies strictly above that crossing exactly when
$$
 M>M_n(e,s),\qquad M_n(e,s)=\frac{M_Z\exp L_n(e,s)}{\kappa h_n}.
$$
In this range both evolutions activate the same fields on the full path from $M_Z$ to the crossing. The beta functions, the scale, the fitted strong coupling and the common inverse coupling there are identical. At equality the first threshold is at the crossing, where the flow from below has the calibrated left limit.

The [scale sensitivities](ch39-gauge-joint-readout.md) give $\partial_s L_n>0$ and $\partial_e L_n<0$ throughout $127.90\le e\le127.96$, $0.23125\le s\le0.23133$. The masses depend only on the fixed spectrum. The threshold ratio therefore takes its minimum at $(127.96,0.23125)$ and maximum at $(127.90,0.23133)$. Evaluating the implicit crossing at both corners and enclosing $h_n$ from the actual levels gives $22.27<M_n(e,s)<22.52$ for every spectrum and input. The largest critical multiplier is attained uniquely by spectrum 58214 at the upper-scale corner. It lies strictly between $22.5106$ and $22.5143$. [Endpoint enclosures and comparison of all fourteen maxima](ch39-gauge-even-multiplier.py)

Thus $23$ is the smallest integer multiplier placing every first center-even threshold strictly above the calibrated crossing. With multiplier $22$, every spectrum reaches its first such threshold before its old crossing. Crossing data within the decoupled regime can constrain the odd spectrum and its scale, while offering no distinction among multipliers above the critical value. After a center-even threshold, the new active fields and any matching prescription must enter the flow to determine a crossing. A smooth mass-dependent prescription would also require the subthreshold corrections.
