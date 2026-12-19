# Six Bell measurement settings leave the ambient floor undetermined

The [weighted calibration](weighted-sector-floors.md) has unnormalized
accepted inputs $`X_+,X_-`$ on $`S,R,T,C`$. Their masses are
$`w=361/2600`$. Consider six settings
$`\{XX,YY,ZZ\}_{SR}\times\{X,Z\}_C`$, with identity on $`T`$.
They measure 48 outcome weights for each assigned preparation. Two positive
Pauli observables formed from the six settings attain the model's sharp
ambient floors. A measured witness score gives an upper bound on the
corresponding floor through the positive test for matrix order.

## Unmeasured source component

Write the source-qubit factor as

$$
G_C(t)=I+\frac{36}{125}X_C+tY_C+\frac{77}{125}Z_C.
$$

Its eigenvalues are $`1\pm\sqrt{(17/25)^2+t^2}`$. A common
trace-preserving replacement of $`C`$ by $`G_C(t)/2`$ after the source
bit has been recorded gives valid selected inputs throughout
$`t^2\le336/625`$. This family preserves the source-aggregated weights
of all six settings and both wrong-outcome weights at the model effect
$`E=P`$. Each measured source operator lies in the span of
$`I_C,X_C,Z_C`$.

The two sharp ambient floors are

$$
\frac{w}{4}
\left(1-\sqrt{(17/25)^2+t^2}\right)
\left(\frac{307}{320},\frac{313}{960}\right).
$$

At $`t=68/105`$ both inputs have full rank. The floors fall to
$`110827/54600000`$ and $`112993/163800000`$, and the squared
detector-error bound from the two wrong weights reaches one. At both
endpoints $`t^2=336/625`$ the floors are zero. In this family the extra
source moment $`\operatorname{Tr}(X_\pm Y_C)=wt`$ resolves the
unmeasured component.

## Unmeasured detector-input qubit

A common replacement of $`T`$ by $`(I+uZ_T)/2`$, with
$`0\le u\le1`$, preserves the complete $`S,R,C`$ statistics
even when resolved by source-filter branch. It scales both ambient
floors by $`1-u`$. At $`u=1`$ the two inputs have rank eight and
lie in the same $`T=0`$ subspace. Write $`\Pi_j`$ for its two
complementary $`T`$ projections. The effect
$`E'=P\Pi_0+(I-P)\Pi_1`$ and the model effect $`E=P`$ give
the same click probabilities on this entire delivered subspace.
Their squared difference is exactly $`\Pi_1`$, with
operator norm one. The additional moment
$`\operatorname{Tr}(X_\pm Z_T)=wu`$ tests this family.

The exact replay verifies the equality of all 96 outcome weights, the
two upper witnesses and the floor and detector-error arithmetic. A
regional apparatus bound requires a separate positive ambient floor
certificate on the common pre-readout input cut.

~~~sh
set -o pipefail
python3 -IBS verify_observed_floor_gap.py | cmp - observed-floor-gap.replay.json
~~~

[Exact replay](observed-floor-gap.replay.json)
