# Recovering a signed null shear with calibrated references

Four scalar clock readings suffice to recover an unknown complex shear and clock calibration. Three readings cannot guarantee recovery, even if each reference is chosen from all earlier readings by a deterministic rule. [Experiment #1066](https://github.com/the-omega-institute/trureturing-experiments/issues/1066)

## Measurement model

In a common marked spin frame, let $N(z)=\left(\begin{smallmatrix}1&z\\0&1\end{smallmatrix}\right)$ be the unknown null rotation. Each fresh trial composes the same $N(z)$ with a supplied, independently calibrated $N(w)$ on the same null line. The model supplies both components of $w$ in the common frame and reuses one clock $h>0$ across all trials. Since $N(z)N(w)=N(z+w)$, the maximum relative squared-norm distortion $\Delta\ge0$ from [the null-holonomy clock result](../null-holonomy-clock/README.md) gives

$$
q(w)=\frac{\Delta^2}{1+\Delta}=c\,|z+w|^2,\qquad c=\frac{h_{00}^2}{\det h}>0 .
$$

The positive unknown $c$ is one invariant of the carried clock, and all values of $c$ occur for $h=\operatorname{diag}(1,1/c)$. Recovery determines $z$ in the marked frame and this scalar calibration. The reference phases provide the orientation information that a single magnitude lacks. The protocol takes both the unknown and reference spin transports as supplied data. [Marked holonomy readouts #932](https://github.com/the-omega-institute/trureturing-experiments/pull/932) · [Flanagan et al., nonlinear plane-wave holonomy context](https://arxiv.org/abs/1912.13449)

## Four readings recover both unknowns

Use $w=0,1,-1,i$ and write $q_0,q_+,q_-,q_i$ for their readings. With $u=cz$, the inverse is

$$
A=\frac{q_++q_-}{2},\qquad c=A-q_0,\qquad
u=\frac{q_+-q_-}{4}+i\,\frac{q_i-A}{2},\qquad z=u/c.
$$

This follows by expanding the three nonzero-reference squared magnitudes. The zero reference measures the unknown shear alone.

## Three readings leave an ambiguity

Regard the reference centers as $a_j=-w_j$, so each reading is $c|z-a_j|^2$. If three centers lie on a line, reflection across the line preserves all the readings at the same $c$. If they are noncollinear, let $o,r$ be the center and radius of their circumcircle. For $z\ne o$ outside that circle, put

$$
k=\frac{r^2}{|z-o|^2},\qquad z'=o+k(z-o),\qquad c'=c/k.
$$

Expanding the squared norm for any point $a$ on the circle gives $|z'-a|^2=k|z-a|^2$. Thus $z\ne z'$ and $c\ne c'$ yield identical readings at the three centers. The same scaled-distance geometry arises in the logarithm of received signal strength with unknown transmit power and a known path-loss exponent. [Danaee, §2](https://doi.org/10.1049/cmu2.12094)

For a deterministic adaptive strategy, give the first reading $1$ and then the second reading $1$. These values restrict $z$ to the perpendicular bisector of the two centers if they differ, and allow any $z$ different from the first center if they coincide. Set $c=1/|z-a_0|^2$ to realize each such prefix. The strategy has now fixed a third center. For a noncollinear triple, the circumcenter lies on the perpendicular bisector. Choose $z$ on that bisector outside the circle and use the inversion above. For a collinear triple, choose $z$ off the center line in the allowed set and reflect it. A repeated-center or early-stopping protocol has the same ambiguity. In each case the two fixed inputs reproduce the forced prefix and the same third reading whenever it is taken, so their selected references and final transcript coincide.

## Stability under bounded reading error

Suppose each reported $q$ differs from its exact value by at most $\epsilon$. If the raw nonnegative distortion is measured instead, clamp a negative reading to zero before applying $f(\Delta)=\Delta^2/(1+\Delta)$. Clamping does not increase error, and $f'(\Delta)=1-(1+\Delta)^{-2}\in[0,1)$ on $\Delta\ge0$, so the same error bound holds for $q$.

The linear formulas give $|\hat c-c|\le2\epsilon$ and $|\hat u-u|\le(\sqrt5/2)\epsilon\le(3/2)\epsilon$. For $c\ge c_*>0$ and $\epsilon\le c_*/4$ this ensures $\hat c\ge c_*/2$. Set

$$
\hat z=
\begin{cases}
\hat u/\hat c,&|\hat u|\le c_*,\\[2pt]
\hat q_0\,\hat u/|\hat u|^2,&|\hat u|>c_* .
\end{cases}
$$

In the first branch, $|u|\le c_*+3\epsilon/2\le 11c_*/8$, so $|z|\le11/8$. Dividing the linear error gives $|\hat z-z|\le((3/2)\epsilon+2\epsilon|z|)/\hat c\le(17/2)\epsilon/c_*$. In the second branch $u\ne0$ and $z=q_0u/|u|^2$. The inversion identity
$$
\left|\frac{\hat u}{|\hat u|^2}-\frac{u}{|u|^2}\right|
=\frac{|\hat u-u|}{|\hat u|\,|u|}
$$
gives $|\hat z-z|\le\epsilon/|\hat u|+(|u|/|\hat u|)|\hat u-u|/c\le(49/16)\epsilon/c_*$ because $|u|/|\hat u|\le11/8$. Both branches give the uniform bound $|\hat z-z|\le 9\epsilon/c_*$, with no size restriction on $z$. For this fixed quartet, letting a common $c$ tend to zero makes the four reading differences for any two fixed distinct shears tend to zero.

## Exact rational replay

Run from the repository root with Python 3 and its standard library.

```sh
python3 experiments/quantum-geometry/calibrated-null-shear/ch39-calibrated-null-shear.py
```

The replay multiplies the two spin shears and independently checks each scalar using the generalized eigenvalue calculation from the earlier clock experiment. With reference order $0,1,-1,i$, it obtains

| Shear $z$ | Clock calibration $c$ | Readings |
| --- | ---: | --- |
| $(-1+i)/2$ | $2$ | $(1,1,5,5)$ |
| $(-1-i)/2$ | $2$ | $(1,1,5,1)$ |
| $-1/2$ | $4$ | $(1,1,9,5)$ |

The first two rows agree on $0,1,-1$ by reflection. The first and third agree on $0,1,i$ by circle inversion with different positive clocks. The fourth reading resolves each collision. The replay also checks both stability branches against 810 exact perturbation cases, including an amplitude with components of magnitude $10^6$.
