# Cube-edge noise and the three-site flip

If every axis has mean edge rate one, independent real diagonal noise supported on the twelve edges forces the mean body-diagonal rate into $[3/4,3/2]$. Both endpoints occur. This [Chapter 38 model](https://github.com/the-omega-institute/trureturing-books/issues/11032) imposes no translation symmetry.

Run the [exact replay](replay/cube-edge-noise.py) from the repository root with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/cube-edge-noise.py
~~~

## What locality predicts

Label the vertices $0,\ldots,7$ in binary. An independent real diagonal jump has a profile $v$ and nonnegative weight $w$, with Lindblad operator $\sqrt{2w}\operatorname{diag}(v)$. Its contribution to the decay rate of coherence $ij$ is $w(v_i-v_j)^2$. Each profile can be nonzero only at the ends of a single edge. Multiple independent jumps on the same edge are allowed.

Each difference $s=i\oplus j\ne0$ selects four disjoint unordered pairs. Write $a_1,a_2,a_4$ for the respective mean rates on the three edge classes. For a jump with endpoint values $u,v$ on an edge of class $k$, the four pairs of any other class see a mean contribution $w(u^2+v^2)/4$. In class $k$ it is $w(u-v)^2/4$. Thus all four remaining classes $3,5,6,7$ have the same mean

$$
T=\sum_{\rm jumps} w(u^2+v^2)/4,\qquad
T-a_k=\sum_{\rm class\ k} wuv/2 .
$$

From $2|uv|\le u^2+v^2$ one gets $\sum_k|T-a_k|\le T$. To attain any such means, take $d_k=T-a_k$ and $B_k=|d_k|+(T-\sum_j|d_j|)/3$. On each edge in class $k$ use profiles $(1,1)$ and $(1,-1)$ with weights $(B_k+d_k)/4$ and $(B_k-d_k)/4$. Together the four parallel edges contribute $B_k$ to $T$ and $d_k$ to the correction in their class.

Expanding the eight sign choices for the absolute values gives the exact interval. Write $S=a_1+a_2+a_4$. The three rates must be nonnegative and obey $2\max_k a_k\le S$. Then

$$
\max\{S/4,\ S/2-\min_k a_k\}\le T\le S/2 .
$$

The replay checks each triple in $\{0,1,2,3,4\}^3$ against the absolute-value inequality for $T=0,1/4,\ldots,25/4$. It reconstructs all 28 unordered rates for each of the 395 feasible cases. The argument above covers arbitrary real rates. The grid checks the implementation.

## Which statistic to measure

At time $t>0$, divide each coherence by its nonzero initial value to get its retention factor $f_{ij}=\exp(-t r_{ij})$. In each of the four non-edge classes the product of the factors is $\exp(-4tT)$. This gives $T$ by averaging the four negative logs and dividing by $t$.

The distinction matters for an asymmetric example. Give two independent jumps of weight one the profiles $(1,2,0,0,0,0,0,0)$ and $(0,0,2,1,0,0,0,0)$. At $t=\log 2$ the arithmetic means of the factors differ.

| Difference | Pair rates | Mean rate | Product of factors | Mean factor |
|---|---|---|---|---|
| 3 | 2, 8, 0, 0 | 5/2 | 1/1024 | 577/1024 |
| 7 | 1, 4, 4, 1 | 5/2 | 1/1024 | 9/32 |

On the uniform pure input the three-site flip $X\otimes X\otimes X$ measures the arithmetic mean of the class-seven factors. The explicit common-sign and opposite-sign construction above makes all four rates in that class equal. In those realizations, with unit edge means at $t=4\log 2$, the flip expectation is $1/8$ at $T=3/4$ and $1/64$ at $T=3/2$. These are predictions for the two constructed channels.

## A nonlocal control

Allow profiles $v_m(i)=m\cdot i\bmod 2$ with the binary inner product. Each profile has support on four vertices. Give masks $3,5,6$ weight $1/4$ each and mask $7$ weight $1/2$. Every edge rate equals one, and every non-edge rate equals $1/2$. Thus equality of the four means alone cannot certify edge locality. This example also fits the [seven-mask dephasing model](chair-transpose.md), which allows such profiles. The replay tests mathematical consequences of the chosen support assumption. It supplies no experimental evidence that a physical device obeys that assumption.

## How much error hides this control?

Assume [simultaneous closed intervals](https://github.com/the-omega-institute/trureturing-books/issues/11035) for the seven mean rates. Intersect the four non-edge intervals with one another and with $[0,\infty)$ to get $J$. An empty $J$ rules out the model. Given $T\in J$, choose the nearest point to $T$ in each edge interval $I_k$. These choices minimize the left side of the budget inequality. The remaining test is

$$
\min_{T\in J}\left(\sum_k \operatorname{dist}(T,I_k)-T\right)\le0 .
$$

The slope starts at $-4$ and increases by one at each of the six endpoints, counting ties. Project the fourth smallest endpoint onto $J$ to get a minimizer. The replay compares this rule with every breakpoint for 10,000 systems whose three edge intervals and common non-edge interval have endpoints in $\{-1,0,1,2\}$. It also checks disjoint non-edge intervals.

Within maximum coordinate error $\epsilon$ of the control, $S\ge3-3\epsilon$ and $T\le1/2+\epsilon$. Locality needs $S\le4T$, hence $\epsilon\ge1/7$. At equality the three edge rates $6/7$ and non-edge rate $9/14$ give a local realization.

## How much unrestricted noise is necessary?

Fit the seven **class means**, with all four non-edge means equal to $T$. Add independent unrestricted real diagonal jumps to the edge jumps. To measure the [extra power](https://github.com/the-omega-institute/trureturing-books/issues/11036), give each unrestricted profile cost $4w\operatorname{Var}(v)$ over the uniform vertex distribution. Adding a constant to that profile leaves the cost and rates unchanged.

For a group of jumps with mean rates $r_s$, let $P$ denote its total cost computed this way. With normalized Walsh coefficients $\hat v_m=\sum_i(-1)^{m\cdot i}v_i/8$, averaging the squared differences removes the cross terms. This gives

$$
W_m=4\sum_{\rm jumps} w\hat v_m^2,\quad
r_s=\sum_{m\cdot s=1} W_m,\quad
P=\sum_{m\ne0}W_m=\frac14\sum_{s=1}^7r_s.
$$

Every nonnegative set of $W_m$ for $m\ne0$ is realized by parity profiles with these weights. When the four non-edge means agree, inversion gives $4W_k=2a_k-S+2T$ for $k=1,2,4$. Thus

$$
P-\frac54(S-4T)=4(W_1+W_2+W_4)\ge0 .
$$

The edge part has $S-4T\le0$, and the remaining part still has equal non-edge means. Applying the inequality to that remainder bounds its cost below by $5E/4$ with $E=\max(0,S-4T)$ computed from the total means.

This cost is attainable for Walsh-compatible data. When $E=0$, mask $7$ gives $S\ge2T$, the three single-bit masks give $a_k\ge S/2-T$, and their complementary two-bit masks give $2a_k\le S$. These are sufficient for the local interval above. When $E>0$, subtract the parity control scaled by $E$. Each remaining edge rate $a_k-E$ is at least the remaining common mean $T'=T-E/2$ by the single-bit inequalities. Their sum is $4T'$, and $T'\ge0$ follows from $6T-S\ge0$. The edge construction applies with zero slack. On the same rate grid, 417 profiles pass Walsh positivity and 22 require strictly positive extra power. The replay reconstructs all 417 and checks costs directly from the centered jump amplitudes.

## What if the four non-edge means differ?

The [general seven-weight calculation](https://github.com/the-omega-institute/trureturing-books/issues/11045) still fits the seven class means. Prescribing each of the 28 individual pair rates would impose more constraints. A negative Walsh weight rules out this independent real diagonal model.

For $i=1,2,4$ write $x_i=W_i$, $y_i=W_{7\oplus i}$ and $z=W_7$. Let $X=\sum_i x_i$ and $Y=\sum_i y_i$. The replay computes

$$
L=\min\left(\min_i(x_i+y_i),X,Y,(z+X)/2,z+X-\max_i x_i\right),
\qquad Q=\min\left(z,L,2L-\sum_i(L-y_i)_+\right).
$$

It tests the proposed minimum residual power $X+Y+z-3L-Q$ in two independent ways.

1. **Construct jumps.** Use per-edge weights $p_i,q_i$ for common and opposite signs on each parallel edge. Target sums are $P=L-Q$ and $Q$. Fill the three single-mask weights $\ell_i$ from $(L-y_i)_+$ towards $\min(L,x_i)$ until their sum is $2L-Q$. Start with $p_i=(P-\ell_i)_+$ and $q_i=(\ell_i-P)_+$ and split the unused common budget equally among the axes, adding the same amount to both signs. Recompute the Walsh weights from the resulting pair rates, check the residual component by component and use parity profiles to restore the full spectrum.
2. **Bound the local part.** A common sign on axis $i$ contributes equal weight to the three nonzero masks missing bit $i$. An opposite sign contributes equally to the four masks containing it. This follows by squaring the sum or difference of two Walsh signs at the endpoints. Arbitrary endpoint amplitudes give a nonnegative combination of these two patterns. Hence any nonnegative prices $c_m$ summing to at least three and four on the respective supports bound the local power above by $\sum_m c_m W_m$. The program searches prices in half units from zero through four. It requires a price vector attaining the constructed local power for every test. Each match certifies that case independently of how the prices were found.

The checks cover 128 binary spectra, the 417 compatible equal-mean grid cases above and two further spectra in numeric mask order. For a single nonzero mask the entire power is residual, including for mask $111$ in binary.

| Weights $W_1,\ldots,W_7$ | Upper bound attained by edge jumps | Residual |
|---|---|---|
| $(1,5,7,2,3,4,6)/3$ | $4(W_1+W_6)=20/3$ | $8/3$ |
| $(2,2,2,2,2,2,1)$ | $(3X+5z)/2=23/2$ | $3/2$ |

## An independent-pair measurement

For each pair $i,j$, prepare $(|i\rangle+|j\rangle)/\sqrt{2}$, apply dephasing for time $t$ and measure in the plus/minus basis of that pair. The expected sign is $f_{ij}$. Use [independent preparations](https://github.com/the-omega-institute/trureturing-books/issues/11037) and independent noise draws. Subtract the product of the twelve edge signs from the product of the sixteen non-edge signs. For equal non-edge means its expectation is

$$
\exp(-16Tt)-\exp(-4St).
$$

This is nonpositive for edge noise. At $t=\log(3/2)/4$, the control gives $4/9-8/27=4/27$. Unit edges at the local boundary $T=3/4$ give $8/27-8/27=0$. The replay computes the two products from the 28 individual rates, using $\exp(-4t)=2/3$. These are exact expectations. A positive single observation cannot reject the model. Shared noise across shots or biased signs would require a separate calibration.
