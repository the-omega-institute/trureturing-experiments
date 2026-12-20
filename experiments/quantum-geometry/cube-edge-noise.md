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
