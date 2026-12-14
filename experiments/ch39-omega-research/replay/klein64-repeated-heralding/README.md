# Repeated heralding in the two-beat Klein64 preparation

Three apparatuses have identical isolated success and failure maps on every input. With the same seed, three-cell carrier, row reader and common retention $c=1/2$, two apparatuses give fixed-batch delivery probabilities $611/640000$ and $611/2560000$. The third preserves $611/640000$ and changes both moments of the seed count under recursive retries. [#8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Two-copy preparation](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7418858492) · [Appendix J.3](https://github.com/the-omega-institute/trureturing-books/blob/dbffb3806abff0345b038d1a06543f289edff88b/books/quantum-geometry/en/appendix-j-s03-klein64-closed-frames.md#L928-L946)

## The isolated instrument

The input is a pair of full row–environment frames, each with eight row and eight environment labels. In the basis $|i,a\rangle|j,b\rangle$ the accepted Kraus operator is

$$
K\bigl(|i,a\rangle|j,b\rangle\bigr)=\frac{\delta_{ab}}{\sqrt8}\,w_{ij}|i,j\rangle,
\qquad w_{ii}=1,\quad w_{ij}=c\quad(i\ne j).
$$

The output rows of $K$ have disjoint supports and squared norms $w_{ij}^2$. Thus $K^\dagger K\le I$. For a pass fraction $t\in[0,1]$ and a common fixed output state $\sigma$ of trace one, the two reported operations are

$$
\mathcal J_t(X)=tKXK^\dagger,\qquad
\mathcal F_t(X)=\operatorname{Tr}[(I-tK^\dagger K)X]\,\sigma.
$$

The positive effect $I-tK^\dagger K$ makes the failure operation completely positive. The two traces sum to $\operatorname{Tr}X$. The apparatus can keep the history in a classical bit and update it when it reports an outcome.

- The fresh apparatus uses $t=1$ on every call.
- The first-success apparatus uses $t=1$ until it reports a success. It uses $t=1/2$ on all later calls, with a fresh coin on each call.
- The root-failure apparatus uses $t=1$ on every leaf call. It switches the root to $t=1/2$ after the first reported root failure and keeps that setting through the rest of the run. The root is identified by the schedule.

All three start a run at $t=1$ and share $K$ and $\sigma$. Equality of both maps holds by the displayed formulas for arbitrary $X$, including the extension to inputs with an external reference. For the prescribed pure input pairs, the accepted frames are pure and identical across apparatuses. The single accepted Kraus operator preserves purity, and $t>0$ cancels upon normalization. The input source supplies independent copies. The classical bit is inside the heralding apparatus.

## Fixed-batch delivery

Use the real seed $(2,1,0,\ldots,0)/\sqrt5$ with a fixed environment label and the same row basis at every fusion. For two copies of a unit frame $B$ with row marginal $\rho=BB^{\mathsf T}$, the accepted amplitude is $S/\sqrt8$, with $S_{ij}=w_{ij}\rho_{ij}$. The isolated herald rate is $p=\operatorname{Tr}(S^2)/8$, and the delivered frame has row marginal $S^2/\operatorname{Tr}(S^2)$. Use the environment projection at both beats. With $c=1/2$ this gives $p_1=19/200$ at a leaf and $p_2=611/5776$ at the root. The final row marginal is supported on rows zero and one, where its block is $\bigl(\begin{smallmatrix}1181&190\\190&41\end{smallmatrix}\bigr)/1222$. The same row-zero reader therefore reports probability $1181/1222$ conditional on delivery.

Allocate four independent seed copies. Fuse the first pair, fuse the second pair, then fuse their outputs. Stop on the first failure. The fresh conditional rates along the all-success history are $(p_1,p_1,p_2)$. The first-success apparatus gives $(p_1,p_1/2,p_2/2)$. The root-failure apparatus has the fresh rates on this history. Multiplying the conditional rates gives the fixed-batch column below. More generally the product of calibrated rates for a scheduled batch requires calibration at each call along its all-success history.

## Serial retries

On a failed fusion, discard its two consumed inputs and prepare fresh ones. Run leaf and root attempts serially without resetting the apparatus during retries. A leaf attempt consumes two seeds. The fresh leaf cost $L$ has the law $2\operatorname{Geom}(p_1)$, with the geometric count supported on the positive integers. Each root attempt consumes two independently prepared leaves. In the fresh apparatus, the number of root attempts is $\operatorname{Geom}(p_2)$ and is independent of the leaf costs. For the first-success apparatus, evaluate the mean and variance with both rates halved and replace the first completed leaf's mean and variance with the fresh ones. The first leaf completes at the original rate, and independent coins and seeds govern subsequent attempts.

For the root-failure control the fresh leaf costs still apply. The root-attempt count has law $1+F G$, where $F$ indicates the first root failure, with probability $1-p_2$, and $G$ is independent and geometric with parameter $p_2/2$. The mean and variance of this count are $1+2(1-p_2)/p_2$ and $4(1-p_2)(1+p_2/2)/p_2^2$. For a root-attempt count $N$ independent of the leaf costs, the total seed count has mean $2\mathbb E[N]\mathbb E[L]$ and variance $2\mathbb E[N]\operatorname{Var}(L)+4\operatorname{Var}(N)\mathbb E[L]^2$.

| Apparatus | Fixed-batch delivery | Mean seeds with retries | Seed-count variance |
| --- | ---: | ---: | ---: |
| Fresh | $611/640000$ | $243200/611$ | $55720729600/373321$ |
| Thinned after first success | $611/2560000$ | $18238800/11609$ | $331991431541600/134768881$ |
| Root thinned after first root failure | $611/640000$ | $8752800/11609$ | $82347987409600/134768881$ |

These results describe the specified recursive two-copy operations and their retry schedule. Appendix J.3 also gives a direct label filter for a pure seed, whose first-call probability is eight times the projection rate. The fixed Pell model's global crossing remains open. [Fixed-batch resource result](https://github.com/the-omega-institute/trureturing-books/issues/7381#issuecomment-7419132508) · [Resource scope](https://github.com/the-omega-institute/trureturing-books/issues/10341#issuecomment-7676222958)

## Exact replay

From this directory, run `python3 verify.py`. The replay uses the Python 3 standard library. It computes the two frame updates, the conditional rates on the scheduled all-success history, and all six retry moments using exact fractions. It exits 0 when the results agree with the displayed values.
