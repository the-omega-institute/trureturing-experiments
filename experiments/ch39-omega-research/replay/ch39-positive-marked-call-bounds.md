# A deterministic call-cap lower bound for nonnegative marked-score readings

For a countable law with weights $w_i$, two independent label draws and a common binary mark $A$ have marked collision probability minus $t$ times marked mass equal to $\sum_{i\in A}w_i(w_i-t)$. Its maximum over all marks is $H_w(t)=\sum_i w_i(w_i-t)_+$. Set $t=1/32$ and $\epsilon=10^{-10}$. A single procedure, with no auxiliary information about the law, may call either of two oracles at unit cost. One draws a fresh independent labeled index. The other returns a fresh binary measurement at a stored label $i$, with conditional success odds $w_i$. Given the history the procedure may choose either action, keep its labels and use independent randomness.

Suppose every run uses at most $m$ calls, the output satisfies $0\le Y\le1$, and $|\mathbb E_wY-H_w(t)|\le\epsilon$ for every input law. Then **$m\ge40{,}970{,}321{,}850{,}517$**. The proof uses two fully supported laws on 32 labels. This is a lower bound on the deterministic horizon needed for uniform accuracy in expectation. A known spectrum supplies its own score, and average call counts or single-run success probabilities require separate guarantees. [Eight-score identification](ch39-eight-marked-weights.md) · [Coherent signed readout](ch39-eight-coherent-radial-readouts.md)

**Two input laws.** Under $Q$ all 32 labels have mass $t$. Under $P$, take $r$ heavy labels of mass $a=t+d$ and $32-r$ light labels of mass $b=t-rd/(32-r)$. The law $Q$ has score zero, and $P$ has score $h=r(t+d)d$. In the balanced comparison $r=16$ and $d=8\epsilon$, giving $h=4\epsilon+16d^2$. The one-heavy comparison uses $r=1$ and $d=4\epsilon/t$. Both comparisons have all masses below the next threshold $17/512$.

Fix an integer $k>1$. A fresh label draw has order-$k$ likelihood-ratio moment under $Q$
$$
 M=rt(a/t)^k+(32-r)t(b/t)^k .
$$
For a retained label of mass $x$ under $P$, compare a fresh sample to that label. If the labels match, return one with probability $(1+tx)/((1+t)(1+x))$. Otherwise return one with probability $tx/((1+t)(1+x))$. For match probability $z=t$ or $z=x$, this procedure returns one with probability $(tx+z)/((1+t)(1+x))=z/(1+z)$. Thus the binary response comes from the same random postprocessing of the full label in both specified laws. Its likelihood ratio is the conditional expectation under $Q$ of the original likelihood ratio given the postprocessed response. By Jensen, its order-$k$ moment is at most $M$. The procedure defining this comparison may depend on the two specified laws.

Conditional on identical history, including the algorithm's independent random seed, each selected action satisfies that same one-step upper bound. Pad an early stop to horizon $m$ with uninformative replies of likelihood ratio one. Multiplying conditional likelihood ratios and iterating conditional expectations gives $\mathbb E_Q L_m^k\le M^m$ for the transcript likelihood ratio $L_m$. The bias guarantees and Hölder's inequality yield
$$
 h-\epsilon\le\mathbb E_PY=\mathbb E_Q[L_mY]
 \le M^{m/k}\epsilon^{1-1/k},\qquad
 m\ge \frac{k\log((h-\epsilon)/\epsilon)+\log\epsilon}{\log M}.
$$
Here $Y^{k/(k-1)}\le Y$ pointwise. The integer bounds are the ceilings of this expression.

| Heavy labels | Increment per heavy label | Order 41 | Order 42 |
|---:|---:|---:|---:|
| 1 | $4\epsilon/t$ | 4,961,229,076,347 | 4,960,745,363,857 |
| 16 | $8\epsilon$ | 40,970,321,850,517 | 40,966,333,666,590 |

For exact unbiasedness, an almost surely finite stopping time already rules out a universally nonnegative output. At $Q$ a nonnegative unbiased output has mean zero and hence vanishes almost surely. At each fixed stopping length the two laws have equivalent finite transcript measures, including the independent randomization. Taking the countable union over stopping lengths gives zero output almost surely under $P$ as well, contradicting $H_P(t)>0$.

The replay forms the two label laws and each binary response exactly, checks the common postprocessing probabilities and uses outward-rounded Arb logarithms at 256-bit precision. From the replay directory run `python3 ch39-positive-marked-call-bounds.py` with python-flint 0.9.0. [Certificate](ch39-positive-marked-call-bounds.py) · [One-heavy comparison and model](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7316617970)
