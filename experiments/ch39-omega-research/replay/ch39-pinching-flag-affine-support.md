# Reading a Walsh pinching flag on known detector labels

Let the three-cell computational labels be \(x\in\mathbb F_2^3\).
Fix the retained coherence \(0<\lambda<1\). The Walsh sign-flip
instrument gives the zero mask weight \(\lambda+(1-\lambda)/8\) and
each other mask weight \((1-\lambda)/8\). The diagonal entry at
label \(x\) for mask \(b\) is \(\chi_b(x)=(-1)^{b\cdot x}\).
Ignoring the record gives the same fixed-basis pinching.

Suppose the pure seed has unknown amplitudes on a specified nonempty
support \(M\). Let \(r\) be the dimension of the span of
\(\{x-x_0:x\in M\}\) for one \(x_0\in M\). A one-bit flag accepts
exactly the masks with common sign on \(M\). The accepted masks
belong to the annihilator of that span, so there are \(2^{3-r}\).
The flag succeeds with probability

\[
q_{\rm Walsh}=\lambda+(1-\lambda)2^{-r}.
\]

The first signal is then the pure seed. For a second independent
ordinary pinched signal \(S\), the label filter with diagonal
coefficients \(f_{ij}=1\) for equal labels and \(\lambda\) otherwise
gives the retained unnormalized matrix

\[
P_{ik}\sum_j S_{jj}f_{ij}f_{kj}=(S^2)_{ik}.
\]

Here \(P\) is the initial pure seed, \(S_{ij}=f_{ij}P_{ij}\), and
\(S_{jj}=P_{jj}\). The joint flag and filter success probability is
\(q_{\rm Walsh}\operatorname{Tr}(S^2)\). This works with complex
amplitudes and uses one record and two independent preparations.

## A coherent projection of the same record

Let \(H=\lambda J+(1-\lambda)I\) be the full eight-label pinching
mask. Let \(a\) be the vector that equals \(1/|M|\) on \(M\) and
zero elsewhere, and put \(q=a^\mathsf{T}Ha\). Project the Walsh
environment onto the unit vector with components
\(\sqrt{p_b}\sum_x a_x\chi_b(x)/\sqrt q\), where \(p_b\) is the
mask's weight. The accepted diagonal operator has entries
\((Ha)_x/\sqrt q\). Its mask contribution is
\((Ha)(Ha)^\mathsf{T}/q\). Subtracting this from \(H\) leaves a
positive semidefinite mask, by Cauchy–Schwarz in the inner product
defined by \(H\). Both outcomes together preserve the same pinching.

On \(M\) the diagonal operator is \(\sqrt q I\), and

\[
q=\lambda+(1-\lambda)/|M|.
\]

This is the maximum probability of an identity subchannel on the
known support with state-independent success probability. Any such
subchannel contributes \(qJ\), and positivity on the all-ones vector
bounds \(q\) by the same expression. The probabilities agree for affine
supports. The coherent projection gives a strictly larger probability
when \(|M|<2^r\).

For \(M=\{000,001,010\}\), retention \(1/2\), and seed amplitudes
\((1,2,3)\), the two flags succeed with probabilities \(5/8\) and
\(2/3\). The subsequent filter succeeds with probability \(5/8\)
conditional on either flag, giving joint probabilities \(25/64\) and
\(5/12\). The classical and coherent flags are different detector
access assumptions. [Chapter 39 Q1](https://github.com/the-omega-institute/trureturing-books/issues/10341#issuecomment-7675263128)

Run from the experiment repository root.

```sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pinching-flag-affine-support.py
```

The exact replay reuses the chapter's existing Walsh weights, checks
the two flag probabilities and full mask decomposition on all 255
nonempty supports at retention \(1/2\), and evaluates the explicit
three-label output.
