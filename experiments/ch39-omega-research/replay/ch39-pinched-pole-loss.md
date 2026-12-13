# Sharp conditional quadratic loss at a pinched pole

Run `python3 -IBS experiments/ch39-omega-research/replay/ch39-pinched-pole-loss.py` from the repository root. The replay enumerates tensor-word pairs with rational coefficients, treating retention and the slope as formal powers. It checks the symmetric filter for `k=1,…,8` coefficient by coefficient and the two `k=3, λ=1/2` branches with exact arithmetic. The proof below holds for every finite \(k\ge 1\) in the positive-pole-success regime.

## Model and sharp bound

Take \(k\) independent copies of \(S(t)/(1+t^2)\), where
\[
S(t)=\begin{pmatrix}1&\lambda t\\ \lambda t&t^2\end{pmatrix},
\qquad 0<\lambda<1,\qquad t\downarrow0.
\]
For one fixed trace-nonincreasing CP map \(\Phi\), put \(B=\Phi(S(t)^{\otimes k})\) and \(\rho_{\rm out}=B/\operatorname{Tr}B\). Physical success is \(\operatorname{Tr}B/(1+t^2)^k\). The requirement is \((\rho_{\rm out})_{01}/t\to\lambda\), and the loss is \(q=\lim_{t\downarrow0}(\rho_{\rm out})_{11}/t^2\) in the computational basis. The normalized square has this coherence slope, computational coefficient \(\lambda^2\), and determinant \((1-\lambda^2)^2t^4/(1+2\lambda^2t^2+t^4)^2\). Under coherence matching, the loss in the moving wrong eigenline of the square has quadratic coefficient \(q-\lambda^2\).

The tensor entry on words \(w,w'\) is \(t^{|w|+|w'|}\lambda^{d_H(w,w')}\). At positive pole success and finite \(q\), the wrong output row has zero vacuum amplitude in every Kraus operator. Let \(a\) be the correct vacuum column across Kraus labels, \(b_i\) the wrong column on singleton \(e_i\), \(z=\sum_i b_i\), and \(p=\|a\|^2>0\). Coherence matching gives \(a^*z=p\). The singleton Gram has diagonal 1 and off-diagonal \(\lambda^2\), so
\[
 pq=\lambda^2\|z\|^2+(1-\lambda^2)\sum_i\|b_i\|^2
 \ \ge\ p\bigl[\lambda^2+(1-\lambda^2)/k\bigr].
\]
The two Cauchy–Schwarz bounds are \(\|z\|^2\ge p\) and \(\sum_i\|b_i\|^2\ge\|z\|^2/k\), with equality together when \(b_i=a/k\) for every \(i\).

Set \(q_*=\lambda^2+(1-\lambda^2)/k\). The filter \(K_+=|0\rangle\langle 0^k|+|1\rangle\sum_i\langle e_i|/k\) has orthogonal rows with squared norms 1 and \(1/k\), so \(K_+^*K_+\le I\). It gives \(B_{00}=1\), \(B_{01}=\lambda t\), \(B_{11}=q_*t^2\), and \(\det B=(1-\lambda^2)t^2/k\). Its success is \((1+q_*t^2)/(1+t^2)^k=1+(q_*-k)t^2+O(t^4)\). Multiplying \(K_+\) by \(\sqrt p\) attains the same conditional bound for any prescribed pole success \(p\in(0,1]\).

## Three copies at half retention

Write \(D_j\) for the unit uniform vector of words of weight \(j\). At \(\lambda=1/2\), the filter \(K_0=|0\rangle\langle D_1|+(2/3)|1\rangle\langle D_2|\) has orthogonal rows with squared norms 1 and \(4/9\). Its Gram entries and those of \(K_+\) are as follows.

| Pole regime | \((B_{00},B_{01},B_{11})\) | \(q\) | \(\det B\) | Physical success |
|---|---|---|---|---|
| Positive | \((1,t/2,t^2/2)\) | \(1/2\) | \(t^2/4\) | \(1-5t^2/2+O(t^4)\) |
| Vanishing | \((3t^2/2,3t^3/4,2t^4/3)\) | \(4/9\) | \(7t^6/16\) | \(3t^2/2-23t^4/6+O(t^6)\) |

Both conditioned coherences are \(t/2+O(t^3)\). Dividing each determinant by \((\operatorname{Tr}B)^2\) gives quadratic coefficients \(1/4\) and \(7/36\), respectively. The vanishing branch lowers \(q\) by \(1/18\).

For vanishing success, let \(m\ge1\) be the first occupied correct-row weight. Positive definiteness of the product Gram fixes the leading diagonal powers. Finite \(q\) requires the first wrong-row weight to be at least \(m+1\), and nonzero linear coherence forces equality. Write \(A,D\) for the two diagonal Gram blocks and \(C\) for their cross block. For leading row vectors \(a,b\), coherence matching gives \(a^*Cb=\lambda a^*Aa\), and \(q=b^*Db/(a^*Aa)\). Cauchy–Schwarz gives \(q\ge \lambda^2/\|A^{-1/2}CD^{-1/2}\|_{\rm op}^2\). This bound also applies across multiple Kraus labels since the blocks repeat independently on each label.

For \(m=1\), order the weight-two words by complements of the singletons. Then \(A=D=(3/4)I+(1/4)J\) and \(C=(1/2)J-(3/8)I\), with \(J\) the all-ones matrix. The whitened eigenvalues are \(3/4\) on the uniform vector and \(-1/2\) on its orthogonal complement. The uniform rows of \(K_0\) attain \(4/9\). For \(m=2\), complementing all bits and interchanging the blocks preserves the norm and reduces to weights 0 and 1, with bound \(1/2\). Thus \(4/9\) is sharp for vanishing success at these parameters.

The fixed-support square problem and the finite two-seed witnesses use the same pinching family. This replay studies limits near a pole and compares the conditional coefficients at different orders of success. [Chapter 39 Q1](https://github.com/the-omega-institute/trureturing-books/issues/10341#issuecomment-7675263128) · [Two-seed experiment #3740](https://github.com/the-omega-institute/trureturing-experiments/pull/3740)
