# How quickly does the observed endpoint approach the uniform four-ray law?

Start at a fixed nonzero quaternion ray \([q]\). Successively left-multiply by imaginary units with labels \(i,j,k\). Choose the first two labels uniformly among the six ordered distinct pairs. Given the last pair \((a,b)\), take \(a\) next with probability \(1-d\) or the missing axis with probability \(d\), with the same conditional probabilities given the entire preceding word. The coordinate units modulo sign form the Klein four-group \(G\). Write \(g_n\) for the cumulative product after \(n\) updates. The four rays \([gq]\) for \(g\in G\) are distinct. The terminal ray law can therefore be read directly on \(G\). [Gate addresses and quaternion operations](stationary-axis-orthogonality.md) · [Preparation of one word from one phase](phase-word-horizon.md)

After one update and after two updates the terminal laws agree exactly, for every \(d\). At either depth each of the three nonidentity rays has probability \(1/3\). In the second calculation any ordered pair of different axes multiplies, up to sign, to the missing axis. Recording the intermediate update also records how many gates ran. The equality here uses the terminal ray as the sole observation.

## The full endpoint law

Permutation symmetry gives a common expectation \(m_n=\mathbb E[\chi(g_n)]\) for all three nontrivial characters of \(G\). Finite Fourier inversion gives
\[
 P_n(1)=(1+3m_n)/4,\qquad P_n(g)=(1-m_n)/4\quad(g\ne1).
\]
In particular \(\|P_n-U_G\|_{\rm TV}=3|m_n|/4\). The initial values are \(m_0=1\) and \(m_1=m_2=-1/3\). With \(r=1-d\),
\[
 m_{n+3}=-r(m_{n+2}+m_{n+1})-(1-2d)m_n \qquad(n\ge0).
\]

To derive the recurrence, fix a character. Its values on the three axes are one plus and two minuses. The last two signs of an ordered distinct pair have three possibilities \((+,-),(-,+),(-,-)\). Weight the transitions by the character of the appended axis. With the above row order their matrix is
\[
 M=\begin{pmatrix}0&r&-d\\-1&0&0\\0&d&-r\end{pmatrix}.
\]
The signed row at depth two is \((-1,-1,1)/3\). Its product with \(M^{n-2}\mathbf1\) gives \(m_n\) for \(n\ge2\). The polynomial of \(M\) is \(p(x)=x^3+r(x^2+x)+1-2d\). Cayley–Hamilton gives the recurrence from depth two. Direct multiplication gives \(m_3=(4d-1)/3\) and \(m_4=(3-8d+4d^2)/3\), as required for the first two recurrence steps.

## Exact fastest asymptotic rate

For a fixed preparation write
\[
 R(d)=\limsup_{n\to\infty}\|P_n-U_G\|_{\rm TV}^{1/n}.
\]
Parameterize the real root \(u\) of \(p\) by
\[
 d=\frac{(u+1)(u^2+1)}{u^2+u+2},\quad -1\le u\le 1.
\]
This map increases from zero to one. Its derivative has numerator \((u^2+u+1)^2+3u^2\) and denominator \((u^2+u+2)^2\). The other two roots are complex conjugates. Their squared modulus is
\[
 B(u)=\frac{2u^2+u+1}{u^2+u+2}.
\]
Indeed the discriminant of the residual quadratic times \((u^2+u+2)^2\) is \(-[7(u^2+1+4u/7)^2+12u^2/7]\). Also \(B(u)-u^2=(1-u^2)(u^2+u+1)/(u^2+u+2)\), strictly positive in the interior.

Both complex roots occur in the endpoint sequence. Otherwise the real-valued sequence would be a multiple of \(u^n\). Its first three values cannot have this form. At \(u=0\), the eigenmode of eigenvalue zero contributes only at \(n=0\), leaving the same contradiction from \(m_1\ne0\). The rational generating function consequently has radius \(1/\sqrt{B(u)}\), including at the two deterministic endpoints. Thus \(R(d)=\sqrt{B(u)}\). In particular, no choice attains a permanently uniform endpoint after finitely many updates.

The sign of \(B'(u)\) is that of \(u^2+6u+1\). Its unique minimum on the stated interval occurs at \(u=2\sqrt2-3\), or
\[
 d_*=(15\sqrt2-18)/7,qquad R(d_*)=\sqrt{(9-4\sqrt2)/7}
 =0.6910804946\ldots.
\]
This optimizes the endpoint law within the specified one-parameter family. The hidden ordered pair and a readout of the full history have their own convergence criteria. [Mixing of the ordered pair](refresh-spectrum.md)

## What the first 384 ordinates read

Use the positive ordinates in ascending index, the prime 2 phase, zero common offset, and the lexicographic half-open interval preparation at \(d=1/4\). The [certificate](axis-endpoint-memory.py) reuses the Arb bin enclosures of the single-phase experiment. The counts in the first two columns below refer to the same 384 ordinates. The errors in the last two columns each compare the sample with the model on the indicated observation.

| Decisions after the initial pair | Counts on \((1,i,j,k)\) | Endpoint TV against the model | Full-word TV against the model |
|---:|---|---:|---:|
| 0 | 0, 120, 143, 121 | 5/128 | 35/384 |
| 2 | 213, 64, 50, 57 | 3/128 | 7/64 |
| 4 | 30, 120, 121, 113 | 5/192 | 51/256 |
| 6 | 144, 68, 82, 90 | 83/2048 | 7867/24576 |
| 8 | 62, 109, 106, 107 | 857/98304 | 33453/65536 |
| 12 | 80, 107, 101, 96 | 256819/16777216 | 21216229/25165824 |

At one update the finite-prefix counts on \((i,j,k)\) are \((118,148,118)\), compared with \((120,143,121)\) at two updates. Their total-variation distance is \(5/384\). For any fixed depth the phase preparation is a finite interval partition, so equidistribution of the prime phase transfers its Haar law to the limiting ordinate frequencies. The recurrence and its optimum concern this Haar preparation. The table concerns the actual finite prefix. [Positive ordinate phase input and its range](phase-word-horizon.md)
