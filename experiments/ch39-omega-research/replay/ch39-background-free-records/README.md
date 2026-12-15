# Background-free records on three two-level cells

The carrier is three two-level cells, \(\mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^2\). A common gate acts as \(u\otimes u\otimes u\). The commutant of all common gates is \(\mathbb C\oplus M_2(\mathbb C)\). A record is a pinching \(\rho\mapsto\sum_k\Pi_k\rho\Pi_k\) by orthogonal projectors that sum to \(I\).

Notation. \(S_{ij}\) swaps cells \(i\) and \(j\). \(P=(S_{12}+S_{23}+S_{31})/3\) projects onto spin \(3/2\), and \(Q=I-P\). Put \(X_{ij}=S_{ij}-P\), \(K=X_{12}X_{23}-X_{23}X_{12}\), \(\chi=2iK\) and \(D=X_{23}-X_{31}\). For a state \(\rho\), put \(m_{ij}=\operatorname{Tr}(S_{ij}\rho)\), \(s=(m_{12}+m_{23}+m_{31})/3\), \(d_{ij}=m_{ij}-s\) and \(\chi=\operatorname{Tr}(\chi\rho)\). The pair record \((i,j)\) uses the projectors \((I\pm S_{ij})/2\).

All arithmetic is over the Gaussian rationals. The program uses no floating point.

## What the replay checks

**Three axes.** \(P\) is a projector of trace 4. \(B_{12}=2S_{12}-I\) equals \(\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2\). The matrix \(2iK\) equals \(\boldsymbol\sigma_1\cdot(\boldsymbol\sigma_2\times\boldsymbol\sigma_3)\). The program checks \(X_{12}+X_{23}+X_{31}=0\), \(X_{ij}^2=Q\), and \(X_{ij}X_{jk}+X_{jk}X_{ij}=-Q\). Each cyclic commutator of two axes equals \(K\). It checks \(K^2=-3Q\), \(\chi^2=12Q\), \(D^2=3Q\), and that \(K\) anticommutes with each \(X_{ij}\). The six cell permutations span 5 dimensions, and so do \(P,Q,X_{12},X_{23},K\).

**Pair records on the commutant.** Record \((i,j)\) fixes \(P\), \(Q\) and \(X_{ij}\). It sends each of the other two axes to \(-X_{ij}/2\) and sends \(K\) to zero. Records \((2,3)\), \((3,1)\), \((1,2)\) in turn multiply the \(X_{12}\) component by \(-1/8\).

**Covariance.** The program takes two rational common gates and tests all 64 matrix units \(E\). It compares the record of \(gEg^*\) with \(g\) times the record of \(E\) times \(g^*\). The three pair records agree on every unit for both gates. The computational-basis pinching fails on all 64 units for both gates. With finitely many gates the picture changes. The three generators \(i,j,k\) of the quaternion group \(Q_8\) give common gates that permute the eight computational lines. The Hurwitz unit of order three does not.

**Rotation by a partial swap.** Take \(\cos\theta=3/5\), \(\sin\theta=4/5\). The gate \(e^{-i\theta S_{12}}\) fixes \(X_{12}\). It turns the pair \((D,\chi/2)\) by \(2\theta\), with \(\cos2\theta=-7/25\) and \(\sin2\theta=24/25\).

**Conserved quantities and the state law.** The replay uses five rational product states. On each, \(m_{12}=(1+\mathbf a\cdot\mathbf b)/2\). Two gates are tested: the partial swap \(e^{-i\theta S_{23}}\) and one generic rational gate in the commutant. Both keep \(s\) and \(8\sum d_{ij}^2+\chi^2\) unchanged. Each of the five states satisfies \(8\sum d_{ij}^2+\chi^2\le12(1-s)^2\). For example, the first state has \(s=1/2\), quadratic 1 and bound 3. Record \((1,2)\) keeps \(s\) and \(d_{12}\), sets \(d_{23}=d_{31}=-d_{12}/2\) and \(\chi=0\), and turns the quadratic into \(12d_{12}^2\). The state \((Q+X_{12})/4\) is pure on the relational cell. It has \(s=0\) and reaches the bound, \(12=12\).

**The observer cell.** Cells \((1,2)\) hold a state and cell 3 holds \(I/2\). After a gate \(U\), the program traces out cell 3. The reading \(b=\operatorname{Tr}(B_{12}\rho)\) is multiplied by
\[
\mu(U)=\frac{\operatorname{Tr}(S_{12}US_{12}U^*)-2}{6}.
\]
This holds exactly for three test states (a singlet, a product state and a mixture) and two gates. The values are \(\mu=9/25=\cos^2\theta\) for \(e^{-i\theta S_{23}}\), \(\mu=1\) for \(e^{-i\theta S_{12}}\), and \(\mu=1/5\) for the generic gate. For the generic gate the squared perpendicular part of its point is \(3/5\), and \(\mu=1-\tfrac43\cdot\tfrac35\). A half-turn about an axis perpendicular to \(X_{12}\) gives \(\mu=-1/3\).

**Unbiased record.** Over the six permutations of three cells, the values of \(\mu\) are \(0,0,0,0,1,1\), with average \(1/3\). Over the 24 permutations of four cells, the average is \(1/6\). Averaging a singlet on cells \((1,2)\) over the six permutations gives one third singlet plus two thirds white noise. Its partial transpose is exactly \((I-\Phi^+)/3\).

## Scope

These results are consequences of standard quantum mechanics on this structure. They give no number that separates the model from the standard theory.

Two statements are written arguments and lie outside this program. The first is the Haar average \(1/3\) of \(\mu\) over all background-free gates. The second is that a record covariant under the continuous common gates must use projectors in the commutant. The program checks two rational gates, not the whole group.

The case of the 24 Hurwitz units as common gates is open. It is not known whether they permute some orthogonal basis.

## Replay

Use Python 3.11 or later without optimization. The standard-library program checks every identity above exactly and exits with a nonzero status if any fails.

~~~sh
run_dir=$(mktemp -d)
python3 -B verify.py > "$run_dir/background-free-records.json"
cmp expected.json "$run_dir/background-free-records.json"
~~~

[Chapter 39 background-free records](https://github.com/the-omega-institute/trureturing-books/issues/10592)
