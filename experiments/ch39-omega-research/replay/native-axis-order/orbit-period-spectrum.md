# Orthogonal starts, exact returns and orientation

Let $F(x)=Lx\bar R$ for unit real quaternions $L,R$. Fix a unit $x$ with $h_1=h_2=0$, where $h_n=\langle x,F^nx\rangle$. The successive vectors $x,Fx,F^2x$ are orthonormal. Put $t=h_3$. The third-overlap identity gives $t=4ab$ and $a^2+b^2=1/2$ for $a=\operatorname{Re}L$, $b=\operatorname{Re}R$. Every $t\in[-1,1]$ occurs. [Third overlap and existence criterion](arbitrary-starting-ray-counts.md)

## Reconstructing every overlap

Complete $(x,Fx,F^2x)$ to a positively oriented orthonormal basis $(e_0,e_1,e_2,e_3)$. Since $F^3x$ is orthogonal to $e_1,e_2$, write $F^3x=t e_0+s e_3$, where $t^2+s^2=1$. The fourth column is forced by orthogonality and determinant one. In this basis,
$$
F=\begin{pmatrix}
0&0&t&-s\\
1&0&0&0\\
0&1&0&0\\
0&0&s&t
\end{pmatrix},\qquad
\det(zI-F)=z^4-tz^3-tz+1.
$$
Thus all inner products along the orbit follow from
$$
h_0=1,\quad h_1=h_2=0,\quad h_3=t,\qquad
h_{n+4}=t(h_{n+3}+h_{n+1})-h_n.
$$
Any two pairs $(F,x)$ with the same $(t,s)$ are conjugate by an orientation-preserving isometry carrying one marked starting vector to the other. A reflection changes the sign of $s$ and preserves every inner product. Indeed $s=\det(x,Fx,F^2x,F^3x)$. For $|t|<1$ its two signs distinguish exactly two oriented conjugacy classes at fixed $t$. The Gram readings at **all** lags coincide on this pair. For $|t|=1$ there is one oriented class at each signed endpoint. Changing the chosen lift of the projective gate from $F$ to $-F$ takes $t$ to $-t$ and preserves $s$, since the four columns acquire a product of signs $(-1)^{0+1+2+3}=1$. Thus the full absolute overlap stream classifies the marked projective gate up to a possibly orientation-reversing isometry. The sign of $s$, when nonzero, supplies exactly the missing oriented information.

## Which rays repeat exactly?

A positive projective period means $F^nx=\varepsilon x$ for some $\varepsilon=\pm1$. Then $F^n$ acts by the same sign on the first three orthonormal iterates. On their orthogonal complement its sign is also $\varepsilon$, because $\det F^n=1$. Thus $F^n=\varepsilon I$. Evaluating $L^ny\overline{R^n}=\varepsilon y$ first at $y=1$ and then at arbitrary $y$ shows $L^n=\varepsilon R^n$ and $R^n$ commutes with every quaternion. Both powers are real scalar units.

Choose $\alpha,\beta\in[0,\pi]$ with $\cos\alpha=a$ and $\cos\beta=b$. A scalar rotor power implies $\alpha,\beta\in\pi\mathbb Q$. Write $\xi=e^{2i\alpha}$, $\eta=e^{2i\beta}$. On the given circle the roots of unity satisfy
$$
(\xi+\xi^{-1})+(\eta+\eta^{-1})=-2.
$$
Every embedding of their common cyclotomic field sends each parenthesis to a real number in $[-2,2]$. The sum forces both images into $[-2,0]$. If $\xi$ has order $m$, an embedding sends it to $e^{2\pi i/m}$. Indeed automorphisms of the cyclotomic field of order $\operatorname{lcm}(m,\operatorname{ord}\eta)$ act by unit powers, and reduction onto the unit group modulo $m$ is surjective. Hence $\cos(2\pi/m)\le0$, so $m\in\{2,3,4\}$. The same bound applies to $\eta$. The possible traces are $-2,-1,0$. Their sum leaves the ordered primitive-order pairs $(2,4),(3,3),(4,2)$. [Cyclotomic Galois action](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/Cyclotomic/Gal.lean#L69-L83)

It follows that $(a^2,b^2)$ is $(0,1/2),(1/4,1/4)$ or $(1/2,0)$. In the middle case $t=\pm1$ gives $F^3x=t x$. The other two give $t=0$, four orthonormal iterates and $F^4x=-x$. The preceding orthogonality excludes any smaller positive projective period in both cases. Thus the only exact projective periods are three and four, and exact repetition occurs precisely for $t\in\{-1,0,1\}$. The classification concerns initial vectors satisfying both orthogonality tests.

## Rational third overlaps

Take a reduced fraction $t=p/q$ with $q>1$. The first higher overlaps are $h_3=t$, $h_4=t^2-1$, $h_5=t^3-t$ and $h_6=t^4$. For $j\ge3$ define $B_j=q^{j-2}h_j$. The recurrence becomes
$$
B_{j+4}=p B_{j+3}+p q^2 B_{j+1}-q^4 B_j .
$$
The four initial numerators equal $p^{j-2}$ modulo $q^2$. Induction propagates this congruence to every $j\ge3$. As $p,q$ are coprime, the reduced denominator of $h_j$ is **exactly** $q^{j-2}$. Every such overlap excludes $0,1,-1$. In particular an exact test can distinguish all these lags by their denominators.

For an explicit rational unit gate take $x=1$, $L=(1,1,-7,-7)/10$ and $R=(7,-7,1,-1)/10$. The unscaled vectors are perpendicular with squared norms 100, and their scalar squares sum to 50. Thus the first two overlaps vanish and $h_3=7/25$. The reduced denominators from lag three onward are $25,25^2,25^3,\ldots$. In the oriented normal form the two possible signed transverse entries are $\pm24/25$.

## Verification

The strict OmegaMath proof establishes three results. The first clears denominators in the frame matrix and proves its characteristic recurrence on every integer vector. Its constant coefficient before imposing $p^2+s^2=q^2$ is $(p^2+s^2)q^2$. The second proves for all integers $p,q$ and all $k\ge0$ that the integer recurrence numerator $B_{k+6}$ has the form $p^{k+4}+q^2E_k$ with an explicit integer $E_k$. The third checks the perpendicularity, norms and scalar-square condition of the rational rotor example. The three roots replay with 201 transitive declarations and zero axioms. The orientation classification, universal cyclotomic bound, transfer to normalized real orbits and reduced-denominator inference are mathematical arguments above. [Strict integer proof](OmegaOrbitDenominators.lean) · [Fresh-kernel replay](ReplayOrbitDenominators.lean)

The independent Python program compares the exact rational quaternion orbit and both oriented frame matrices through lag 64. It also tests all 89,440 ordered root pairs over common orders 1 through 64 by polynomial reduction modulo the corresponding cyclotomic polynomials. Run it with Python 3.12 or later. [Exact rational and cyclotomic checks](orbit-period-spectrum.py)

For strict replay use the pinned Lean 4.35.0 libraries, with the shell variables from the neighboring proof instructions. [Library pin and build instructions](arbitrary-starting-ray-counts.md)

~~~sh
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaHurwitzTransitions.olean" "$PROOF_DIR/OmegaHurwitzTransitions.lean"
LEAN_PATH="$result_dir:$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaOrbitDenominators.olean" "$PROOF_DIR/OmegaOrbitDenominators.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplayOrbitDenominators.lean" "$result_dir:$strict_lib"
~~~
