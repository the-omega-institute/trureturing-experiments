# Two equally frequent orthogonal triples separate at sixth order

Sample the positive zeta-zero ordinates with multiplicity and let the height cutoff tend to infinity. Fix a real starting ray for the repeated depth-two, six-prime bilateral gate. Call an ordinate a robust success at radius $A\ge0$ if the triple stays pairwise orthogonal for every displacement $|t|\le A$ of that ordinate. Keep the zero initial phases and the rule assigning positive signs at cosine ties. [Six-prime model](zero-clock-orthogonal-support.md)

Consider the integer rays $x_+=[1,0,2,2]$ and $x_-=[1,2,2,-3]$. Each has nominal limiting success frequency $1/128$. Write $P_+(A)$ and $P_-(A)$ for their respective robust success frequencies. For $0\le A\le \pi/(8\log13)$ their exact difference is
$$
P_+(A)-P_-(A)=\frac{A^6}{\pi^6}\prod_{p\in\{2,3,5,7,11,13\}}\log p .
$$
The value and the first five right derivatives agree at zero. The sixth right derivatives differ by $720\prod_p\log p/\pi^6$. This concerns the fraction of successful individual ordinates counted in increasing height. A design that preselects and reweights some ordinates poses a different sampling question. [Isolating ray certificates](https://github.com/the-omega-institute/trureturing-experiments/blob/449f8d2bffb3d6bed674302293206ba0903c6f3e/experiments/ch39-omega-research/replay/native-axis-order/OmegaActiveGateFlip.lean)

**Fixed second signs.** An active address determines a pair $S,T$ of sign vertices modulo simultaneous reversal. Its parity $\sigma$ is the product of the six signs in $S,T$. Given a second sign triple $s$, the active first triples are $s$ and the three triples with two signs changed. For $s=(a,b,c)$ and second rotor times first rotor, the normalized imaginary vertices are
$$
(-a,-b,-c),\quad(a,ac,-ab),\quad(-bc,b,ab),\quad(bc,-ac,c).
$$
All four have sign product $-abc$. For either value of $abc$ these are precisely the four vertices of that sign product. On the two sides the two minus signs cancel. At fixed second signs, each of the 16 projective classes whose parity agrees with their six-sign product appears once among the 64 choices of first signs. Choosing the orientation of $S$ to match its specified three-sign product uniquely fixes the orientation of $T$. The two isolated classes of $x_+,x_-$ have parity $+1,-1$. The strict OmegaMath root `count_first_signs` certifies the one-sided multiplicity using integer Hamilton multiplication. The two corresponding isolation roots certify the stated rays. The [fresh-kernel replay](https://github.com/the-omega-institute/trureturing-experiments/blob/449f8d2bffb3d6bed674302293206ba0903c6f3e/experiments/ch39-omega-research/replay/native-axis-order/ReplayActiveGateFlip.lean) checks six roots and 153 transitive declarations with zero axioms.

**All radii.** For one prescribed fundamental sign at prime $p$, write $(y)_+=\max(y,0)$ and put
$$
u_p=\left(\frac14-\frac{A\log p}{\pi}\right)_+,\qquad
v_p=\left(\frac14-\frac{2A\log p}{\pi}\right)_+ .
$$
A positive doubled sign has one arc of length $\pi/2$; eroding both ends by $A\log p$ gives Haar mass $u_p$. A negative doubled sign has two arcs of length $\pi/4$, giving mass $v_p$. At a nominally active address a single sign flip always makes the address inactive. For almost every initial phase vector no two cuts along the displacement line coincide, and the endpoints are outside the finitely many boundary hyperplanes. Robust success for either isolating ray therefore amounts, up to a Haar-null set, to remaining in its nominal address. For actual positive heights the cuts for different primes cannot coincide because their logarithms have irrational ratio. Counting all second-sign patterns of parity $\sigma$ now gives
$$
P_\sigma(A)=\frac12\left(\prod_p(u_p+v_p)+\sigma\prod_p(u_p-v_p)\right).
$$
The boundary of this finite union of boxes has Haar measure zero. Weyl's criterion, applied with the book's critical-line theorem and the fixed-frequency Landau zero sum, transfers these masses to limiting frequencies of the actual zero ordinates. At zero this gives $1/128$ per isolated class. Up to the first cutoff all $u_p-v_p=A\log p/\pi$, yielding the sixth-order difference above. At and above $\pi/(4\log13)$ both limiting frequencies vanish. At the cutoff an individual ordinate could still succeed at an exact prime-13 center. Above the cutoff every active node crosses an isolated cut. [Critical-line declaration](https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/D5/S3/Zeros/GRH.lean#L18) · [Fixed-frequency zero sums](https://arxiv.org/abs/math/0405459)
