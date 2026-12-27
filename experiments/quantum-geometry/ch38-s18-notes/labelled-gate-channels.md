# What a gate label can reveal about one or two orthogonal measurements

Section 38.18.3 asks what an observer keeps when the 64 two-sided gates act on a spin and the gate label is partly or fully erased. This note proves the counts for one Hopf axis, the recovery of a hidden fibre axis, the step-count readings, and the distances between the channels that follow one or two orthogonal weak measurements with a gate label. The program `labelled-gate-channels.py` checks every finite statement with exact fractions.

## 1. Gates and the fibres of one Hopf axis

The gates are $G(q)=aq\bar b$, with $a,b$ among the eight units $u_s=(1+s_1i+s_2j+s_3k)/2$. Write $R_s$ for the rotation $v\mapsto u_sv\bar u_s$ of the imaginary quaternions. Its matrix shows $R_si=s_3j$ if $s_1s_2s_3=1$ and $R_si=-s_2k$ otherwise. So every $R_s$ sends the line of $i$ to one of the two other coordinate lines, and in the same way the line of $j$ or $k$ to one of the two others, with probability $\frac12$ each.

Let $h_w(q)=qw\bar q$. Then
$$h_i(G(q))=aq\bar bib\bar q\bar a=a\,h_{\bar bib}(q)\,\bar a .$$
If $\bar bib=\pm i$, two inputs with the same $h_i$ keep equal outputs. If $w=\bar bib$ is perpendicular to $i$, the inputs $1$ and $i$ have $h_i=i$, but $h_w(1)=w$ and $h_w(i)=iw\bar i=-w$. Their outputs are antipodal. One gate always has $w\perp i$. Among the $64^2$ ordered pairs, $w=\bar b_1\bar b_2ib_2b_1$ is $\pm i$ for exactly 2048. For the input $q=1$ the 64 gates give 23 different signed quaternions, 12 up to sign. For the probe $(1,2,4,8)/\sqrt{85}$ they give 64 different outputs, with the least squared distance $7/85$. The program checks these counts.

## 2. A hidden fibre axis

Fix a word that can be repeated. Its gate is $q\mapsto aq\bar b$ with units $a,b$. Two reference lifts $q$ and $qi$ have the relative quaternion $\overline{aq\bar b}\,aqi\bar b=bi\bar b=\pm e_J$, where $J$ is the coordinate line that the rotation $P=R_b$ assigns to $i$. Along a unit axis $n$ the reading is $n_J^2$.

**Spacing.** If the three squared components of $n$ are sorted as $a\le b\le c$ with neighbouring gaps at least $g$, then $1=a+b+c\ge3a+3g$, so $g\le\frac13$. The values $0,\frac13,\frac23$ attain this. If the reference lifts are $q$ and $qe^{i\varphi}$, the relative quaternion is $\cos\varphi\pm\sin\varphi\,e_J$ and the readings are $\cos^2\varphi+\sin^2\varphi\,n_J^2$, so the spacing is multiplied by $\sin^2\varphi$. An error of less than $\frac16$ is decoded by the nearest value, and at the error $\frac16$ two neighbouring values share a midpoint.

**The data.** Let $D=(d_0,v)$ be the relative quaternion of the two signal lifts before the word. After the word its imaginary part is $Pv$, and since $P^{\mathsf T}e_J=\pm i$,
$$d_0^2+(Pv)_J^2=d_0^2+v_i^2 .$$
This is the tangent fidelity of the two signals. It does not depend on the fibre phases of the lifts: multiplying $D$ on the left or right by $e^{i\psi}$ preserves the plane spanned by $1,i$, and $d_0^2+d_1^2$ is the squared length of the component of $D$ in that plane. An average over words that does not record $J$ mixes the three lines.

## 3. One step or two

Each step uses one of the eight right trigrams uniformly and independently, and both depths have the prior $\frac12$. By section 1 the line of $i$ goes to the lines $(i,j,k)$ with the probabilities $(0,\frac12,\frac12)$ after one step and $(\frac12,\frac14,\frac14)$ after two. If $J$ is read exactly, guessing two steps on the line $i$ and one step otherwise succeeds with probability $\frac12\cdot1+\frac12\cdot\frac12=\frac34$, which is the best decision.

If only one singlet test is made on the two reference qubits, it clicks with probability $(1-F)/2$. With $x=n_i^2$ the mean fidelities are $(1-x)/2$ for one step and $(1+x)/4$ for two. The click probabilities differ by $(3x-1)/8$, so the best decision on the binary outcome succeeds with probability $\frac12+|3x-1|/16$. With the spacing $\frac13$ this is $\frac9{16}$ for $x=\frac23$ (and also for $x=0$).

## 4. Labelled channels after one or two weak measurements

An unbiased binary Lüders measurement of strength $\eta$ along an axis keeps the Bloch component along the axis and multiplies the perpendicular ones by $\lambda=\sqrt{1-\eta^2}$, when the outcome is not read. Route 1 measures along $i$, route 2 along $i$ and then $j$:
$$\operatorname{diag}(1,\lambda,\lambda)-\operatorname{diag}(\lambda,\lambda,\lambda^2)=(1-\lambda)\operatorname{diag}(1,0,\lambda)=:\Delta .$$
Then a uniform gate acts, and only the right trigram $s$ acts on the probe. A reader reports $t=\pm1$, and $f(s)=\mathbb E[t\mid s]\in[-1,1]$ is its mean given the right trigram. All distances are diamond norms of differences of the labelled channels, not halved.

**Lemma 1.** $\mathbb E_sR_s=0$. The labelled channels of the two routes differ by $\frac t2\Psi$ in the block of the label $t$, where $\Psi$ is the map of the Bloch vectors with the matrix $Y=\mathbb E[f(s)R_s]\,\Delta$, and $\Psi(I)=0$. The distance is the largest singular value of $Y$.

*Proof.* The program verifies $\mathbb E_sR_s=0$. With $\Pr(t\mid s)=(1+tf(s))/2$ the block of $t$ is $\mathbb E[\frac{1+tf}2R_s]$ applied to the measured states, and the term with 1 is the same for both routes. For an input $r$ the two blocks have the trace norm $\frac12|Yr|$ each, which gives $\|Y\|$ at the best pure input. After rotations of input and output, $Y=\operatorname{diag}(a,b,0)$ with $a\ge|b|$, because $\Delta$ has rank at most 2. This map is $\sum_kc_k\sigma_k\cdot\sigma_k$ with $c=(a+b,a-b,-a+b,-a-b)/4$, and $\sum|c_k|=a$. So an ancilla does not help. $\square$

Without a label, $f=0$ and both routes give the completely mixed state. Given $t$, the mean rotation is $\mathbb E[(1+ts_1v)R_s]=tv\,\mathbb E[s_1R_s]$, and $\mathbb E[s_1R_s]r=\frac12\,i\times r$.

**Flip law.** For $f=vs_1$ the matrix $Y$ has one column: $Yk=-\frac v2\lambda(1-\lambda)j$. The distance is $v\lambda(1-\lambda)/2$, attained by preparing $+k$ and measuring $j$ with the sign $t$. For two pointer addresses $x_0\pm d$ whose readings have the means $\pm\sin(\gamma d)$, one has $v=|\sin(\gamma d)|$. For $0<\lambda<1$ the distance vanishes only for $\gamma d\in\pi\mathbb Z$.

**Only the overall accuracy.** Let $p=\Pr(t=s_1)=(1+v)/2$ and $b=\mathbb E[fs_2s_3]$. Since $s_1$ and $s_2s_3$ are independent fair signs, $v+b=\mathbb E[f(s_1+s_2s_3)]\le\mathbb E|s_1+s_2s_3|=1$. The $(j,k)$ entry of $R_s$ is $(s_2s_3-s_1)/2$. So preparing $+k$ and measuring $j$ times $t$ shows the difference $\lambda(1-\lambda)(b-v)/2$, whose absolute value is at least $\lambda(1-\lambda)(2v-1)/2$. Hence every reader with accuracy $p$ has a distance of at least $\lambda(1-\lambda)\max(4p-3,0)/2$. The reader $f=vs_1+\min(v,1-v)s_2s_3$ is legal and attains it. For $p=\frac34$ the reader $f=(s_1+s_2s_3)/2$ makes both routes equal.

For $p=\frac78$ the flip probabilities $(1-s_1f(s))/2$ are non-negative and add up to $8(1-p)=1$. So the readers form a simplex whose vertices flip the label at one right trigram. The distance is a convex function of $f$, so its maximum is at a vertex: $0.1005192616\ldots$ for $\lambda=\frac45$. Mixing the reader of the least distance $\frac1{25}$ with one of the greatest keeps $p$ and moves the distance continuously, so every value in between occurs. The flip law gives $\frac3{50}$.

**Two parity groups.** Let $p_-=\Pr(t=x\mid xyz=-1)$, with $s=(x,y,z)$. On the class $xyz=1$ one has $s_2s_3=s_1$, on the other class $s_2s_3=-s_1$. So the test above shows $-\lambda(1-\lambda)(p_--\frac12)$, and every reader has a distance of at least $\lambda(1-\lambda)|p_--\frac12|$. The reader $f=x(2p_\pm-1)$ on the two classes attains it. For $p=\frac78$ and $p_-=1$ this is $\frac2{25}$.

## 5. Four calibrations

Put $A=\mathbb E[t(xy+z)]$, $B=\mathbb E[t(xz-y)]$, $C=\mathbb E[t(xz+y)]$, $D=\mathbb E[t(yz-x)]$. The program verifies for all 256 readers with values $\pm1$, and hence by linearity for all readers,
$$Y=\frac{1-\lambda}2\begin{pmatrix}0&\lambda C\\A&\lambda D\\B&0\end{pmatrix}$$
on the inputs $i,k$, while $Yj=0$. For $0<\lambda<1$ the routes agree if and only if $A=B=C=D=0$.

*Realisable values.* On the class $xyz=1$, $z=xy$ and $y=xz$, so $A=\frac12\mathbb E[2fz\mid+]=\mathbb E[fz\mid+]$ and $C=\mathbb E[fy\mid+]$, while the other two scores vanish there. On the other class $B=-\mathbb E[fy\mid-]$ and $D=-\mathbb E[fx\mid-]$. In each class the two signs are independent and fair, so $|A|+|C|\le1$ and $|B|+|D|\le1$. The reader $f=Az+Cy$ on the first class and $f=-By-Dx$ on the second realises every such quadruple.

*Fewer than four averages.* The four scores are orthogonal on the eight trigrams, so $f\mapsto(A,B,C,D)$ has rank 4 and its kernel in $\mathbb R^8$ has dimension 4. A linear average $\mathbb E[g(s,t)]$ is a constant plus $\mathbb E[f(s)h(s)]$. Three of them have a common kernel of dimension at least 5, so it contains a direction $u$ on which $(A,B,C,D)$ does not vanish. The reader $\varepsilon u$ with small $\varepsilon$ is legal, has the same averages as the fair reader $f=0$, and differs from it.

*Finite precision.* For $|A|,\dots,|D|\le e$ the largest singular value is at most that of the matrix with all four entries equal to $e$, because the norm of a matrix is at most the norm of its entrywise absolute value and grows with non-negative entries. This gives
$$\frac{1-\lambda}2\,e\sqrt{1+\lambda^2+\sqrt{(1-\lambda^2)^2+\lambda^2}},$$
attained for $e\le\frac12$ because $2e\le1$ keeps the point in both diamonds. For $\lambda=\frac45$ the factor of $e$ is $0.1586590208\ldots$ and the value at $e=\frac12$ is $0.0793295\ldots$

*Three adaptive queries.* Restrict to the readers of the realising family, on which every linear average is affine in $(A,B,C,D)$. A deterministic strategy asks at most three queries on the fair record, so the readers with the same three answers contain a line through the origin. Following it to the boundary of the product of the two diamonds gives $|A|+|C|=1$ or $|B|+|D|=1$, and these readers give the same record. The norm of the matrix is at least each entry, and $\max(u,\lambda w)\ge\lambda/(1+\lambda)$ for $u+w=1$, so some reader with the fair record has a distance of at least $\lambda(1-\lambda)/(2(1+\lambda))$. Conversely the queries $B$, $D$ and $A-\lambda C$ force $B=D=0$, $A=\lambda C$ on the fair record. Then the singular values are $|A|=\lambda|C|$, and $|A|+|C|\le1$ gives the same bound, attained at $A=\lambda/(1+\lambda)$, $C=1/(1+\lambda)$. For $\lambda=\frac45$ the value is $\frac2{45}$. A fourth query of $C$ removes the remaining direction.

## 6. One or two recorded bits

Now the record is any function of the full gate address. The case of no record gives 0. With two bits that record the signed direction $R_si\in\{\pm j,\pm k\}$, an input along $i$ gives in each of the four blocks the polarisation difference $(1-\lambda)R_si$ with weight $\frac14$, so the distance is $1-\lambda$. This is the largest possible value: the labelled channel is the pre-gate channel followed by a fixed channel that does not depend on the route, so its distance is at most $\|\Delta\|=1-\lambda$.

With one bit $f(s)\in\{-1,1\}$ put $A=\sum_sf(s)R_si$ and $B=\sum_sf(s)R_sk$. For all 256 labels the program finds 17 different Gram matrices of $[A\ B]$, and each is at most $32I$. Hence $\|\frac18[A\ \lambda B]\|\le\frac1{\sqrt2}$ and the distance is at most $(1-\lambda)/\sqrt2$. Labels that depend on the left trigram or are random have conditional means in $[-1,1]$, which are convex combinations of the 256 labels. The sign of the projection of $R_si$ on $j+k$ attains the bound. Another way to see it: $\mathbb E[(R_sw)(R_sw)^{\mathsf T}]=\frac12\operatorname{diag}(z^2,x^2+z^2,x^2)$ for $w=(x,0,z)$, so $|\mathbb E[f\,n\cdot R_sw]|\le|w|/\sqrt2$ by Cauchy-Schwarz. Hard-wiring the first right line gives $\lambda(1-\lambda)/2$. With equal priors a single trial succeeds with probability $\frac12+D/4$.

## 7. Two copies without labels

Prepare two independent copies of $+i$. With probability $q$ the second copy uses the same gate, otherwise a new one. A new gate gives $I/4$. A repeated gate adds $t^2(\sigma_j\otimes\sigma_j+\sigma_k\otimes\sigma_k)/8$, with $t=1$ for one measurement and $t=\lambda$ for two, because the output axis $R_si$ is uniform on $\pm j,\pm k$. The operator $\sigma_j\otimes\sigma_j+\sigma_k\otimes\sigma_k$ has the eigenvalues $2,0,0,-2$. So the two states differ in trace norm by $q(1-\lambda^2)/2$, and the best joint measurement succeeds with probability $\frac12+q(1-\lambda^2)/8$. Measuring both copies along $j$ attains it, since the product of the two signs has the mean $q/2$ for one measurement and $q\lambda^2/2$ for two. For $\lambda=\frac45$ and $q=\frac35$ the success is $\frac{527}{1000}$.

First posted as discussion comments on the book repository.
