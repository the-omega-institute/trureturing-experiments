# Momentum direction and the graph of the smeared radiation cubic

For the pressure cubic on the prescribed conformal radiation metric, the exact one-particle graph of the time-smeared divided cubic depends on the time window. With a nontrivial zero-mean test it is the \(5/2\) power domain of the free energy. With nonzero mean, the squared weights have different rates even along primitive lattice directions with the same shortest cross product. [Research issue #2179](https://github.com/the-omega-institute/trureturing-experiments/issues/2179) · [Smeared matrix law and axial limits](https://github.com/the-omega-institute/trureturing-experiments/pull/2180)

## One-particle fibers

Use the same cubic coefficient \(g_3\ne0\), torus volume \({\cal V}\), sound speed \(c=1/\sqrt3\), and real test \(f\in C_c^\infty\). Write \(K=|k|\ge1\), \(P=|p|\), \(Q=|q|\), \(q=k-p\), \(d=P+Q-K\), with \(p,q\ne 0\). The two-phonon squared weight of the closed generator on a unit input of momentum \(k\) is
\[
 B_f(k)=2\sum_{p:\,d>0}|A_{k;p,q}|^2
                   \frac{|\widehat f(cd)|^2}{c^2d^2}.
\]
The sum uses ordered pairs. Recall \(|A_{k;p,q}|\le C\sqrt{KPQ}\). When all direction cosines tend to one, \(|A|/\sqrt{KPQ}\to C_0=3|g_3|c^{3/2}/\sqrt{2{\cal V}}\), from the signed pressure vertex.

Let \(t=p\cdot k/K\) and \(\rho=|k\times p|/K\). Projection and the triangle inequality give
\[
 d\ge2\operatorname{dist}(t,[0,K]),\qquad 4\rho^2\le d(2K+d).
\]
For \(v=k\times p\ne0\), the exact identity is \(4|v|^2=d(2K+d)[K^2-(P-Q)^2]\). Thus \(d^{-2}\le K^4(2K+d)^2/(16|v|^4)\).

Write \(k=g\kappa\), where \(\kappa\) is primitive and \(g\) is the gcd of the three coordinates. Each nonempty cross-product fiber is a translate of \(\mathbb Z\kappa\), so its longitudinal spacing is \(L=K/g\). It has at most \(1+(K+D)/L\) points at \(d\le D\). Summing over unit detuning shells and using \(P,Q\le K+d\) and rapid Fourier decay, each nonzero fiber contributes at most \(C gK^9|v|^{-4}\) to \(B_f(k)\). The collinear positive gaps occur twice at each \(d=2Lm,\ m\ge1\). Their total is \(O_M(K^2L^{-M})\) for every \(M\), since \(KPQ\le K^2Lm(1+m)\) there. These estimates also hold if the test has zero mean.

The image \(k\times\mathbb Z^3\) equals \(g\Lambda_\kappa\), where \(\Lambda_\kappa=\kappa^\perp\cap\mathbb Z^3\). For \(w\in\Lambda_\kappa\), choose \(a\in\mathbb Z^3\) with \(a\cdot\kappa=1\). Then \(\kappa\times(w\times a)=w\). If \(\lambda_1\) is the shortest nonzero length of \(\Lambda_\kappa\), compare disjoint planar disks of radius \(\lambda_1/2\) about its points. Counting on dyadic annuli gives \(\sum_{0\ne w\in\Lambda_\kappa}|w|^{-4}\le C\lambda_1^{-4}\). Consequently
\[
 B_f(k)\le \frac{C K^9}{g^3\lambda_1^4}+C_M K^2L^{-M}.
\]

## Nonzero mean

A fixed-radius tube gives the uniform lower bound \(B_f(k)\ge c_fK^6\) for all sufficiently large \(K\). The solid cylinder \(K/3\le t\le2K/3,\ \rho\le2\) has volume \(4\pi K/3\). It lies in the union of unit lattice cubes whose centers lie in the cylinder inflated by \(\sqrt3/2\) in both radius and longitudinal endpoints. Hence the inflated cylinder contains at least \(4\pi K/3\) centers. At most \(g+1\le K+1\) are resonant or zero-mode points. At every remaining center, \(P,Q\asymp K\), all direction cosines tend uniformly to one, and \(0<d\le C/K\). The latter follows by rationalizing \(\sqrt{t^2+\rho^2}-t\) and the analogous term with \(K-t\). Thus the summands have \(|A|^2\ge c_1K^3\) and \(|\widehat f(cd)|/d\ge c_2 K\). The axial family \(k=N e_1\) attains order \(K^6\).

For the primitive family \(k=(2n+1,2,0)\), write \(A=2n+1\). Here \(v=(2p_z,-A p_z,j)\), where \(j=A p_y-2p_x\). For \(p_z\ne0\), the cross-product weight sum is bounded by
\[
 \sum_{h\ne0,j\in\mathbb Z}(K^2h^2+j^2)^{-2}=O(K^{-3})
\]
by comparison with the integral in \(j\). The resulting contribution to \(B_f(k)\) is \(O(K^6)\).

For a fixed odd \(j\), \(p=(k-j e_1)/2\) is its unique longitudinal representative in the central part of the segment for sufficiently large \(K\). There \(P,Q\sim K/2\) and the exact cross-product identity gives \(K^3d\to2j^2\). Other points in its fiber have exterior distance of order \(K\) or larger. For fixed even nonzero \(j\), the closest representatives have one leg of bounded length and hence contribute zero to the \(K^{-9}\) scaled norm. To see this, use \(K^2-(P-Q)^2\le 4PQ\) in the exact identity, giving an upper bound \(C K(d+2K)^2(PQ)^3|v|^{-4}\) for the unsmeared divided vertex square. The same shell estimate bounds the entire \(K^{-9}\) scaled fiber by \(C |j|^{-4}\). Summing the limits over the odd \(j\), using \(\sum_{j\text{ odd}}j^{-4}=\pi^4/48\), gives
\[
 \lim_{n\to\infty} K^{-9} B_f(2n+1,2,0)
    =\frac{3\pi^4 g_3^2 c}{256{\cal V}}|\widehat f(0)|^2 .
\]

The nearby primitive family \(k=(N,1,0)\) also has \(\lambda_1=1\) but a different rate. In this case \(v=(p_z,-Np_z,Np_y-p_x)\). Nonplanar fibers again contribute \(O(K^6)\), as do planar fibers with \(|j|>N/2\), since \(\sum_{|j|>N/2}|j|^{-4}=O(K^{-3})\). For \(1\le\ell\le N/2\), the fiber \(j=-\ell\) has its unique interior representative \(p=(\ell,0,0)\), with \(q=(N-\ell,1,0)\). The other representatives are \(p+m k\) with \(m\ne0\). Their exterior distances start at \(\ell N/K\) or \(K-\ell N/K\) and increase in steps of \(K\) on the corresponding side. The positive gaps there are bounded below by twice those distances, so rapid decay and \(|A|^2\le CK^3(1+d)^2\) bound the total exterior contribution by \(O(K^3)\). The \(j=\ell\) branch repeats the interior contribution by exchange of \(p,q\). Put \(b(x)=\sqrt{x^2+1}-x\). Uniformly over the interior range,
\[
 d=b(N-\ell)-b(N)
     =\frac{\ell}{2N(N-\ell)}\bigl(1+O(N^{-2})\bigr).
\]
This follows by integrating \(-b'(x)=(2x^2)^{-1}(1+O(x^{-2}))\). The vertex square equals \(C_0^2N\ell(N-\ell)(1+O(N^{-2}))\) and \(|\widehat f(cd)|^2=|\widehat f(0)|^2+O(N^{-1})\). After both signs and the ordered-pair factor, the leading sum is \(16C_0^2 c^{-2}|\widehat f(0)|^2 N^6\sum_{\ell\le N/2}(1-\ell/N)^3/\ell\). The difference of this harmonic sum from \(\log N\) is bounded. As \(K=N+O(N^{-1})\),
\[
 B_f(N,1,0)=\frac{72g_3^2 c}{{\cal V}}|\widehat f(0)|^2 K^6\log K+O(K^6).
\]
The longitudinal residue in a short cross-product fiber decides whether it produces a central split or approaches an endpoint.

## Zero mean

Let \(F\in C_c^\infty\) be the primitive of \(f\). Then \(|\widehat f(cd)|/(cd)=|\widehat F(cd)|\). For \(d\le D\), the inflated-cylinder cube count from the same longitudinal and transverse inequalities is bounded by
\[
 C(K+D+1)(1+\sqrt{D(2K+D)})^2\le C K^2(1+D)^3 .
\]
This proves \(B_f(k)\le C K^5\) after summing shells. The limit is uniform in the direction of \(k\). To show it, use \(x=t/K\) and \(y=p_\perp/\sqrt K\) in orthogonal transverse coordinates. The transformed lattice cells have volume \(K^{-2}\) and diameter at most \(\sqrt3/\sqrt K\), independently of the axis. On a compact interior \(\varepsilon\le x\le1-\varepsilon,\ |y|\le L_0\),
\[
 d\longrightarrow \frac{|y|^2}{2x(1-x)},\qquad
 K^{-3}|A|^2\longrightarrow C_0^2 x(1-x)
\]
uniformly. After scaling by \(K^{-5}\), the omitted resonant line has weight \(O(K^{-1})\). To bound the endpoint and exterior part of the scaled sum at \(d\le D\), use the same inflated-cylinder count with tube lengths \(O(\varepsilon K+D+1)\). Shell weights then bound the total by \(C(\varepsilon+K^{-1})\). For \(L_0\ge1\), the region \(|y|>L_0\) implies \(d\ge c_0 L_0\) for a fixed \(c_0>0\), yielding a uniform negligible tail by rapid decay. This justifies the Riemann limit over the entire scaled region. Radial integration in \(y\) and \(\int_0^1 x^2(1-x)^2dx=1/30\) yield the same constant as on the axis,
\[
 \lim_{|k|\to\infty} K^{-5}B_f(k)
      =\frac{3\pi g_3^2c^2}{5{\cal V}}\int_0^\infty|\widehat F(s)|^2\,ds.
\]

## Closed domain on the one-phonon sector

The two-phonon outputs from different \(k\)'s are orthogonal by total momentum. The remaining component on a one-phonon input is triple creation. If \(\Phi=G_f\Omega\in{\cal H}_3\) is the vacuum output, this component is \(2 S_4(\Phi\otimes\psi)\), where \(S_4\) is the orthogonal bosonic symmetrizer. It is bounded by \(2\|\Phi\|\|\psi\|\). Consequently finite-input truncations show that \(\sum_k B_f(k)|\psi(k)|^2<\infty\) suffices for membership in \(D(\overline{G_f})\). Conversely, symmetry against every finite two-phonon occupation vector fixes the two-phonon coordinates of \(\overline{G_f}\psi\) to those of the same orthogonal-fiber map. Square summability of that projection proves the condition is necessary, even if the sequence approximating \(\psi\) uses several particle sectors.

On the one-particle sector the powers of \(1+H_0\) have squared weights \((1+cK)^{2a}\). For nontrivial zero-mean \(f\), the uniform positive limit gives exact equality of the closed domain with \(D((1+H_0)^{5/2})\) there. For nonzero mean the sharp inclusions on this sector are
\[
 D((1+H_0)^{9/2})\ \subsetneq\
 D(\overline{G_f})\cap{\cal H}_1\ \subsetneq\
 D((1+H_0)^3).
\]
The first strict inclusion uses the axial sequence and the second uses \(k=(2n+1,2,0)\). For example on the axial sequence \(N=2^j\), amplitudes \(N^{-3}/j\) have finite \(G_f\) graph norm but infinite \(9/2\) energy-power norm. On the latter primitive sequence with \(n=2^j\), amplitudes \(K^{-3}/j\) have the opposite membership for the right inclusion. The many-particle graph and nonlinear metric coupling are separate open problems.

## Replay

    python3 -B ch39-radiation-directional-graph.py

The replay uses NumPy with Gaussian Fourier controls. On the primitive family at \(n=1024\) it enumerates the full region with mismatch up to \(8\), over 30 million unordered pairs, and obtains \(B_f(k)/K^9=0.015064048997\) against \(0.0150640620\). It checks six fixed odd fibers, even endpoint controls, coordinate sums on small ellipsoids, and cutoff stability. For the zero-mean window, the scaled axial and both oblique controls are within \(0.17\%\) of the common predicted limit.

For \(k=(N,1,0)\), the replay isolates the finite harmonic sum and also compares the full detuning ellipsoids at \(N=257\) and \(N=2049\). The slope of the squared weight divided by \(K^6\) against \(\log N\) is \(0.94790371\), against the predicted \(0.95015359\).
