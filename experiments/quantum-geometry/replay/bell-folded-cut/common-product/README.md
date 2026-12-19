# Common-product Bell calibration

**MODEL.** On the common matched pre-readout cut, assume $`X_\pm=wH_\pm(a)\otimes K`$ with the same selected mass $`w\ge35739/260000`$, mixing $`a\in[1/25,3/50]`$, and normalized $`TC`$ state $`K`$. Let $`P_0=P_{\Phi^+}^{SR}`$, $`Q_0=I-P_0`$, $`P=P_0\otimes I_{TC}`$, and let $`E`$ be the same positive contraction for the two tests and production. Take $`H_+=(1-a)P_0+a\tau`$, $`H_-=(1-a)Q_0/3+a\tau`$, where $`\tau=\operatorname{diag}(3/8,1/4,1/4,1/8)`$ in the computational basis. Assume simultaneous absolute wrong-weight caps $`e_+=\operatorname{Tr}[(I-E)X_+]\le2811/500000`$ and $`e_-=\operatorname{Tr}(EX_-)\le3/1600`$, per upstream-accepted assigned trial. These upper endpoints come from the synthetic R347 fixture.

In the $`\Phi^+,\Phi^-,\Psi^+,\Psi^-`$ basis, $`\tau=I/4+(|\Phi^+\rangle\langle\Phi^-|+|\Phi^-\rangle\langle\Phi^+|)/8`$. Let $`F=\operatorname{Tr}_{TC}[(I\otimes K^{1/2})E(I\otimes K^{1/2})]`$, so $`0\preceq F\preceq I`$. Put $`x=1-F_{\Phi^+,\Phi^+}`$, $`y=\operatorname{Tr}(Q_0F)`$, $`z=\Re F_{\Phi^+,\Phi^-}`$. Then
$$
 e_+/w=3a/4+(1-3a/4)x-ay/4-az/4,\qquad
 e_-/w=a/4-ax/4+(1/3-a/12)y+az/4 .
$$
For fixed $`w,a,K`$, the exact constraints on these aggregate variables are $`0\le x\le1`$, $`y=y_e+y_o`$ with $`0\le y_e\le1`$, $`0\le y_o\le2`$, $`z^2\le\min\{(1-x)y_e,x(1-y_e)\}`$, and the two caps above. The $`2\times2`$ determinants of $`F`$ and $`I-F`$ give the inequalities. Conversely take an even Bell block with entries $`1-x,y_e,z`$, odd diagonal $`y_o/2`$ on each ray, and $`E=F\otimes I`$.

Adding the wrong weights gives $`a+(1-a)(x+y/3)`$ after division by $`w`$, hence $`x+y/3\le C=2887/190608`$ by the smallest $`w,a`$. The determinants also give $`|z|\le\sqrt{x}\le4x+1/16`$. Substitution gives lower bounds $`x+a(47/64-7x/4-y/4)`$ and $`y/3+a(15/64-5x/4-y/12)`$ for the two normalized wrong weights. Both coefficients of $`a`$ are positive on $`x+y/3\le C`$. Using $`a=1/25`$ and $`w=35739/260000`$ yields the rational polygon
$$
 x,y\ge0,\qquad x+y/3\le C,\qquad
 93x-y\le219673/190608,\qquad -5x+33y\le81305/190608 .
$$

For the full #3650 diagonal box and $`\|B\|\le\epsilon\le47/1000`$, put $`k=439/6250`$, $`b=17/200`$, and $`m=(k+b-\sqrt{(k-b)^2+4\epsilon^2})/2`$. The landed floor $`K\succeq mI`$ gives $`P(I-E)P\preceq(x/m)P`$ and $`(I-P)E(I-P)\preceq(y/m)(I-P)`$ by positive trace pairing. In a two-ray compression, write the diagonal of $`E-P`$ as $`(-p,r)`$ and the off-diagonal entry as $`c`$. Positivity of $`E,I-E`$ gives $`pr+|c|^2\le\min(p,r)`$. The resulting sufficient norm test at $`0<d\le1`$ is
$$
 m d^2\ge \min(x,y)+d|x-y|.
$$
Any Rayleigh vector lies in such a two-sector compression or in a single sector. The test is affine in $`x,y`$ on each side of $`x=y`$, so it suffices to check the polygon vertices and the intersection of $`x=y`$ with its upper boundary at $`(2887/254144,2887/254144)`$. The vertex $`(x_*,y_*)=(51127/4955808,23935/1651936)`$ maximizes the right side for $`1/3\le d\le1`$, as verified at the two endpoints by rational substitution. Its positive test root lies in this interval for every $`0\le\epsilon\le47/1000`$.

Write $`D(A,C)=(A-C+\sqrt{(A-C)^2+4C})/2`$ for $`A\ge C`$. The bound over the whole interval is $`D(y_*/m,x_*/m)^2`$. It increases with the coherence cap. At $`47/1000`$ it lies strictly between $`0.434975`$ and $`0.434976`$, giving a uniform guarantee $`\|E-P\|^2<0.435`$. A short all-rational version gives $`<7/16`$ using $`m\ge3/100`$, $`\sqrt{7/16}<2/3`$, and the two positive margins
$$
 (k-3/100)(b-3/100)-(47/1000)^2=21/5000000,\qquad
 (7/16)(3/100)-x_*-(2/3)(y_*-x_*)=19897/743371200 .
$$
At $`1/200`$ the polygon bound lies in $`(0.175605,0.175606)`$. The polygon is an outer approximation to the aggregate constraints. The detector step uses only its diagonal bounds.

For a feasible detector at either endpoint, take $`w=35739/260000,\ a=1/25`$ and the #3650 weak-ray $`K`$ attaining $`m`$ at the chosen cap. On $`\Phi^+`$ and $`\Psi^+`$ tensored with a minimizing $`TC`$ eigenvector use the effect block with diagonal $`(1-p,r)`$ and off-diagonal $`\sqrt{p(1-r)}`$, and use $`E=P`$ elsewhere. Choose $`p=(216421/19060800)/m`$ and $`r=(72279/6353600)/m`$, so $`0<p<r<1`$. The determinants of $`E,I-E`$ on the plane are $`r-p,0`$. Here $`z=0`$, and both absolute wrong-weight caps are attained by substitution. Its squared error is in $`(0.165388,0.165389)`$ at $`1/200`$, and in $`(0.378365,0.378366)`$ at $`47/1000`$. The exact largest error among common-product detectors remains open between the witness and the upper certificate.

The [transverse coherence experiment](../transverse-coherence.md) supplies the $`TC`$ floor, the transverse readout and the outside-product control. Its 384 nominal matched weights and zero $`TC`$ coherence admit an outside-product reset. On that reset the fixed $`E=P+R`$, with $`R=P_{\Psi^+}^{SR}\otimes|-X_T\rangle\langle-X_T|\otimes I_C`$, has squared error one and preserves the nominal wrong weights $`1083/208000,361/208000`$. These meet the two upper caps. Both nominal weights fall below the corresponding lower endpoints of the synthetic calibration intervals. Application requires independent evidence for the common source on the same selected cut, simultaneous intervals, and one fixed effect on the full admitted detector input. Conditional Pauli moments use the positive, setting-specific matched fraction, while the wrong-weight caps retain the upstream-accepted assigned denominator.

## Exact replay

From this directory in the experiment repository, run `python3 -IBS verify_common_product.py` and compare stdout with the [exact receipt](common-product.exact.json). The verifier reads the parent directory’s pinned [diagonal receipt](../correlated-sector-floors.replay.json) and [transverse receipt](../transverse-coherence.replay.json). The local fixture preserves the two intervals from the synthetic wrong-weight record with SHA-256 `8deb7db6abbca6860c84b0455f6c9ab9a7d89bdb0d2c384b70c4b3452ede28c3`. Only their upper endpoints enter the polygon. The replay verifies the polygon vertices, directed square-root bounds, endpoint detector feasibility, and the two absolute wrong-weight caps in the [calibration fixture](wrong-weight-bounds.json).
