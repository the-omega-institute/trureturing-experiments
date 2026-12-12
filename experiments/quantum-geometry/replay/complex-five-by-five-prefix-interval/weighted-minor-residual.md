# Complex raw five-mode upper bound of 14.3486

For a positive semidefinite Gram on \(\mathbb C^5\otimes\mathbb C^5\) with expectation at most one on every unit product vector, let \(M\) be the maximum sum of the five largest eigenvalues. The skew-mode witness attains 12. The certificate below proves
\[
12\le M<71743/5000=14.3486.
\]
The certificate uses the variable reciprocal estimate of #3384 and the local fourth-minor weights of #3393. It adds a two-eigenvalue deficit comparison and a Young bound for the two principal-minor residuals. [Variable reciprocal estimate](y-dependent-reciprocal.md) · [Local minor weights](local-minor-weights.md)

## Local spectrum comparisons

Use the pinned proof's rank-five truncation and pencil in the slot of smallest marginal spread. Suppose the truncated trace \(\tau\) is at least \(71743/5000\). Set \(a=3-\tau/5\), \(A=3-(71743/5000)/5\), \(B=(50/3)A^2\), \(\gamma=25/24\), \(s=69/250\), and \(h=1-A-s\). As in the pinned proof, \(0\le a\le A\), \(0\le y\le4A\), and the excess marginal spread \(\Delta\) is nonnegative. The bounds \(2<3-A-A/s\) and \(3+A(1/s-1)<4\) give the rank-three crossing at squared singular value \(s\). Remove one occurrence of \(s\), and let \(r_1\ge r_2\ge r_3\ge r_4\) be the remaining squared singular values. Write \(R=\sum_i r_i-2\) and \(F_4=2+R^2-\sum_i r_i^2\). At the crossing, \(R\ge h-y\), \(F_4\ge0\), and the Haar budget and two-node latitude estimate give
\[
B-\gamma y^2-\tfrac56\Delta\ge25\mathbb E F
\ge F_4+(2+K/54)sR+(5K/54)J.
\]
Here \(J\) sums squared linear coefficients of fourth minors as in the pinned proof. The constant reciprocal coefficient from \(v=11/50\) gives \(c_0=2+1/[9(3+2v)]\). Completing the square with \(cs=c_0s\) and \(R\ge h-y\) gives \(y\in[11/100,9/20]\), with strict endpoint margins in the replay.

Use \(v_*=7/40\) and the pinned rational reciprocal coefficient \(K(y)=6/D(y)\) with \(D(y)=3+v_*+(B-\gamma y^2)/(6v_*)\). Divide the \(y\)-window into 340 closed intervals of width \(1/1000\). On \([\ell,u]\) put
\[
R_-=h-u,\quad c=s\left(2+\frac1{9D(\ell)}\right),\quad
R_+=\frac{B-\gamma\ell^2}{c},\quad
L=\max_{z\in[\ell,u]}(B-\gamma z^2-c(h-z)).
\]
On each interval \(R\ge R_-\), \(R\le R_+\), and \(F_4\le L\), since \(D\) decreases on the window. The maximum defining \(L\) is at the vertex \(c/(2\gamma)\) clamped to the interval. Twenty-seven intervals have \(L<0\) and are ruled out by \(F_4\ge0\). For every other interval choose rational \(b,d>0\).

If \(f=r_4\ge b\), then the sorted vector \((1,1,R-b,b)\) majorizes \(r\) at the same sum, provided \(2b<R_-\) and \(R_+<1\). It gives \(F_4\ge2b(R-b)\ge2b(R_--b)\). If \(\delta=2-r_1-r_2\ge d\), compare with \((1,1-d,R+d,0)\), sorted when \(R_++2d<1\). Its first two prefixes dominate by \(r_1\le1\) and the hypothesis on \(\delta\). Its third dominates because \(r_4\ge0\). This gives \(F_4\ge2d(1-d-R)\ge2d(1-d-R_+)\). The replay checks both lower estimates exceed \(L\), so \(f<b\) and \(\delta<d\). The same fifth-mode comparison at \(f\) gives \(F_4\ge2f(R-f)\ge2f(R_--b)\).

## Ten fourth minors

The replay gives \(\min(s,R_--b)>b\), \(s<1-d\) and \(s+R_++d<1\). Thus the first four squared singular values by occurrence are \(r_1,r_2,s,r_3\), with \(r_3=R+\delta-f\). In their singular-vector bases use the pinned notation \(C=P(v_\perp)\) and \(q_{ij}=\mathbb E|C_{ij}|^2\). Each entry satisfies \(4q_{ij}\le1-|P(w_0)_{ij}|^2\). Row 5 and column 5 each have mass at least
\[
H=(3-a-\sqrt{y^2+4\Delta/5}-f)/4.
\]

Since \(r_1r_2\ge1-\delta\), we have both
\[
r_1r_2r_3\ge R-f,\qquad r_1r_2(s+r_3)\ge s+R-f.
\]
For the second inequality, the difference after replacing \(r_1r_2\) by \(1-\delta\) is \(\delta(1-s-R-\delta+f)\ge0\). The first follows by the same identity with \(s=0\).

In the eight off-diagonal minors of the pinned proof the two weights at positions \(3,4\) of each group are at least \(\min\{s(1-d),R_--b\}\). The other weights are at least \(s(R-f)\), because each of \(r_1,r_2\) is at least \(r_1r_2\). Choose \(k>0\) with \(k/2\le\min\{s(1-d),R_--b\}\). All eight weights are then at least \(\min\{sR,k/2\}-sf\). The two smaller entries in each row or column group carry mass at most \(1/2\), while the full group excluding the shared entry carries at least \(H-q_{55}\). Summing the two groups gives the lower estimate
\[
k(H-q_{55}-1/2)+\min\{sR,k/2\}-sf.
\]

In the two principal minors on \(\{1,2,i,5\}\) for \(i=3,4\), set \(z_i=s,r_3\). Their shared-entry terms together have squared norm \(r_1r_2(s+r_3)q_{55}\). The remaining term in each has norm at most
\[
\sqrt f\left(\sqrt{z_i}\frac{\sqrt{2\delta}}2+\frac{\sqrt{1-z_i}}2\right).
\]
Indeed the diagonal entry caps give \(\|C_{11}\|_2+\|C_{22}\|_2\le\sqrt{2\delta}/2\) and \(\|C_{ii}\|_2\le\sqrt{1-z_i}/2\). Young's inequality with \(\eta>0\) bounds each squared residual by \(f/4\) times
\[
2d(1+1/\eta)z_i+(1+\eta)(1-z_i).
\]
The sum \(z_3+z_4=s+r_3\) lies between \(W_-=s+R_--b\) and \(W_+=s+R_++d\). Thus the sum of the two squared residuals is at most \(fT\), where
\[
m=2d(1+1/\eta)-(1+\eta),\qquad
T=\frac{2(1+\eta)+\max(mW_-,mW_+)}4.
\]
The certificate uses \(\eta=1/8\) on every interval. For a retained share \(0<\theta<1\), apply \(\|U+V\|^2\ge\theta\|U\|^2-\theta\|V\|^2/(1-\theta)\) and take \(k\le\theta(s+R_-)\). The shared-entry squared norm is at least \((s+R-f)q_{55}\). Using \(q_{55}\le1/4\), the principal pair contributes at least \(kq_{55}-p f\), where
\[
p=\frac{\theta}{4}+\frac{\theta T}{1-\theta}.
\]
All ten minor positions are distinct. Summation gives \(J\ge k(H-1/2)+\min\{sR,k/2\}-(s+p)f\).

## Rational contradiction

Use \(\rho=5/(9D(y))\le5/(9D(u))=\rho_+\) and \(\sqrt{y^2+4\Delta/5}\le y+2\Delta/(5\ell)\). After substitution into the budget, the lower bounds for the coefficients of \(\Delta\) and \(f\) are
\[
\tfrac56-\rho_+ k/(10\ell),\qquad
2(R_--b)-\rho_+(s+k/4+p).
\]
Both are positive on every interval where minor weights are used. Dropping those terms and using \(a\le A\) and \(R\ge h-y\) yields \(E(y)\le0\), with
\[
D(y)E(y)=D(y)\bigl[\gamma y^2+2s(h-y)-B\bigr]
 +\frac{s(h-y)+5\bigl[k(1-A-y)/4+\min\{k/2,s(h-y)\}\bigr]}9.
\]
The affine branches agree at \(h-k/(2s)\). On each clipped interval the verifier expresses the quartic in the Bernstein basis. The basis functions are nonnegative and sum to one on the interval, so the smallest coefficient is a lower bound. The 27 intervals excluded by the preliminary budget also have positive certified margins. The minimum scaled floor is \(143781521/585937500000\), attained as a certificate floor on \([8/25,321/1000]\). Dividing by \(D(0)\) gives the uniform positive floor \(3019411941/42382398125000\). This excludes every feasible trace at or above \(71743/5000\). Compactness in the pinned proof gives the strict bound on \(M\).

The certificate stores interval endpoints and the rational choices \(b,d,\theta,k\) where minor weights are needed. The verifier checks full interval coverage and recomputes every bound with Python's standard-library fractions. Run from this directory.

    python3 -IBS weighted_minor_certificate.py weighted-minor-certificate.json

[Rational inputs](weighted-minor-certificate.json) · [Verifier](weighted_minor_certificate.py) · [Exact replay output](weighted-minor-output.json)
