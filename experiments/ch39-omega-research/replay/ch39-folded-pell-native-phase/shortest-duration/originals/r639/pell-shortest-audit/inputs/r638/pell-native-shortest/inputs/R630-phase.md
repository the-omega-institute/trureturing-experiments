# Growing-depth bounds for the Pell loss infima

Fix the Pell model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), with the original definite-sheet seed, reader, 64 chronological gates and shared retention \(1-\eta\). Denote either physical infimum over finite words by \(I(\eta)\). For the side-ending suffix set \(\mathcal S_d=\{0,1,2\}^{d-1}\{0,1\}\), let \(G_s\) be the phase-matched pure critical value and \(T_NG_s\) its Taylor polynomial through degree \(N\). Set
\[
 M_d(\eta)=\min_{s\in\mathcal S_d}G_s(\eta),\qquad
 P_d(\eta)=\min_{s\in\mathcal S_d}(T_{d+1}G_s)(\eta).
\]
The second minimum evaluates the polynomials at the given \(\eta\).

For \(0<\eta\le10^{-6}\) and every integer \(1\le d\le 10^{-4}/\eta\), put \(L=\log(1/(31\eta))\) and
\[
 E_d=7200d\eta^2 e^L L^{-d},\qquad A_d=9\eta^2(31\eta)^d .
\]
Then
\[
 \begin{split}
 |M_d-P_d|&\le E_d,\\
 M_d-A_d&\le I\le M_d+A_d+3\cdot10^5\eta^6,\\
 P_d-E_d-A_d&\le I\le P_d+E_d+A_d+3\cdot10^5\eta^6.
 \end{split}
\]
The first line gives both analytic directions for the pure envelope. At maximal permitted depth \(d=\lfloor10^{-4}/\eta\rfloor\), the error bound satisfies \(\log E_d=-(10^{-4}/\eta)\log L+O(\log L+1)\). The second line uses the R629 all-word physical lower and a native positive-reader construction of length \(<50/\eta\) for the physical upper. The construction is uniform over all suffixes in the stated range.

The comparison uses the R629 row derivative and physical mass bounds, the R629 Gevrey disk and its terminal matching proof, and the R628 identification of the formal physical coefficients. [Uniform lower audit](../../sshx-r629-order33-and-depth800.0qu0FUmx/uniform-lower-audit/REVIEW.md) · [Gevrey audit](../../sshx-r629-order33-and-depth800.0qu0FUmx/gevrey-proof-audit/REVIEW.md) · [Fixed-order review](../../sshx-r628-order32-and-depth557.lpduMVoY/fixed-order-statement-review/REVIEW.md)

## Complex transfer through a shared suffix

For \(s\) of length \(j\) and any prepended row \(r\), write \(t=rs\). The R629 radius is \(\rho_t=[4096(1+H_t+\sqrt{j+1})]^{-1}\), where \(H_t\) is the maximum absolute linear drift of any terminal substring, with weights \(1/2,1/2,-1\). We have \(H_s\le H_t\), \(H_t\ge1/2\), \(\rho_t\le\rho_s\), and \(\rho_t<10^{-4}\). For \(h=|\eta|<\rho_t\) and \(|y|\le1/16\), compare the two pure paths with the same terminal \(y\) over their common \(j\) rows.

The Gevrey matching proof keeps \(|y_i|\le11/64\) and \(\|\mu_i\|_\infty\le100 h^2\) at every cut of both paths. With \(z=(e^y-1)/(e^y+1)\), the exponential series gives \(|z|\le |y|/(2-3|y|)\le11/95<1/8\). Write \(x=\mu/\eta^2\) and \(J=\eta x\). Then \(\|J\|_\infty\le100h<1/2\), so each line segment joining the two inputs lies in the smaller row derivative box. Put \(m_i=\|\delta x_i\|_\infty\), \(v_i=|\delta z_i|\). The R629 derivative bounds give
\[
 m_{i+1}\le30h m_i+40v_i,\qquad
 (1-16h)v_i\le v_{i+1}+12h^2m_i,\qquad v_j=0.
\]
For \(h>0\), take \(a=31h\) and \(M=\max_{0\le i\le j}m_i/a^i\), \(V=\max_{0\le i\le j}v_i/a^i\). Then
\[
 V\le\frac{12h^2}{1-47h}M,\qquad
 M\le\max\left(m_0,\frac{30+480h/(1-47h)}{31}M\right).
\]
The multiplier is below one for \(h\le10^{-4}\), so \(M=m_0\). The longer path at the common inlet has run one row from a pure input, giving \(m_0\le5\) by the R629 scaled row bound. At equal terminal phase the compatible loss difference is affine in \(2b+q\), and \(|\sqrt{1+z^2}|\ge15/16\). It follows that
\[
 |F_t(\eta,y)-F_s(\eta,y)|\le16 h^2(31h)^j .
\]

For real \(0\le\lambda\le1\), consider \(F_\lambda=(1-\lambda)F_s+\lambda F_t\) at fixed complex \(\eta\). The R629 estimate \(|F_\lambda-F_{\rm base}|\le400h^2\) relative to the zero-retention-defect loss preserves the same Rouché count for the phase derivative on \(|y|=1/64\). Thus \(F_\lambda\) has a unique simple critical point in that disk. This point varies differentiably in \(\lambda\) by the implicit function theorem and uniqueness. The derivative of its critical value with respect to \(\lambda\) is \(F_t-F_s\) at that point. Integration proves
\[
 |G_t(\eta)-G_s(\eta)|\le16 h^2(31h)^j\qquad(|\eta|<\rho_t).
\]
At the origin the identity follows by continuity. In particular the quotient by \(\eta^{j+2}\) extends holomorphically. For real \(\eta\) in the stated depth range the R629 small-depth and Gevrey constructions agree at the critical phase by uniqueness at the origin and continuation on the common real interval. Telescoping also yields \(|M_e-M_d|\le 16\eta^2(31\eta)^d/(1-31\eta)\) for \(d\le e\le10^{-4}/\eta\), since every depth-\(d\) suffix has a depth-\(e\) extension.

## Taylor tails and the formal coefficients

Write \(s_i\) for the last \(i\) rows of \(s\). Telescope \(G_s\) into \(G_{s_1}\) and the differences \(G_{s_{j+1}}-G_{s_j}\), \(1\le j<d\). Cauchy applied to the removable quotients by \(\eta^{j+2}\) gives an error bound
\[
 |G_s-T_{d+1}G_s|
 \le\eta^2\sum_{j=0}^{d-1} B_j(31\eta)^j
              \frac{q_{j+1}^{d-j}}{1-q_{j+1}},\qquad
 B_0=3600,\quad B_j=16\ (j>0),\quad q_i=\eta/\rho_{s_i}.
\]
This formula retains the suffix-specific radii. In the stated depth range,
\[
 q_i\le4096(10^{-6}+10^{-4}+10^{-5})<1/2,\qquad
 q_i\le12288\eta i\le \frac54\frac{i}{d}.
\]
For \(x=(j+1)/d\) use \(x^{-j}\le e^{d/e}\) and \(x e^{-Lx}\le1/(eL)\). Then
\[
 (31\eta)^j q_{j+1}^{d-j}
 \le (5/4)^d e^{d/e} e^L(xe^{-Lx})^d
 \le e^L L^{-d},
\]
where \((5/4)e^{1/e-1}<1\). This yields \(E_d\) for each branch and for the minima by the same uniform bound.

The same telescoping improves the coefficient growth estimate. For each \(m\ge1\), set \(n=m+1\) and \(L_n=\log(12288n/31)\). The fixed-order identification uses a branch of depth \(n\) for the physical coefficient \(C_{m+2}\). For every such branch, Cauchy gives
\[
 |C_{m+2}|\le3600\sum_{j=0}^{m}31^j[12288(j+1)]^{m-j}
 \le3600 n e^{L_n}(12288m/L_n)^m .
\]
For the last inequality, put \(x=(j+1)/n\) and write each summand as \((12288n)^m e^{-L_nj} x^{m-j}\). Use \(x^{-j}\le e^{n/e}\), maximize \(x e^{-(n/m)L_nx}\), and use \(n/e\le m\). The leading coefficient is \(C_2=7/32\). The growth scale of this bound is \((O(m/\log m))^m\). The evaluated minimum \(P_d\) may depend on Taylor-rank changes as \(\eta\) varies. A remainder about the single lexicographically selected formal jet at this depth still requires uniform rank control.

## Positive-reader native upper

Use the pinned identity-returning address words
\[
 A=(0,10),\qquad B_-=(0,8,8,1,9,62),\qquad B_+=(0,0,9,1,10,62).
\]
Their chronological rows are \(00,010220,000220\), respectively. The pinned graph also has an incoming predecessor of each label at every vertex, positive-reader endpoints of both side labels, and maximal shortest address distance 4 from identity. Backward selection followed by a shortest inlet path therefore gives an attachment \(\mathcal A\) of length at most \(d+4\) whose last \(d\) rows are the prescribed \(s\) and whose final reader is \(+B\). Since the blocks before \(\mathcal A\) are closed at identity, the attachment has the same rows and reader for every block choice. The replay checks the graph and the three address words.

Let \(Y=y_s^*(\eta)\), so \(|Y|\le204800\eta^2\) from the Gevrey proof. Set \(H_0=\log(4/3)\), \(L_c=\log(1-\eta)\), and \(\ell=\log((1-\eta/2)/(1-\eta))\). The nominal increments are \(\ell\) on a side and \(L_c\) on a center. If \(P_{\mathcal A}\) is their sum on the attachment, use
\[
 a=\left\lfloor\frac{Y+H_0-P_{\mathcal A}}{2\ell}\right\rfloor-2,
 \qquad M=\lceil8/\eta\rceil,
 \qquad \delta=4\ell+2L_c=2\log\left(1+\frac{\eta^2}{4(1-\eta)}\right).
\]
The log integral and \(u/(1+u)\le\log(1+u)\le u\) give
\[
 \eta/2\le\ell\le0.501\eta,\qquad
 \eta^2/2\le\delta\le0.501\eta^2 .
\]
In particular \(a\ge1\), \(2a<1/\eta\), since \(1/4<H_0<1/3\) and \(|P_{\mathcal A}|\le2\eta(d+4)\le0.000208\). The nominal final phase for a word with \(m\) of the balanced blocks, \(0\le m\le M\), is \(Y-e+m\delta\) with \(2\eta\le e<3.006\eta\). Each word is shorter than \(50/\eta\). The initial \(A^a\) moves nominally from \(-H_0\) to \(Y-P_{\mathcal A}-e\). The complete balanced blocks add at most \(5\eta\) in total, the partial block adds at most \(12\eta\) in absolute value, and the attachment adds at most \(2\eta(d+4)\) in absolute value to any cut. These bounds keep every nominal cut in \([-1/3,1/3]\). On \(|y|\le1/2\) the physical invariant gives \(V>1/2\) and \(|T|<3\eta^2\). The exact side logarithm therefore differs from \(\ell\) by at most \(4\eta^3\), and the center increment is exactly \(L_c\). Induction places every physical cut within \(200\eta^2\) of its nominal value and hence in \(|y|<1/2\).

For a row string \(R\), put \(J(R)=\sum_i\epsilon_i\epsilon_{i-1}\), with \(\epsilon_i=1,-1,0\) on rows 0, 1, 2 and \(\epsilon_0=0\) before its first row. The exact square gives \(T'/V'=(\tilde q/\tilde p)(\tilde T/\tilde V)\). At a side row the two factors divided by \(\eta\) differ from \(1/2\) and \(\epsilon_i/2\) by at most \(3\eta\) and \(7\eta\), respectively, and both have modulus \(<0.501\). The first bound uses \(\tilde q=\eta/2+(1-\eta)q\), \(\tilde p=1-\tilde q\), \(0\le q\le2\eta^2\). The second follows from
\[
 \frac{\tilde T}{\eta\tilde V}
 =\frac{(1-\eta/2)(T/V)+\epsilon_i\eta/2}
        {\eta((1-\eta/2)+\epsilon_i\eta(T/V)/2)},\qquad |T/V|\le6\eta^2 .
\]
At a center \(|T'/V'|\le13\eta^4\), and at the seed \(T/V=0\). It follows that the side logarithm correction differs from \(\epsilon_i\epsilon_{i-1}\eta^3/8\) by at most \(10\eta^4\). For example, the side predecessor contributes an error at most \(6\eta^3\) in \(T/V\), and the factor \(1/[2(1-\eta/2)]\) and the log remainder together keep the correction error below \(10\eta^4\). Summing gives the terminal phase formula with error of modulus at most \(500\eta^3\),
\[
 y_{\rm end}=Y-e+m\delta+\eta^3 J(R)/8+\text{error}.
\]

The all-low chain \(A^a B_-^m\mathcal A\) starts below \(Y\) at \(m=0\), remains below it for \(m\le3/\eta\), and finishes above it at \(M\). These assertions use the nominal estimates and the \(200\eta^2\) correction. Choose the predecessor \(m_0\) of the first weak crossing on this chain. Then \(m_0\ge2/\eta\). Inserting one more low block changes \(J\) by at most 7, so the deficit at \(m_0\) is at most \(0.503\eta^2\). At fixed \(m_0\), replacing a low block by a high block increases \(J\) by exactly 4, as their first and last labels are the same. Replacing all blocks gains at least \(m_0\eta^3/2-1000\eta^3\ge0.999\eta^2\). Replacing them one at a time gives a chain crossing \(Y\) with each absolute phase step bounded by \(1001\eta^3\), irrespective of that step's sign. The first weak crossing provides a positive-reader word whose terminal phase differs from \(Y\) by at most \(1001\eta^3\).

For this witness the terminal \(z\) differs from \(z_s^*\) by at most \(1001\eta^3/2\) and lies within the R629 compatible cutoff \(D\le16\eta^2\), by \(|Y|\le204800\eta^2\), \(2b+q\le4\eta^2\) and \(F_0(z)\le z^2/2\). The equal-terminal-phase loss comparison in the lower audit is absolute before applying convexity, so its error is at most \(A_d\) for this word. The same audit's analytic bounds give \(|F_{s,zz}|<2\) on the real interval \(|z|\le1/32\), which contains both phases. Taylor's theorem gives a loss increase at most \((1001/2)^2\eta^6<3\cdot10^5\eta^6\) above \(G_s\). This proves the physical upper for every suffix and both conventions. Uniform native phase approximation at the pure Taylor scale and the fixed-retention global crossing remain open here.

## Verification

The standalone replay verifies the pinned graph and loops, the leading signed lag change across every boundary label choice, real inequality constants, and the weighted complex-transfer and Taylor constants. Its exact invocation, stdout, stderr and exit are recorded with the proof. Books verification uses hosted CI. [Invocation](replay/invocation.json) · [Stdout](replay/stdout) · [Stderr](replay/stderr) · [Exit](replay/exit)

The analysis used the scientific critical thinking skill. Timothy Kassis, Vinayak Agarwal, Yuhuan He, Darshil Patel and Aubrey M. Brueckner, *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents* (2026). [arXiv:2609.00065](https://arxiv.org/abs/2609.00065)

