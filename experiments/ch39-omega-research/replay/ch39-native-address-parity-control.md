# Native address parity, lawful control, observation and the raw clock

This is a conditional mathematical application of the complete signed near-Hurwitz process. It gives an exact address dictionary, a classification of source-independent lawful selectors, support-constrained recovery from the published one-XOR instrument, temporal and completed-roof parity receivers, and native one/two histories with their actual stationary clocks. It also proves an obstruction to identifying the arithmetic-bin selector with the native address, even after an arbitrary deterministic bin permutation. A normalized auxiliary receiver supplies a sufficient common realization while preserving the whole old marked process. It measures native weights; it does not make those weights arithmetic.

All new compositions and proofs here have handwritten conditional mathematical grade. The frozen classical RH declaration is an accepted existing input. Published finite ranks, schedules, circuits, endpoint-change counts and numerical certificates retain source-reported grade. Apparatus premises are stated where used. The conclusions concern the specified model and do not assert physical realization, a fresh formal theorem, literature novelty, or completion of unification.

**1. The complete native model.**

Use real Hamilton quaternions, writing
\[
(a+v)(b+w)=ab-v\cdot w+aw+bv+v\times w,\quad
\bar q=a-v,\quad \langle q,p\rangle=\operatorname{Re}(\bar q p).
\]
All unqualified quaternion equalities below are signed coordinate equalities. Unit real rays identify only \(q\) and \(-q\).

Let
\[
H=\{\pm1,\pm i,\pm j,\pm k\}\cup
 \{(\pm1\pm i\pm j\pm k)/2\},\quad
A_\alpha=(1+\alpha_1i+\alpha_2j+\alpha_3k)/2,\quad
S=\{A_\alpha:\alpha\in\{\pm1\}^3\}.
\]
The supplied Hurwitz facts are \(|H|=24\), native generation, and
\[
\Gamma=\operatorname{Ad}(H)
 =\{\operatorname{diag}(\epsilon_1,\epsilon_2,\epsilon_3)C^j:
 \epsilon_1\epsilon_2\epsilon_3=1,\ j=0,1,2\},\quad
 C(x,y,z)=(z,x,y),\quad \ker\operatorname{Ad}=\{\pm1\}.
\tag{1}
\]
For \(T_{L,R}q=Lq\bar R\), composition is
\[
T_{L,R}T_{M,N}=T_{LM,RN}.
\tag{2}
\]
Thus chronological addresses \(b_1,\ldots,b_n\) act by
\((A_n\cdots A_1)q\,\overline{B_n\cdots B_1}\).

Fix rational \(0<h\le1/100\), and put
\[
D=1+14h^2,\quad a=(1-14h^2)/D,\quad \lambda=2h/D,\quad
n=(1,2,3),\quad q_h=a+\lambda(i+2j+3k).
\tag{3}
\]
The entire signed carrier is \(O_h^{\mathrm s}=\{Lq_h\bar R:L,R\in H\}\);
the ray carrier is \(O_h=O_h^{\mathrm s}/\{\pm1\}\).
All 64 literal addresses \(b=(A_\alpha,A_\beta)\in S^2\) remain distinct occurrences. Set
\[
u_b(x)=\langle x,T_bx\rangle,\qquad
\operatorname{Legal}_b(x)\iff0<u_b(x)<1,\qquad
\tau_b(x)=-\log u_b(x)\quad\text{only on this legal domain}.
\tag{4}
\]
Illegal addresses have probability zero and no assigned roof. Neither \(|u|\) nor \(u^2\) replaces \(u\).

Order signs by \(-1<1\), left triple first. If
\(L_i=(\alpha_i+1)/2,\ R_i=(\beta_i+1)/2\), the native number is
\[
N(b)=32L_1+16L_2+8L_3+4R_1+2R_2+R_3.
\]
The inverse address is \(b^\dagger=(A_{-\alpha},A_{-\beta})\), numbered \(63-N(b)\).
Every signed image and intermediate stays in the full four-coordinate carrier.

For \(c=12,52,76,84\), define \(U_c=1-ch^2/D^2\), and set
\[
u_1=U_{12},\quad u_2=U_{52},\quad u_3=U_{76},\quad u_4=U_{84},
\quad d_j=-\log u_j,\quad \delta=d_1,\quad \Delta=d_2-d_1.
\tag{5}
\]
The overlap weight is the fixed choice \(w(u)=1\).

The countable index \(\Xi\) retains every signed nontrivial-zero occurrence and every multiplicity copy. The MODEL premises specify actual supported zeros, arbitrary finite \(a_0>0,u_0\in\mathbb R\), and the prescribed normalizer giving
\[
\rho_\xi=
 \frac{a_0}{Z_{a_0}(u_0)[a_0^2+(u_0-\gamma_\xi)^2]}>0,\qquad
\sum_\xi\rho_\xi=1.
\tag{6}
\]
One \(\xi\) is drawn for the whole two-sided path. It is never refreshed at an instruction.

The existing global declaration \(\mathrm{riemannHypothesis}:\mathrm{RiemannHypothesis}\), in module D5.S3.Zeros.GRH, supplies
\(z_\xi=1/2+i\gamma_\xi\) for these nontrivial zeros. The dotted module is not a namespace prefix for that constant. Separately assume the supplied real nonvanishing \(\zeta(1/2)\ne0\) and compact zero finiteness. Nonempty support follows from (6). Below any one supported absolute height, RH places the zeros in one compact line segment; their distinct heights form a finite nonempty set, none zero. Its minimum is attained and global. Thus
\[
\gamma_*=\min_\xi|\gamma_\xi|>0,\quad r_\xi=|\gamma_\xi|/\gamma_*\ge1,\quad
\kappa_h=\frac{\log(1/\delta)}{\gamma_*\Delta},\quad
s_\xi=\kappa_h|\gamma_\xi|=r_\xi\frac{\log(1/\delta)}{\Delta}.
\tag{7}
\]
Prior normalization, zero counting, nonvanishing and compact finiteness have separate roles; none is manufactured by the critical-line assertion.

At every instruction, conditional on \(\xi\) and the full pre-draw history with current source \(x\), P7 is exactly
\[
K_\xi(x,b)=\begin{cases}
u_b(x)^{s_\xi}/Z_\xi,&0<u_b(x)<1,\\
0,&\text{otherwise},
\end{cases}
\quad Z_\xi=\sum_{b\in S^2:\,\operatorname{Legal}_b(x)}u_b(x)^{s_\xi}.
\tag{8}
\]
The source-independent partition will follow below. Let \(Q_\xi\) be the specified stationary two-sided addressed epoch law and \(m_\xi=\mathbb E_{Q_\xi}\tau_0\). P8 is
\[
P_\xi(F)=m_\xi^{-1}\mathbb E_{Q_\xi}\int_0^{\tau_0}
 F(\sigma_v\omega)\,dv,\qquad P_h=\sum_\xi\rho_\xi P_\xi.
\tag{9}
\]
Each component uses its own mean. Source holding is half open, with the new source at a completion. The age and residual of the pending instruction are retained. No global suspension of an occurrence mixture or averaged kernel is substituted.

The full body registration of an ordinary ray chooses its unit representative \(x+b\) with \(x>0\), \(r=\|b\|>0\), and is
\[
\varrho([x+b])=
 \left((1+r-x)/2,\ ((x+r-1)/2)b/r\right).
\tag{10}
\]
The scalar ray is the past tip. The entire pure-imaginary projective plane is the future tip, the only nonsingleton fibre. Off it the supplied registration is a homeomorphism onto the complement of that tip.

The old detector has 49 labels. Its ordered twice-centre lifts are
\[
\begin{gathered}
(0,0,0,2),(0,0,2,0),(0,2,0,0),\\
(1,-1,-1,-1),(1,-1,-1,1),(1,-1,1,-1),(1,-1,1,1),\\
(1,1,-1,-1),(1,1,-1,1),(1,1,1,-1),(1,1,1,1),(2,0,0,0).
\end{gathered}
\]
The ordered unoriented axes are
\[
d_0=(1,1,1),\quad d_1^{\rm ax}=(1,1,-1),\quad
d_2^{\rm ax}=(1,-1,1),\quad d_3^{\rm ax}=(-1,1,1).
\tag{11}
\]
Every pure-imaginary ray emits tip. Otherwise choose the first centre maximizing absolute dot, orient the representative to have positive dot with that centre lift \(c\), and choose the first axis maximizing
\(|d\cdot\operatorname{Im}(\bar c q')|/\sqrt3\). A zero relative imaginary vector uses \(d_0\). All ties use these orders. Let \(\Phi\) be this ray detector and \(Y_t=\Phi(X(t))\). Repeated queries at one time use one exposure: multiply their functions on the same label.

**Lemma 1 (geometry used by the application).** The signed and ray carriers have respectively 288 and 144 elements; their effective groups act freely and transitively. The 64-address histogram is identical at every source. Its four largest legal layers are \(U_{12},U_{52},U_{76},U_{84}\), each twice; \(\delta\) is the exact legal roof minimum. At a fixed member all legal roofs lie in \([\delta,L_h]\) for some finite \(L_h\). The old detector has precisely 48 occupied cells of three rays each.

Here is a derivation of the needed facts, using (1) and the supplied strict-acute reachability and body-registration statements in their stated scope. Directly
\[
a^2+14\lambda^2=1,\quad a>6\lambda>0,\quad
\eta:=\|q_h-1\|=\sqrt{56h^2/D}<8h\le2/25.
\tag{12}
\]
Distinct Hurwitz units have distance at least one. If \(Lq_h\bar R=\varepsilon q_h\), then
\(\|L-\varepsilon R\|\le2\eta<1\), so \(L=\varepsilon R\).
Now \(\operatorname{Ad}_R n=n\). Distinct nonzero absolute coordinates of \(n\), together with (1), force \(R=\pm1\). This gives exactly the diagonal sign kernel on signed states and the product sign kernel on rays, proving the two counts and freeness. The supplied guarded reachability applies to the actual unit \(q_h\), all four intermediate coordinates and (4); it gives legal connectivity of this complete carrier.

For \(g=T_{L,R}\), set
\[
\theta_g(A,B)=(LA\bar L,RB\bar R).
\]
It bijects all literal addresses, and direct multiplication gives
\[
T_{\theta_g b}(gx)=gT_bx,\quad u_{\theta_g b}(gx)=u_b(x),\quad
T_{b^\dagger}T_bx=x,\quad
u_{b^\dagger}(T_bx)=u_b(x).
\tag{13}
\]
Also \(u_{b^\dagger}(x)=u_b(x)\), because \(T_{b^\dagger}=T_b^{-1}\) is orthogonal.

For pure-imaginary sign vectors,
\[
u_{\alpha,\beta}(q)=\frac{1+(\bar q\alpha q)\cdot\beta}{4}.
\tag{14}
\]
At \(q=a+\lambda v,\ \|v\|^2=14\), expansion yields
\[
u_{\alpha,\beta}(q)=\frac{1+\alpha\cdot\beta}{4}
+\frac{\lambda^2}{2}
 [(v\cdot\alpha)(v\cdot\beta)-14\alpha\cdot\beta]
-\frac{a\lambda}{2}v\cdot(\alpha\times\beta).
\tag{15}
\]
For equal factors at \(q_h\), this is
\[
u_{\alpha,\alpha}(q_h)
 =1-[84-2(\alpha\cdot n)^2]h^2/D^2.
\]
The absolute values \(|\alpha\cdot n|=6,4,2,0\), each twice, give exactly (5). At identity a Hamming-distance \(m\) pair has score \(1-m/2\), with \(m=1,2,3\) occurring 24,24,8 times. Orthogonality gives
\[
|u_b(q_h)-u_b(1)|\le2\eta<16h\le4/25.
\tag{16}
\]
Thus every unequal-factor score is below \(33/50<2479/2500\le U_{84}\), while all four top layers lie strictly between zero and one. This proves the histogram and roof assertions without a lower-layer enumeration.

Let \(s=(1+i+j+k)/2,\ k=[T_{s,s}],\ K_0=\{1,k,k^{-1}\}\). The centre at \(gq_h\) is uniquely \([L\bar R]\): at the seed \(a>(a+6\lambda)/2\) beats all half-unit centres and \(a>3\lambda\) beats the other axial centres. In the prescribed centre frame the actual oriented relative spinor is
\(Rq_h\bar R=a+\lambda\operatorname{Ad}_R n\).
No carrier scalar coordinate vanishes: its possibilities are \(\pm a,\pm j\lambda\) for \(j=1,2,3\), or \((\pm a+\lambda(\pm1\pm2\pm3))/2\), all nonzero by (12). At \(n\) the absolute axis scores are \(6,0,2,4\), with a unique winner. Consequently
\[
\Phi(g[q_h])=([L\bar R],\operatorname{Ad}_R d_0).
\tag{17}
\]
The stabilizer of the unoriented \(d_0\) in (1) is \(\{I,C,C^2\}\): a diagonal sign change preserving its line would have all signs equal, and the all-negative choice is excluded. As \(s^3=-1\), equality of both labels in (17) is exactly \(g'=gk^j\). The cells are the left cosets \(gK_0\), with three rays each. Maximal instructions are the transported \((s,s),(\bar s,\bar s)\), and preserve each cell. All centres and axes occur by choosing \(R\) with the desired axis and \(L=cR\). Finite comparisons and fixed ties are Borel and sign independent; (10)'s inverse homeomorphism off the collapsed plane and the common tip value establish descent to the actual body. This proves the stated geometry.

**2. The address and readout dictionary.**

Write the book/script address as \(j=16d_1+4d_2+d_3\), \(d_i=2L_i+R_i\). Its bits in descending order are
\((L_1,R_1,L_2,R_2,L_3,R_3)\), whereas native \(N\)'s are
\((L_1,L_2,L_3,R_1,R_2,R_3)\). If \(j_r\) denotes bit \(r\),
\[
W(j)=32j_5+16j_3+8j_1+4j_4+2j_2+j_0=N.
\tag{18}
\]
The script's left quaternion is \((1,\alpha)\); its right multiplier is \((1,-\beta)\). Dividing their Hamilton action by four gives \(T_b\). The function native_seed_outputs instead uses native lexicographic order and returns \(2T_b(1)\). Projective canonicalization removes the remaining scale and sign. These are identity-seed outputs, not \(T_b(q_h)\).

A third code is \(2^{L_1}3^{L_2}5^{L_3}7^{R_1}11^{R_2}13^{R_3}\). It is neither \(j\) nor \(N\). Inversion complements all six bits and divides this prime code into 30030. Define
\[
\chi(b)=\prod_i\alpha_i\beta_i=(-1)^{\operatorname{popcount}(j)}
=(-1)^{\operatorname{popcount}(N)}.
\tag{19}
\]
Both \(W\) and inversion preserve \(\chi\).

The actual selector first sends output wire \(r\) to its specified input wire, then performs the listed XORs in order, then flips. A book selector \(f\) is \(WfW^{-1}\) in native numbering. In particular XORs \(2\to0,5\to1\) become native XORs \(1\to0,5\to3\); book flip offsets \(0,1,2,3\) become native masks \(0,1,8,9\). Addresses \(N=27,36\) correspond to \(j=15,48\), or words 033,300.

The identity encoding is
\[
V=H_8/\sqrt8,\quad (H_8)_{\epsilon}=(1,\epsilon_1,\epsilon_2,\epsilon_3),\quad
P(q)=Vqq^{\mathsf T}V^{\mathsf T}/\|q\|^2.
\tag{20}
\]
Summing signs gives \(H_8^{\mathsf T}H_8=8I_4\). Therefore \(P(q)\) has trace one,
\(P(-q)=P(q)\), and
\(\operatorname{Tr}P(q)P(r)=\langle q,r\rangle^2/(\|q\|^2\|r\|^2)\).
The eight raw slots act on the four-dimensional real carrier as half-weight projectors onto the two sign-product bases. They differ from a full real density reading, from a complex density reading and from the old detector. Real tests miss the imaginary antisymmetric part of a complex density.

For a weight vector \(p\) on the 64 identity-selected gates, let \(\ell(j)=(k,v)\) be its output ray in the coordinate basis \(k=0\), product-positive basis \(k=1\), or product-negative basis \(k=2\), each with four rays. Define
\[
C_{kv}(p)=\sum_jp_j
 [1_{\ell(j)=(k,v)}-1_{\ell(j)=(k,3)}],\quad v=0,1,2.
\tag{21}
\]
Mutual unbiasedness cancels backgrounds from the other bases. In actual raw-slot probabilities \(r_{kv}\) for \(k=1,2\),
\[
 C_{kv}=2(r_{kv}-r_{k3}).
\tag{22}
\]
The factor two follows from the half-weight effects, not a convention that can be omitted.

The published suppliers are contrast dimensions 50,62,63 with respectively zero, one, two XORs across available settings; minimum 7 full-real or 11 raw settings for unrestricted full-weight inversion; the complete one-XOR normalized kernel \(\operatorname{span}\{\chi\}\); and the four-setting identity below. These finite certificates are reused at source-reported grade. The setting minima do not assert an optimal one-XOR menu.

For \(f_o\) with identity wires, ordered XORs \((2,0),(5,1)\), and final flip \(o=0,1,2,3\), the supplied pointwise identity implies
\[
\chi\cdot p
=\sum_{o=0}^3(-1)^{\operatorname{popcount}(o)}
 [C_{10}-C_{11}-C_{12}](f_{o*}p)
=2\sum_{o=0}^3(-1)^{\operatorname{popcount}(o)}
 [r_{10}-r_{11}-r_{12}+r_{13}]_o.
\tag{23}
\]
There are 16 raw coefficients of absolute value two. Error at most \(\epsilon\) in each used raw population gives error at most \(32\epsilon\). If errors are instead stated for normalized contrasts or their means, they must be converted to these units.

**3. Lawful operations and their complete source-independent class.**

A passive relabel \(c=f(b)\) is harmless with inverse decoding:
the operation named \(c\) is still \(T_{f^{-1}c}\), and its weights, roofs and readouts are transported. Active replacement executes \(T_{f(b)}\) at the old source. Joint transport changes both state and address by \((g,\theta_g)\). Conditioning on a chosen word, forcing that word, and applying a selector to an auxiliary copy are different probability experiments.

**Theorem 2 (law preservation).** At a full pre-draw history \(H\), let a bijection \(f_H\), fixed before that draw, replace \(B\sim K_\xi(x,\cdot)\) by the executed and recorded \(C=f_H(B)\). With the same native source preparation and actual operation/roof for \(C\), the full executed-address law is preserved exactly when
\[
K_\xi(x,f_H^{-1}c)=K_\xi(x,c)
\tag{24}
\]
at every supported history and retained component. For a permutation this means preserving the illegal zero set and every legal signed-overlap level. Such a selector preserves \(\chi\) on legal support.

Indeed the left side is the pushforward probability. Positive \(s_\xi\) makes \(u\mapsto u^{s_\xi}\) strictly increasing on \((0,1)\), and the original partition is common. Necessity follows from conditional probabilities recovered as ratios of positive addressed cylinders. Sufficiency follows by multiplying equal conditional factors. Endpoints and roofs are then the original functions of the executed addresses. The stationary epoch law, each own mean and (9) agree, including full past and future, phase, residual and repeated exposures. Section 5's disjoint parity bands prove the last assertion. A stochastic replacement \(R_H(c\mid b)\) instead needs \(K_\xi R_H=K_\xi\); its law condition does not imply a pointwise parity-preserving pairing.

**Theorem 3 (finite-carrier classification).** A source-independent permutation \(f\) preserves this whole executed-address law at all sources if and only if it independently fixes or swaps each pair \(\{b,b^\dagger\}\). This also classifies equality of signed self-overlap functions on all unit quaternions. If the old proposal \(B\) remains the old address coordinate and its same realized successor must be retained, \(f\) must fix every legal \(B\); across all sources this is identity.

To prove completeness, write \(a_\alpha=\prod_i\alpha_i\) and
\(t_\alpha=a_\alpha\alpha\). The four \(t_\alpha\)'s are the tetrahedral product-positive sign vectors. An address up to simultaneous sign reversal is determined by
\((t_\alpha,t_\beta,\chi)\). At a centre \(c\in H\), (14) has pattern
\[
u_b(c)=\frac{1+\chi\,t_\alpha\cdot M t_\beta}{4},
\quad M=\operatorname{Ad}_{c}\in\Gamma.
\]
For each ordered tetrahedral vertex pair \((i,j)\), the set
\(E_{ij}=\{M:Mt_j=t_i\}\) has three elements. Different such sets are different: a common prescribed image of one vertex forces the same output; prescribing two distinct input and output vertices determines at most one rotation, since the two vectors are independent. Thus two distinct three-element sets cannot coincide. For \(\chi=+1\) the score is 1 on \(E_{ij}\), zero off it; for \(\chi=-1\) it is \(-1/2\) on that set and \(1/2\) off it. Distinct same-\(\chi\) patterns differ on a set difference, with a positive score and gap at least \(1/2\). Opposite-\(\chi\) patterns differ outside the union of their two three-element sets, again with positive score \(1/2\) and gap \(1/2\).

The actual source \(cq_h\) is within \(\eta\) of \(c\). Each score changes by less than \(2\eta\le4/25\); a gap \(1/2\) remains greater than \(1/2-8/25>0\), and the indicated positive score remains positive. Freeness excludes score 1 for any native letter. Thus at least one of the two actual weights is legal and positive, and the two clipped legal weights differ. By (24), non-inverse addresses cannot be interchanged by a source-independent lawful permutation. Conversely orthogonality gives \(u_{b^\dagger}(x)=u_b(x)\) everywhere, proving every inverse-pair swap lawful. The argument on the actual finite carrier also proves that equality on all unit inputs forces the same pairs. Freeness separates distinct literal addressed successors at each source, proving the final pathwise claim. Full support after source averaging, proved in Section 5, shows every address is legal somewhere.

There is an exact consequence for the published affine controls. Write six bits as \(z\), and \({\bf1}=(1,\ldots,1)\). A lawful affine map has \(f(z)\in\{z,z+{\bf1}\}\). Hence its affine difference has the form
\({\bf1}(\ell\cdot z+c)\); invertibility requires \(\ell\cdot{\bf1}=0\).
If \(\ell\ne0\), a column with \(\ell_i=1\) in its linear part is
\(e_i+{\bf1}\), of weight five. Starting with a wire permutation, any input bit occurs on one wire; each XOR can increase its number of occurrences by at most one. With at most two XORs every column has weight at most three. Therefore only identity and full six-bit complement survive in this selector family.

These operations cannot turn a \(\chi\)-orthogonal linear readout into a parity row: their permutations preserve \(\chi\), so change of variables preserves orthogonality to it. Support-constrained nonlinear recovery remains possible.

For concrete failures, the actual two-XOR, offset-zero circuit sends book 63 (native 63, \((s,s)\)) to book 60 (native 54, equal factor \((1+i+j-k)/2\)). Its legal score changes from \(U_{12}\) to \(U_{84}\). Flipping the three right bits, book mask 21, instead sends \((s,s)\) to \((s,\bar s)\), whose score is \(-1/2+3\lambda^2<0\). Reversible selector programmability therefore supplies neither native guard nor clock preservation.

Joint \((g,\theta_g)\) transport is a sufficient whole-law symmetry by (13), with the corresponding detector action
\[
(c,d)\longmapsto(Lc\bar R,\operatorname{Ad}_R d).
\tag{25}
\]
It is a statement about transported realizations, not permission to force a native letter. More generally a signed carrier bijection \(F\), address bijections \(\pi_x\), compatible inverses, signed successor intertwining, legal-domain and roof equality, the same \(\xi,s_\xi\), transported stationary preparation and observation pullback give an exact P7/P8 transport. Cylinder products give the epoch law; equal ordered roofs give the same seam count under every positive or negative raw shift; substitution in each own-mean phase integral gives the raw law with unchanged age and residual. These are sufficient explicit interfaces. Coarse observation equality alone does not imply them.


**4. Stationary cuts, histories and what a receiver is measuring.**

By (13), the partition and duration histogram are independent of source. Inverse pairing gives the uniform epoch state law: incoming addressed terms at a ray biject with its outgoing terms, with equal weights and common partition, so incoming mass is \(1/144\). The signed version has mass \(1/288\). Thus
\[
m_\xi=\sum_{b:\,\operatorname{Legal}_b(q_h)}
 K_\xi(q_h,b)\tau_b(q_h),\qquad \delta\le m_\xi\le L_h.
\]
At a stationary cut the precise ray density is
\[
P_h(\xi,X_0=x,B_{\rm pend}=b,A_0\in dv)
 =\frac{\rho_\xi K_\xi(x,b)}{144m_\xi}
 1_{\{0\le v<\tau_b(x)\}}\,dv.
\tag{26}
\]
Use 288 for one specified signed lift; projecting the two lifts gives 144 without adding address multiplicity. Integrating \(v\) gives pending weights \(K_\xi\tau_b/m_\xi\). Conditional on that edge, age is uniform and residual is \(\tau_b-v\). Summing the numerator over legal \(b,v\) gives \(m_\xi\), so time-cut source rays are also uniform. Each component has mass one, so \(\xi\)'s time-cut law remains \(\rho\).

In contrast, stationary completion intensity at component \(\xi\) is \(1/m_\xi\). One proof is to take \(t<\delta\). A completion in \((0,t]\) can only be the initial pending one; its terminal age segment has length \(t\) on every legal edge. Equation (26) gives probability and expected count \(t/m_\xi\). Stationarity and finite partitions into intervals shorter than \(\delta\) prove intensity for every finite interval. For a class of instructions with epoch probability \(p_\xi\), the intensity is \(p_\xi/m_\xi\). Typical completions in the mixture therefore have occurrence weights proportional to \(\rho_\xi/m_\xi\). They differ from both a prepared \(\rho Q_\xi\) epoch experiment and a deterministic P8 cut.

At a prepared epoch with starting occurrence law \(\nu\), a specified legal \(n\)-letter history with roof sum \(S_n\) has likelihood
\[
L_\xi=\exp(-s_\xi S_n)/Z_\xi^n.
\tag{27}
\]
The posterior is \(\nu_\xi L_\xi/\sum_\eta\nu_\eta L_\eta\).
For the prepared \(\rho Q\) experiment, \(\nu=\rho\); for a stationary completion-Palm experiment, \(\nu\propto\rho/m\). At a raw cut one must first use (26), including its support in age and its factor \(1/m_\xi\), and then multiply actual continuation likelihoods. Given source and age \(v\), the pending address weights are proportional to
\[
1_{\{v<\tau_b(x)\}}\sum_\xi
 \rho_\xi K_\xi(x,b)/m_\xi.
\tag{28}
\]
Given a more detailed history the actual regular conditional posterior replaces these weights. These formulas do not license an invented infinite-history product.

In the unique source frame \(x=g[q_h]\), the canonical outgoing address is
\(J=\theta_g^{-1}B\). By (13), at every pre-draw history
\[
\mathcal L(J\mid \xi,\text{full past})=K_\xi(q_h,\cdot).
\tag{29}
\]
Successive conditioning proves IID canonical epoch increments conditional on the retained \(\xi\). Laboratory addresses need not be IID. Since (1) preserves each triple's sign product, \(\chi(\theta_gb)=\chi(b)\). Thus parity bits at new epochs are themselves IID conditional on \(\xi\), without frame access. Starting at a P8 cut, the initial pending increment is length biased and must be kept separate. After it completes, the fresh-draw assertion applies. Mixture dependence remains: for distinct fresh indices,
\[
\mathbb E[\chi(B_n)\chi(B_m)]=\sum_\xi\nu_\xi C_\xi^2,\qquad
\operatorname{Cov}(\chi(B_n),\chi(B_m))
=\operatorname{Var}_\nu(C_\xi),
\tag{30}
\]
where \(C_\xi=\sum_b\chi(b)K_\xi(q_h,b)\) and \(\nu\) is that experiment's starting occurrence law.

A further one-time fact helps distinguish preparations. The uniform native source orbit has real ray density \(I_4/4\). Its invariance under left \(1,i,j,k\) suffices: for each unit \(p\), the four vectors \(p,ip,jp,kp\) are orthonormal, so their projector sum is \(I_4\). Averaging gives \(I_4/4\), and (20) gives eight populations \(1/8\). This says nothing about joint histories or about the law of a selected address conditional on a known source.

**5. Native parity bands, common cell anchors and stationary erasure.**

**Theorem 4 (all-source parity and roof bands).** At every signed native source there are exactly 24 legal odd-parity addresses; their overlaps lie in \((17/50,33/50)\). Every legal even-parity address has overlap either in \((0,4/25)\) or in \([2479/2500,1)\). Consequently a completed legal instruction is odd exactly when
\[
\log(4/3)<\tau<\log4.
\tag{31}
\]
All legal roof bands have distance at least \(m_0=\log(25/22)>0\) from these two thresholds.

At the seed, (19) equals \((-1)^m\) for the Hamming distance \(m\). Equation (16) makes all 24 distance-one addresses legal in the displayed odd interval, makes all eight distance-three addresses negative, and places legal distance-two scores below \(4/25\). Distance-zero addresses are the eight legal top scores. Transport (13) preserves both score and \(\chi\), proving the all-source statement, with both signed lifts. Taking \(-\log\) gives (31). The four distances to its thresholds are bounded below respectively by
\[
\log(25/22),\quad\log(34/25),\quad
\log(2479/1875),\quad\log(25/16).
\]
The first is their minimum. A completed-roof measurement with absolute error strictly below \(m_0\), in calibrated raw units, classifies parity. This does not detect seams or classify an unfinished residual.

**Theorem 5 (common anchors over a whole old cell).** Every occupied detector cell has a known illegal address of each parity, common to all its three rays and both signed lifts. Hence any distribution of the outgoing address whose source is constrained to that cell has both zeros, under arbitrary retained-mark posteriors, source-phase mixtures, pending length bias, or compatible history/age conditioning.

For the seed cell, its three ray lifts are
\[
q_m=a+\lambda n_m,\quad
n_m=(1,2,3),(3,1,2),(2,3,1).
\]
Take even anchor
\(\alpha=(1,1,-1),\ \beta=(-1,1,1)\), native 51, book 45 (231).
Here \(\alpha\cdot\beta=-1,\ \alpha\times\beta=(2,0,2)\).
Substituting these three \(n_m\)'s in (15) gives, in order,
\[
7\lambda^2-4a\lambda,\quad
7\lambda^2-5a\lambda,\quad
11\lambda^2-3a\lambda.
\tag{32}
\]
All are strictly negative because \(a>6\lambda\).
The odd anchor \((s,\bar s)\), native 56, book 42 (222), has
\[
u=1/2-u_{s,s}=-1/2+3\lambda^2<0
\tag{33}
\]
at all three phases: \(s\)'s axis and \(n_m\cdot(1,1,1)=6\) are unchanged.

For label \(([c],d)\), select any \(R\in H\) with
\(\operatorname{Ad}_R d_0=d\) and put \(L=cR\); choose a fixed first such representative if a dictionary is required. By (17), its whole cell is \(gK_0\), \(g=(L,R)\). Applying \(\theta_g\) to the two anchors transports (32)–(33) to every source in that cell and preserves their parities. Central sign choices have no effect. Every component assigns exactly zero probability to these addresses; multiplying legal weights by age indicators or roofs and forming normalized mixtures retains zero. This proves the theorem without requiring the hidden three-valued phase.

A sufficient signed-state perturbation tolerance is
\[
2\epsilon_q<\min\{3a\lambda-11\lambda^2,\ 1/2-3\lambda^2\},
\tag{34}
\]
by the orthogonal-score Lipschitz bound. This margin tends to zero with \(h\). Cell labels suffice to locate these common anchors when the identity-address receiver is available. They do not expose the address itself.

Full ray information is nevertheless needed among refinements of the old cells for the complete fixed-address guard or duration signature. For example, at the three \(q_m\)'s the same \(b_r=(r,r)\), \(r=(1-i+j+k)/2\), has scores \(U_{52},U_{84},U_{76}\). They are distinct legal values. For \(b_*=(s,(1-i-j+k)/2)\), (15) gives
\[
a\lambda+7\lambda^2>0,\quad
\lambda^2-2a\lambda<0,\quad a\lambda-5\lambda^2>0,
\tag{35}
\]
with the positive scores below one. Conjugating this address by powers of \(k\) singles out each phase in turn. Transport to every cell therefore separates each pair of its rays. This necessity concerns the full addressed signature, not the smaller support information of Theorem 5.

**Theorem 6 (stationary address line).** Let \(W_\xi^E\) be the literal laboratory address marginal under \(Q_\xi\), and \(W_\xi^P\) the pending-address marginal under \(P_\xi\), averaging the full source orbit. For their corresponding parity means \(C_\xi^E,C_\xi^P\),
\[
W_\xi^E(b)=\frac{1+C_\xi^E\chi(b)}{64},\qquad
W_\xi^P(b)=\frac{1+C_\xi^P\chi(b)}{64}.
\tag{36}
\]
Every entry is strictly positive at every finite member and finite component. The original \(\rho\)-mixtures have the same form.

Indeed, covariance (13) and uniform source averaging make either \(W\) invariant under independent \(\Gamma\) actions on the two sign triples. Each product-positive or product-negative triple class has four elements and is transitive under even sign changes. Thus \(W\) is constant on four 16-address sectors indexed by \((\prod\alpha,\prod\beta)\). Inversion preserves the score at each source, and therefore both the epoch and roof-weighted pending sums. It exchanges \((+,+)\) with \((-,-)\), and \((+,-)\) with \((-,+)\). There remain two 32-address constants. Normalization and the definition of \(C\) give (36). Diagonals of both triple products are legal at the seed; a distance-one pair of each opposite-product orientation is also legal. Sector transitivity then supplies a positive-weight source for each literal address. Uniform source mass, finite positive weights and positive roofs imply full support. Hence \(|C_\xi^E|,|C_\xi^P|<1\).

This pooling has lost the common cell anchor coordinates. If the receiver actually supplies the complete published one-XOR operator \(A_1\), including normalization, then \(A_1\chi=0\) makes all vectors (36) produce exactly the uniform comparison data. Those identity-auxiliary data are \(I_4/4\) or raw \(1/8\). The uniform vector is a comparison in the inverse problem; it is not a substituted native sampling kernel.

**Theorem 7 (bias and limits with the original gain).** Let \(r=r_\xi\), \(S_h=\log(1/\delta)/\Delta\), \(d=d_2\), \(c=33/50\), \(L_-=\log(50/17)\), and \(R_h=c/U_{12}<2/3\). Then
\[
1-C_\xi^E\le24R_h^{s_\xi},\qquad
1-C_\xi^P\le24(L_-/\delta)R_h^{s_\xi}.
\tag{37}
\]
Both means tend to \(+1\) uniformly in \(\xi\) as rational \(h\downarrow0\). At fixed \(h\), both tend to \(+1\) along actual supported heights tending to infinity. They remain below one at every finite height. No height moment is required.

There are 24 legal odd terms, each at most \(c^{s_\xi}\), and two maximal even terms \(U_{12}^{s_\xi}\). Their ratio bounds odd epoch mass by \(12R_h^{s_\xi}\). In the pending numerator every odd roof is below \(L_-\), while the denominator is at least \(2\delta U_{12}^{s_\xi}\); this gives the second bound. These are direct duration-weighted estimates, not an epoch probability renamed as a pending law. Positive legal odd terms give strict upper means below one.

For uniform limits, \(\delta\sim12h^2,\ \Delta\sim40h^2\) by the elementary logarithm limit. Also \(s_\xi\ge S_h\) and \(R_h<2/3\), so \(R_h^{S_h}/\delta\) tends to zero faster than any fixed power of \(h\). Explicitly its logarithm is at most
\(-\log(3/2)\log(1/\delta)/\Delta+\log(1/\delta)\).
This tends to minus infinity even after adding any multiple of \(\log(1/h)\). The fixed-\(h\), large-height conclusions follow from \(s_\xi\to\infty\). The bounds are uniform before mixing, so they survive any normalized occurrence mixture in the specified sampling convention. Rare conditioning on long age or future events can change the pending law and is not covered by that pending concentration assertion.

Useful all-\(h\) lower bounds follow independently from the maximal gap:
\[
C_\xi^E\ge\frac{1-31\delta^r}{1+31\delta^r}
 \ge\frac{1202}{1295},\qquad
C_\xi^P\ge\frac{1-31(d/\delta)\delta^r}
 {1+31(d/\delta)\delta^r}
 \ge\frac{1016}{1481}>0.
\tag{38}
\]
There are at most 62 nonmaximal terms, all with roof at least \(d\), versus two maximal terms. Their epoch/maximal ratio is at most \(31e^{-s_\xi\Delta}=31\delta^r\). For pending weights, \(t e^{-s_\xi t}\) decreases for \(t\ge d\), since
\(s_\xi d\ge\log(1/\delta)d/\Delta>1\). The pending ratio is at most \(31(d/\delta)\delta^r\). Put \(z=h^2/D^2\le1/10000\); inequalities
\(t\le-\log(1-t)\le t/(1-t)\) give
\(\delta\le3/2497\) and \(d/\delta<5\).
The two fractions in (38) then follow by substitution. Odd mass is contained in nonmaximal mass, proving the bounds even when their numerators are estimated this way.

The same monotonicity gives
\(m_\xi\le\delta+31d\delta^r\), so
\(1\le m_\xi/\delta\le1+155\delta\).
Consequently stationary instruction intensity satisfies
\[
\mathcal I_h=\sum_\xi\rho_\xi/m_\xi\le1/\delta,\qquad
\delta\mathcal I_h\longrightarrow1,\qquad
\mathcal I_h\sim1/(12h^2).
\tag{39}
\]
For odd completions the exact component intensity is \(p_{\xi,-}^E/m_\xi\), so
\[
\mathbb E_{P_h}N_-(0,T]\le
 \frac{12T}{\delta}R_h^{S_h}.
\tag{40}
\]
Thus fixed raw windows contain an asymptotically negligible expected number of odd completions despite the divergent total instruction intensity. This is compatible with a growing-bandwidth observation protocol and does not supply hardware throughput.

**6. Exact fibres, noisy data and finite-record limits.**

Let \(A_1\) denote normalization and every allowed ideal one-XOR expectation row of the identity-seed instrument in book coordinates. Reuse the published exact premise
\(\ker A_1=\operatorname{span}\{\chi\}\). It is not a rank assertion for the old \(q_h\) output instrument.

**Theorem 8 (support-constrained inference).** For normalized nonnegative \(p\), its entire exact-data fibre is
\[
p+t\chi,\qquad -\min_{\chi=+1}p_j\le t\le\min_{\chi=-1}p_j.
\tag{41}
\]
The parity interval is
\[
[C-64\min_+p,\ C+64\min_-p],\qquad C=\chi\cdot p.
\tag{42}
\]
If \(p\) has a zero in each class, the fibre is a singleton. In particular this applies to actual native outgoing-address distributions conditioned on a current old cell, whenever a matched identity-address receiver measures that distribution. It includes unknown internal phase and any actual posterior on \(\xi\).

Equality of data is exactly a difference \(t\chi\). Since \(\sum\chi=0\), normalization imposes no further restriction. Coordinate nonnegativity gives precisely (41). At an even zero it forces \(t\ge0\); at an odd zero it forces \(t\le0\). The common anchors of Theorem 5 supply both. A single zero and nonnegativity alone give only one inequality. One known anchor suffices only if the candidate class also enforces equality to zero at that coordinate; then \(p'_e=p_e=0\) forces \(t=0\). For (36) the unrestricted compatible parity interval is instead exactly \([-1,1]\), since its two class minima are \((1+C)/64,(1-C)/64\).

There is a useful blindness statement even without the identity rank certificate. At any fixed nonzero real seed \(q\), each \(T_bq\) coordinate is a sign polynomial of degree at most two; normalization is constant because \(T_b\) is orthogonal. Every linear real-density or raw-population row is quadratic in these coordinates and has Boolean Fourier degree at most four. Wires and flips preserve degree. One XOR substitutes a target sign by minus the product of control and target signs, increasing each character's degree by at most one. Hence every such row with at most one XOR has degree at most five, orthogonal to the six-way character \(\chi\). This proves blindness of linear rows for every fixed seed. It does not identify their entire kernel away from identity, nor authorize applying those controls to the old execution.

For calibrated noisy inversion, on the contrast space
\[
V_0=\{r:\mathbf1\cdot r=0,\ \chi\cdot r=0\}
\]
choose a finite spanning one-XOR matrix and a certified bound
\(\|r\|_\infty\le L\|A_1r\|_\infty\). Suppose a feasible normalized decoded \(p'\) has data error at most \(\eta\) from the actual \(p\). Decompose
\(p'-p=t\chi+r\), \(r\in V_0\). Then \(\|r\|_\infty\le L\eta\).
The two true zero anchors and \(p'\ge0\) give \(|t|\le L\eta\), whence
\[
|\chi\cdot(p'-p)|\le64L\eta,\qquad
\|p'-p\|_\infty\le2L\eta.
\tag{43}
\]
If each anchor has leakage at most \(\zeta\), replace these by
\(64(L\eta+\zeta)\) and \(2L\eta+\zeta\).
No numerical \(L\) or \(h\)-uniform calibration is presumed.

Alternatively set \(r_0=p-(C/64)\chi\). If an estimate satisfies
\(\|\widehat r_0-r_0\|_\infty\le e\), then
\[
\widehat C=32[-\min_+\widehat r_0+\min_-\widehat r_0]
\]
has error at most \(64e\) under both exact zeros. Each minimum is 1-Lipschitz and the true minima are \(-C/64,C/64\). If both class minima of \(p\) are only promised in \([0,\zeta]\), add \(32\zeta\).
The exact fibre width for such a nearly anchored \(p\) is at most \(128\zeta\); this width is a different quantity from a parity estimator's error.

Finite measured records are not exact expectation equations. For independently repeated fixed-\(p\) preparations with response \(R_s(o\mid j)\), a finite count record has likelihood proportional to
\(\prod_{s,o}(R_sp)_o^{n_{so}}\); compatibility merely requires positive probability for each observed outcome. Zero observed counts do not imply zero probability. Confidence sets require their declared sampling assumptions, systematic calibration bounds and an inverse norm.

At fixed \(h\), every finite-height component has the same legal address support and strictly positive probabilities there. Thus a fixed nonnegative response column has positive mean exactly when it is nonzero on at least one legal address, independent of height. This prevents exact almost-sure finite-data identification of varying height parameters merely by making the expectation operator injective.

More strongly, conditional signed addressed laws on any bounded raw-time window, with the latent mark unobserved, are mutually absolutely continuous for any two finite supported heights. There are at most \(1+T/\delta\) completions in a window of length \(T\). Their source/edge/age density is positive on the same legal edge-phase support by (26), and each finite continuation contributes positive kernel factors. Roof inequalities and half-open support are height independent. Splitting into the finitely many possible word lengths proves equivalence. Projection to old labels and a common mark-independent normalized receiver preserves equivalence. An almost-sure decoder equal to two different fixed values under equivalent measures cannot exist: the event on which it equals the first value has probability one under both. This includes exact recovery of a nonconstant component parity mean from one finite record. Nonconstancy follows from \(C_\xi^E<1\) at each finite height and its limit one on unbounded supported heights; unboundedness here uses the separate zero-counting input, not RH alone.

Equal \(|\gamma|\) signs and multiplicity copies have identical entire conditional old laws, including own means and suspensions. A receiver depending only on that old law and mark-independent randomness cannot distinguish those original marks even with arbitrarily long access. Posterior resampling within the height fibre reproduces proportions, not the identity of the retained occurrence. Infinite-horizon height estimation, growing experiments and an additional mark port have separate scopes.


**7. Two different raw-time receivers.**

**Theorem 9 (three-colour temporal receiver).** There is a map from the old centre label to \(\mathbb Z/3\) such that on every actual transition
\[
\chi(B)=+1\iff Z_{\rm after}=Z_{\rm before}.
\tag{44}
\]
A deterministic grid \(t_0<\cdots<t_M\) with maximum actual gap strictly below \(\delta\) therefore gives exactly
\[
N_-(t_0,t_M]=\sum_{j=1}^M1_{\{Z_{t_j}\ne Z_{t_{j-1}}\}}.
\tag{45}
\]
It counts negative-parity completions, including the completion of an initially pending edge. It does not count invisible positive completions or read pending parity.

To construct the colour, let \(Q_8=\{\pm1,\pm i,\pm j,\pm k\}\).
It is normal in \(H\), and \(H/Q_8\) has order three, generated by \(sQ_8\);
\(s^3=-1\). Let \(\pi:H\to\mathbb Z/3\), \(\pi(s)=1\).
The four conjugates of \(s\) by \(Q_8\) are exactly the factors with sign product \(+1\); the other four positive-real factors are their inverses. Hence
\(\pi(A_\alpha)=\prod_i\alpha_i\) modulo three. Signs vanish under \(\pi\), so a centre ray has well-defined colour. At state \(gq_h,\ g=(L,R)\), (17) gives
\(Z=\pi(L)-\pi(R)\). Executing \(b\) changes this by
\(\prod\alpha-\prod\beta\), zero exactly when \(\chi=+1\).
Assign an arbitrary colour to tip, which never occurs on this carrier.

Consecutive completions are at least \(\delta\) apart. Each
\((t_{j-1},t_j]\) contains at most one; holding preserves colour and a single completion changes it exactly when odd. This proves (45) pathwise, including right-end seams under the half-open convention. The initial residual may be arbitrarily small; no epoch reset is assumed. Three colours are necessary within equality-test quotient receivers: the legal odd three-cycle in Section 8 visits all three colours with an odd edge between each pair, so merging any pair misses one edge. This is not a global hardware minimum.

With actual query-time errors bounded by \(e_t\), nominal mesh \(\eta\) suffices for the one-completion-per-interval property if \(\eta+2e_t<\delta\) and ordering is retained. The exact count then concerns the actual endpoint window. A change from nominal \([0,T]\) can involve negative completions in two endpoint bands of total length at most \(4e_t\), with stationary probability at most \(4e_t\sum\rho_\xi p_{\xi,-}^E/m_\xi\) by the intensity formula. A per-query label-error bound \(e_y\) gives failure probability at most \((M+1)e_y\) by a union bound, without independence; one erroneous colour can affect at most two summands. The number of exposures is of order \(T/\eta\), with one previous colour stored. As \(h\to0\), \(\delta\to0\); fixed-query convergence statements do not cover this growing grid.

The other receiver is Theorem 4's completed-roof classifier. If every completion and the full duration between its two registered seams are known, classify each by (31) and multiply or count as required. Timestamp errors \(e_t\) and additional duration error \(e_c\), in raw units, suffice if \(2e_t+e_c<m_0\). From an arbitrary cut the first residual is not a full roof and is excluded unless its beginning is separately registered. This receiver can classify positive as well as negative completed instructions, but its complete seam register is extra information. A uniform band margin does not provide that register or an \(h\)-uniform temporal resolution.

**8. Three actual native one/two consumers.**

These are positive-probability histories of (8), not freely programmed instructions. Every example begins at the same actual \(q_h\) and retains the same occurrence. Prefix selection changes its posterior as in (27). All other outcomes remain in the original law.

**Consumer I: a completion invisible to both old labels and parity.**
Let \(F=T_{s,s}\). Since \(s^3=-1\), \(F^3=I\) on signed quaternions and
\(F^2=T_{\bar s,\bar s}\). Define
\[
q_0=q_h,\quad q_1=a+\lambda(3,1,2),\quad
q_2=a+\lambda(2,3,1).
\]
One native 0, \((\bar s,\bar s)\), takes \(q_0\) to \(q_2\).
Two chronological native 63's, \((s,s),(s,s)\), take \(q_0\) through \(q_1\) to the same signed \(q_2\). Each leg has
\[
u=a^2+11\lambda^2=1-3\lambda^2=U_{12}\in(0,1).
\]
Their raw totals are \(\delta\) and \(2\delta\). All three old labels are
\(([1],d_0)\); every displayed instruction is even. Thus endpoint, old label and parity do not supply a completion counter.

Put \(k_\xi=U_{12}^{s_\xi}/Z_\xi>0\).
Conditional epoch probabilities are \(k_\xi\) and \(k_\xi^2\).
At a P8 cut with source \(q_0\) and age \(v\in[0,\delta)\), the respective ray densities are \(k_\xi\,dv/(144m_\xi)\) and
\(k_\xi^2\,dv/(144m_\xi)\); completion times are
\(\delta-v\) and \(2\delta-v\). Use 288 for a specified signed lift.
Neither age nor residual has been reset.

For a fixed pre-choice epoch posterior \(\nu\),
the one- and two-letter probabilities are \(\mathbb E_\nu k_\xi\) and
\(\mathbb E_\nu k_\xi^2\), not \((\mathbb E_\nu k_\xi)^2\).
Their difference from refreshed two-step sampling is
\(\operatorname{Var}_\nu(k_\xi)\). It is strictly positive if the posterior supports two distinct absolute heights. Indeed
\[
k(s)=\frac1{2+\sum_{\text{nonmaximal legal }b}
 e^{-s(\tau_b-\delta)}}
\]
is strictly increasing: at least one legal distance-one address is nonmaximal. Finite legal histories from a full positive prior retain positive likelihood at all heights. The existence of distinct, unbounded heights is supplied separately by the zero-counting interface.

An added nonbackacting state-projector test at \(3\delta/2\) distinguishes the epoch-prepared words: the direct route is still at \(q_2\), since any next roof is at least \(\delta\), and the two route is at \(q_1\). Testing \(P(q_2)\) gives probabilities 1 and \(U_{12}^2\). This needs a state tap, calibrated time, known initial phase, reference preparation and the specified test. It is not old49 inference or cloning of an unknown state. Its probability gap and time margin vanish with \(h\). Direct duration separation with error at most \(e\) per branch requires \(2e<\delta\).

**Consumer II: history parity does not descend to a signed endpoint.**
Let \(t=(1+i+j-k)/2,\ b=(s,t)\), native and book 62 (word 332),
and \(b^\dagger\) native and book 1 (word 001). Both have \(\chi=-1\).
Every \(A_\alpha\in S\) satisfies
\(A_\alpha^2=-\bar A_\alpha,\ A_\alpha^3=-1\).
Consequently \(T_b^2=T_{b^\dagger}\) and \(T_b^3=I\), with the paired minus signs cancelling. Hamilton multiplication gives
\[
\begin{split}
p_1=T_bq_0&=(a/2-2\lambda,\ a/2+3\lambda,\ -a/2,\ a/2-\lambda),\\
p_2=T_{b^\dagger}q_0=T_bp_1
 &=(a/2+\lambda,\ a/2,\ -a/2+3\lambda,\ -a/2-2\lambda).
\end{split}
\tag{46}
\]
Orthogonality and \(T_b^3=I\) give equal overlaps for
\(q_0\to p_1,\ p_1\to p_2,\ q_0\to p_2\):
\[
v=a^2/2-a\lambda=1/2-a\lambda-7\lambda^2,\quad
1193/2500<v<1/2.
\tag{47}
\]
The lower bound uses \(a\le1,\lambda\le1/50\), with strictness from \(h>0\) and \(D>1\). All steps are strictly legal. Put \(\tau=-\log v\).
The single \(b^\dagger\) and the double \(b,b\) have the same signed endpoint \(p_2\), totals \(\tau\) and \(2\tau\), but accumulated parity \(-1\) and \(+1\). Repeating \(b\) a third time returns exactly to \(q_0\), with three odd completions. This proves that accumulated address parity is not a multiplicative endpoint invariant, even before passing to rays. More generally, for any odd legal native address at any source, the same order-three identity and orthogonality make its inverse single step and its double forward step legal with equal per-leg overlap, equal signed endpoint, opposite accumulated parity and durations \(\tau,2\tau\).

The detector labels are
\[
A=([1],d_0),\quad
B=([(1+i-j+k)/2],d_3^{\rm ax}),\quad
C=([(1+i-j-k)/2],d_2^{\rm ax}).
\tag{48}
\]
For verification, the centre-relative imaginary vectors at \(p_1,p_2\), divided by \(\lambda\), are \((2,-3,-1)\) and \((-3,1,-2)\); their winning absolute dot is 6. Their centres are the indicated \(\lambda=0\) half-units, with unique winners by Lemma 1. They have colours \(-1,+1\), starting at colour zero. The cycle therefore visits all three colours as used in Theorem 9.

With \(k_\xi=v^{s_\xi}/Z_\xi>0\), epoch word probabilities are \(k_\xi,k_\xi^2\).
At a P8 cut restrict source \(q_0\) and age \(z\in(0,\delta)\).
The direct density is \(k_\xi\,dz/(144m_\xi)\), the double density
\(k_\xi^2\,dz/(144m_\xi)\).
The terminal times are \(\tau-z,2\tau-z\).
On the double event the queries \(0,\tau,2\tau\) give \(A,B,C\): the next roof is at least \(\delta>z\), so no third completion intervenes. On the direct event \(Y_\tau=C\), without a claim about its later state. Integrating gives positive event contributions
\(\delta k_\xi/(144m_\xi)\) and \(\delta k_\xi^2/(144m_\xi)\).
A seam register plus the roof receiver, or a sufficiently fine old-centre grid for negative counts, distinguishes one from two negative completions over the respective route intervals. An endpoint-only measurement does not.

This example has a uniform legal-overlap margin and \(\tau>\log2\), but it does not provide a uniform chance of the selected word: \(k_\xi\) can tend to zero at large heights. Epoch recognition, word matching, clock calibration and any physical fork or reset remain additional access.

**Consumer III: a matched-posterior stationary clock comparison.**
Let \(r=(1-i+j+k)/2\), \(b_+=(r,r)\), native 27/book 15,
and \(b_-=(\bar r,\bar r)\), native 36/book 48.
The signed action \(\operatorname{Ad}_r(x,y,z)=(-y,z,-x)\) gives
\[
q_1=a+\lambda(-2,3,-1),\quad
q_2=a+\lambda(-3,-1,2),\quad
T_{b_+}q_0=q_1,\quad T_{b_+}q_1=q_2=T_{b_-}q_0.
\tag{49}
\]
All three relevant overlaps are
\(a^2+\lambda^2=1-13\lambda^2=U_{52}\).
One inverse and two forward instructions therefore have common signed endpoint and durations \(d=d_2\) and \(2d\). The old labels are
\[
A=([1],d_0),\quad B=([1],d_2^{\rm ax}),\quad
C=([1],d_1^{\rm ax}),
\]
since the axis scores for the three imaginary vectors are respectively
\((6,0,2,4),(0,2,6,4),(2,6,0,4)\), times \(\lambda/\sqrt3\).
Every displayed address is even.

For an exact P8 comparison, define
\(E_D=\{X_0=[q_0],\,B_{\rm pend}=b_-,\,B_{\rm next}=b_+\}\)
and
\(E_T=\{X_0=[q_0],\,B_{\rm pend}=b_+,\,B_{\rm next}=b_+\}\).
The extra return on \(E_D\) is included explicitly to match likelihood and control its second seam. Put \(k_\xi=U_{52}^{s_\xi}/Z_\xi\).
On both events (26) gives density \(k_\xi^2\,dz/(144m_\xi)\) for
\(0\le z<d\), so
\[
P_h(E_D)=P_h(E_T)=\frac d{144}
 \sum_\xi\rho_\xi k_\xi^2/m_\xi>0.
\tag{50}
\]
The same posterior in both is proportional to
\(\rho_\xi k_\xi^2/m_\xi\); it is generally not \(\rho\).
Conditional residual \(R=d-z\) is uniform on \((0,d]\), independent of that posterior, and the second seam is at \(R+d\).

For \(0<t<d\), no second completion occurs before the query. Thus
\[
\mathcal L(Y_t\mid E_D)=(1-t/d)\delta_A+(t/d)\delta_C,\quad
\mathcal L(Y_t\mid E_T)=(1-t/d)\delta_A+(t/d)\delta_B,
\tag{51}
\]
with total variation exactly \(t/d\); at \(t=d/2\) it is \(1/2\).
A comparison coupling may draw the same retained \(\xi\) from this posterior and the same \(R\), and use the corresponding original conditional continuations. It compares two supported conditional histories; it is not simultaneous programmable execution on one old trajectory. Before \(t\) the completion-count distributions agree. The timed old label supplies the distinction.

Recognizing \(E_D,E_T\) requires the latent source phase and actual address history, or extra heralding access. Offline conditioning does not turn them into old sensors, and their conditional laws do not replace the all-outcome P8 law. With query error \(e<d/2\) and per-branch label-law TV error \(\eta\), testing label \(C\) gives separation at least
\(1/2-e/d-2\eta\). Centre-score gap is at least
\((a-6\lambda)/2\), and winning-axis gap is \(2\lambda/\sqrt3\).
On the entire stated domain,
\[
\frac{a-6\lambda}{2}
 =\frac{1-12h-14h^2}{2(1+14h^2)}
 \ge\frac{4393}{10014}>0,\qquad
 \frac{a-6\lambda}{2}\longrightarrow\frac12
 \quad(h\downarrow0).
\]
Indeed \(1-12h-14h^2\ge4393/5000\) and
\(2(1+14h^2)\le5007/2500\) for \(0<h\le1/100\), proving
the uniform bound. At each of \(q_0,q_1,q_2\), the winning centre
score is \(a\). The largest competing half-unit score is
\((a+6\lambda)/2\), attained by matching the imaginary signs; it
exceeds every other axial score, which is at most \(3\lambda\).
Thus this bound is the actual centre-score gap for all three states.
Their winning and runner-up axis scores are \(6\lambda/\sqrt3\)
and \(4\lambda/\sqrt3\), respectively. The winning-axis gap is therefore
\(2\lambda/\sqrt3\sim4h/\sqrt3\), and
\[
d=-\log\left(1-\frac{52h^2}{(1+14h^2)^2}\right)\sim52h^2.
\]
The roof asymptotic follows from \(-\log(1-z)/z\to1\) as \(z\downarrow0\).
The axis gap and raw-time scale vanish as \(h\downarrow0\);
the centre-score gap stays uniformly positive and tends to \(1/2\).
There is no uniform preparation, heralding or clock cost.

**9. A sufficient same-actual-address auxiliary realization.**

Let \(\overline P_h(d\xi,d\omega)=\rho_\xi P_\xi(d\omega)\) retain the entire old marked sample. Add a classical nondemolition port for the address already selected by the old process, at specified epochs or for the actual pending edge at a specified cut. For a cell-conditioned weight target add its current old label; Theorem 5 then suffices for support recovery without a full-ray tag. A source frame or phase is needed for the complete addressed signature or Consumer I's registered state test, as stated there.

For a copied native \(B\), prepare a separate identity register and execute \(T_{WfW^{-1}(B)}1\) only on that register. Its real or raw response is the published identity column for \(f(W^{-1}B)\). The old source still executes \(T_B\) with its original roof, gain and history. Keeping all outcomes, choose a normalized response kernel \(R(dz\mid\xi,\omega)\). For finite accesses it can be the product of calibrated instrument kernels and exogenous setting probabilities. Consistent kernels on a countable access sequence define the corresponding extension. Set
\[
\widetilde P_h(d\xi,d\omega,dz)
 =\overline P_h(d\xi,d\omega)R(dz\mid\xi,\omega).
\tag{52}
\]
For every bounded measurable \(F\) of the whole old marked sample,
\[
\int F\,d\widetilde P_h
 =\sum_\xi\rho_\xi\int F(\xi,\omega)
   \left[\int R(dz\mid\xi,\omega)\right]P_\xi(d\omega)
 =\int F\,d\overline P_h.
\tag{53}
\]
This proves exact projection for the same \(\xi\), all signs and copies, the complete two-sided addressed history, source holding, all clocks and roofs, own means, pending ages and residuals, half-open seams and every repeated old exposure. It also proves preservation when appending deterministic temporal readouts of the old record. It assumes no feedback or pausing of the old coordinate; a model with feedback needs its own law proof.

For the raw parity instrument, choose \(o\) uniformly from four settings independently of the current draw, and measure a fresh auxiliary outcome. On product-positive raw slots in basis order \((--+),(-+-),(+--),(+++)\), define
\(G=2(1,-1,-1,1)\), and let \(G=0\) on the other four slots. Then
\[
S=4(-1)^{\operatorname{popcount}(o)}G,\quad |S|\le8,\quad
\mathbb E[S\mid B]=\chi(B)
\tag{54}
\]
by (23). In lexicographic eight-slot order the nonzero slot indices are
1,2,4,7. Conditional on a stored whole old path and independent auxiliary trials, Hoeffding gives
\[
P\left(\left|N^{-1}\sum_iS_i-
 N^{-1}\sum_i\chi(B_i)\right|>\epsilon\ \middle|\ \omega,\xi\right)
 \le2e^{-N\epsilon^2/128}.
\tag{55}
\]
This estimates the empirical parity of those actual addresses, without IID native addresses. For fresh epochs, conditioning before each draw gives mean \(C_\xi^E\) by (29); the bounded martingale version of the same Hoeffding argument gives the same tail about \(C_\xi^E\), conditional on \(\xi\). One path estimates its retained component, not the prior-averaged mean. Direct bits \(\chi(B_i)\in\{\pm1\}\) have the sharper tail \(2e^{-N\epsilon^2/2}\). Independent whole-path preparations with original occurrence distribution, or another justified design, are required for prior-mean sampling. Copies of a single address estimate that address's response and cannot substitute for fresh native draws.

These inequalities follow by applying the bounded-range exponential moment inequality at each step and then Markov's inequality, optimizing the exponential parameter; a variable with conditional range length \(b-a\) has centred moment bound \(\exp(t^2(b-a)^2/8)\). Here the lengths are 16 and 2, yielding (55) and the direct-bit bound. Conditional trial independence suffices for the stored-path version; constant conditional mean suffices for the fresh-epoch martingale version.

Systematic error remains separate. Four separately measured raw settings with per-used-population error \(\epsilon\) give \(32\epsilon\) by (23). Per-setting total-variation calibration error \(\nu\) in the random-offset experiment gives bias at most \(16\nu\), since \(G\)'s oscillation is four, multiplied by four. An L1 probability error \(\eta\) per setting instead gives bias at most \(8\eta\). Shot tails require the declared calibrated response model.

The extra port copies a classical instruction, not an unknown spinor. Physical address access, no backaction, identity preparation, settings, detector calibration, resets, storage, absence of biased losses, buffering and throughput are extra premises. A dropped-outcome or acceptance-only distribution is a conditional experiment and does not satisfy (53) for the whole old law. If the address bits are already readable, direct parity is the smaller sufficient receiver; full tomography is useful for the full 64-weight target or a prescribed optical interface. Temporal colours and registered roofs have their distinct access requirements, so no global minimum across apparatus classes follows.


**10. Arithmetic bins and a common-address obstruction.**

Define \(\psi(t)=\sum_{n\le t}\Lambda(n)\), including prime powers and natural logarithms. For \(x>0\), let \(y_j=x(1+j/64)\), \(0\le j\le64\), and
\[
M_j=\psi(y_{j+1})-\psi(y_j),\quad
W=\psi(2x)-\psi(x),\quad p_j^A=M_j/W
\tag{56}
\]
when \(W>0\). Bins are open left and closed right. These are \(\Lambda\) masses, not the distinct \(\Lambda(n)/n\) weights in other script helpers.

The exact analytic premise used here is the named bound
\[
\mathcal B_\psi(C,X_0):\quad
C>0,\quad X_0\ge1,\quad
|\psi(t)-t|\le C\sqrt t\,\log^2t
\quad\text{for every real }t\ge X_0.
\tag{57}
\]
The source invokes a RH Chebyshev/Schoenfeld supplier. Its complete numerical constant and threshold theorem are not supplied as a checked body here. Thus (57), or an explicit bound on all 65 endpoints, remains a separately named conditional input. No unspecified numerical Schoenfeld threshold is asserted. The frozen RH input remains established; the additional typed analytic implication is a distinct matter.

For \(x\ge X_0\), set \(E=C\sqrt{2x}\log^2(2x)\) and require \(x>2E\).
Writing \(e_j=\psi(y_j)-y_j\) gives
\(M_j=x/64+e_{j+1}-e_j\), \(W=x+e_{64}-e_0\ge x-2E\).
Since \(\chi(j)\) has 32 signs of each kind, summation by parts gives
\[
W C_A=\chi(63)e_{64}-\chi(0)e_0+
 \sum_{j=1}^{63}[\chi(j-1)-\chi(j)]e_j,\qquad
 C_A=\sum_j\chi(j)p_j^A.
\tag{58}
\]
The published 42-change count supplies coefficient norm \(2+2\cdot42=86\), so
\[
|C_A|\le86E/(x-2E)\longrightarrow0.
\tag{59}
\]
The count and its published finite circuit certificate are suppliers, not new computations.

The stronger deterministic-permutation statement does not need that count. For any permutation \(\pi\) of the bins, the sign sequence
\(a_j=\chi(\pi(j))\) is still balanced and has at most 63 changes. The same algebra gives
\[
\left|\sum_j\chi(\pi(j))p_j^A\right|
 \le B_A(x):=128E/(x-2E)\longrightarrow0.
\tag{60}
\]
This is uniform over every deterministic permutation chosen for the given parameters, including a different permutation at each \((h,x)\).
It does not cover a recoding chosen from the realized native address, its random history or a correlated selection event.

For every bin,
\[
|p_j^A-1/64|\le e_x:=\frac{65E}{32(x-2E)}.
\tag{61}
\]
Indeed the numerator after subtracting \(W/64\) has absolute value at most \(2E+2E/64\). Every bin is positive if \(x/64>2E\).
Under the one-XOR kernel premise, its compatible parity width is
\(L_x=64(\min_+p^A+\min_-p^A)\), so
\[
\max(0,2-128e_x)\le L_x\le2,\quad L_x\to2,
\]
while the actual arithmetic parity tends to zero. Receiver insufficiency is distinct from knowing an arithmetic formula or supplying an empty-bin promise.

The reported short-bin example at integers 65 through 128 has 17 occupied bins, 47 empty bins, with 25 even and 22 odd empty bins, and parity
\(-0.231656555444\ldots\).
At \(x=65536\) all 64 bins are reported positive, parity
\(-0.00939734446\ldots\), and compatible width about \(1.82278\).
The spectral recovery uses a reported 17905 positive ordinates below 16384 and a tail certificate. These numerical facts, occupied-bin recoveries, determinants and settings remain source-reported; they do not establish a native preparation or finite experimental precision.

**Theorem 10 (obstruction with exact domain).** Let a native address have either the stationary epoch marginal or the stationary pending marginal of the unchanged original law. Let an arithmetic address have (56), with any deterministic bin permutation as in (60). For every coupling of these two marginals,
\[
P(\chi(B_N)\ne\chi(B_A))\ge
 \frac12|C_N-C_A|,\qquad
\|\mathcal L(B_N)-\mathcal L(B_A)\|_{\rm TV}
 \ge\frac12|C_N-C_A|
\tag{62}
\]
in the specified common dictionary. In particular at epochs use
\(C_N\ge1202/1295\), and at pending cuts use \(C_N\ge1016/1481\);
subtract \(B_A(x)\) and take the positive part for finite lower bounds.
Along every admitted joint limit \(h\downarrow0,\ x\to\infty\),
\[
\liminf P(\text{parity mismatch})\ge1/2.
\tag{63}
\]
At fixed \(h\), the same conclusion holds componentwise along unbounded supported height and \(x\to\infty\).

For \(\{\pm1\}\)-valued \(U,V\),
\(|\mathbb EU-\mathbb EV|\le\mathbb E|U-V|=2P(U\ne V)\).
The event \(\chi=+1\) also gives the TV inequality. Apply Theorem 7 and (60). The finite bounds are uniform in all original \(a_0,u_0\) and retained signs/copies because they hold before mixing. Equation (63) follows with no equation relating \(x,h,\gamma,\kappa\) or time. It forbids exact common-address identification whenever the displayed lower bound is positive, hence forbids a whole-marked-law identification requiring that address relation. It does not assert that every coupling is impossible; couplings exist with the required mismatch. An additional arithmetic auxiliary register can coexist with the original coordinate by (52), but cannot also be that same native address with incompatible marginals.

There is a separate fixed-source obstruction. Once every arithmetic bin is positive, no bijection can make its law equal a native law conditioned on a known source or cell, since the latter has the two illegal zeros of Theorem 5. This conclusion requires positivity under the same conditioning that the proposed common-law bridge uses. An unconditional arithmetic positivity report is not a theorem about an arbitrary history-conditioned joint experiment. Stationary native source pooling has full address support, so this particular support argument is not promoted to that different marginal.

**11. RH, Cayley observation and the actual common-family method.**

RH supplies the exact unit-circle step
\[
z_\gamma=\frac{(1/2+i\gamma)-1}{1/2+i\gamma}
 =\frac{\gamma^2-1/4+i\gamma}{\gamma^2+1/4},\quad |z_\gamma|=1,\quad
\Theta(\gamma)=\operatorname{sgn}(\gamma)\,2\arctan\frac1{2|\gamma|}.
\tag{64}
\]
The modulus follows by squaring the two numerator coordinates.
The principal angle lies in \((-\pi,\pi)\), is signed, and
\(\gamma=\tfrac12\cot(\Theta/2)\).
This does not supply a native phase sensor.

For the special allowed preparation \(a_0=1/2,u_0=0\), assume separately conjugate multiplicities, a finite positive Li/Cauchy sum and the supplied Li identities. With each distinct positive height \(g\) listed once and multiplicity \(m_g\), put
\[
D_g=g^2+1/4,\quad L=\lambda_1=\sum_{g>0}m_g/D_g.
\]
All signed copies give \(\sum_\xi D_{|\gamma_\xi|}^{-1}=2L\).
The actual prior normalizer in (6) is \(Z_{1/2}(0)=L\), and the angular pushforward is
\[
\mu=\sum_{g>0}\frac{m_g}{2LD_g}
 (\delta_{\Theta(g)}+\delta_{-\Theta(g)}).
\tag{65}
\]
Each copy has weight \(1/(2LD_g)\); multiplicity is not inserted twice.
Using positive-occurrence vectors \(V_n=(1-z_g^n)\) with real Hilbert inner product and the supplied \(\lambda_n=\|V_n\|^2\),
\[
4L-\lambda_2=\sum_{g>0}m_g/D_g^2,\qquad
S=\int\cos\theta\,d\mu
 =1-\frac1{2L}\sum_{g>0}m_g/D_g^2
 =\frac{\lambda_2}{2L}-1<1.
\tag{66}
\]
Indeed \(|1-z_g|^2=1/D_g\), \(|1+z_g|^2=4-1/D_g\).
These computations use the separate Li identities; RH alone is not their convergence, Hadamard factorization, normalizer or counting theorem. For general \(a_0,u_0\), the correct signed angular mass is
\(a_0m_g/[Z_{a_0}(u_0)(a_0^2+(u_0-\sigma g)^2)]\)
at \(\sigma\Theta(g)\), with its own baseline \(\sum\rho_\xi\cos\Theta(\gamma_\xi)\).

A common-realization condition is essential even with the special marginals. Assume a first-height bound giving \(\theta_1=\Theta(\gamma_1)<\pi/2\), and let actual phases \(X,Y\), on one probability space, each have half-angle law \((\Theta/2)_*\rho\), with \(|X|,|Y|\le\theta_1/2\).
The trigonometric identity
\(\cos(X+Y)\cos(X-Y)=(\cos2X+\cos2Y)/2\) gives
\[
\mathcal D_C:=\mathbb E\cos(X+Y)-S
=\mathbb E[\cos(X+Y)(1-\cos(X-Y))]
\ge\cos\theta_1\,\mathbb E[1-\cos(X-Y)]\ge0.
\tag{67}
\]
Because \(\cos\theta_1>0\) and \(|X-Y|<\pi\), equality holds exactly when \(X=Y\) almost surely. For \(0<d\le\theta_1\), monotonicity of \(1-\cos t\) on \([0,\pi]\) gives
\[
P(|X-Y|\ge d)\le
 \mathcal D_C/[\cos\theta_1(1-\cos d)].
\tag{68}
\]
There is no global positive angular separation of all height labels, since their angles accumulate at zero.

On the same original marked sample, the two deterministic extensions
\((X,Y)=(\Theta_\xi/2,\Theta_\xi/2)\) and
\((\Theta_\xi/2,-\Theta_\xi/2)\) have identical half-angle marginals under (65), and identical entire old records. Their sum-cosine means are respectively \(S\) and 1. An oriented common-reference equation and a response law on that same realization are therefore additional premises. The second convention reverses reference; it does not redraw \(\xi\). A constant response with mean \(S\) is not a faithful conditional sensor for \(\cos(X+Y)\).

There is a precise obstruction for one proposed old49 sensor. At fixed admitted \(h\), any fixed finite query set \(E\) of diameter \(T\) has, at height \(g\),
\[
\|\mathcal L_{h,g,E}-U_E\|_{\rm TV}
 \le \min\{1,31T\delta^{-1}e^{-\kappa_h\Delta g}\},
\tag{69}
\]
where \(U_E\) repeats a uniform occupied label at every query.
Nonmaximal epoch mass is at most \(31e^{-\kappa_h\Delta g}\);
the terminal-age argument of Section 4 makes its completion intensity at most this divided by \(\delta\). On the same path, if no nonmaximal completion occurs between the first and last query, every completed maximal move preserves the cell, so the record is constant. A union/intensity bound proves (69), with no initial-pending penalty: a long edge that does not complete holds the same source, and one that does complete is already counted. This is the supplied calibration argument applied to the actual law, not a changed waiting model.

Thus for any fixed bounded \(f\),
\[
|\mathbb E_{h,g}f-C_f|
 \le62\|f\|_\infty T\delta^{-1}e^{-\kappa_h\Delta g},\quad
 C_f=48^{-1}\sum_{y}f((y)_{t\in E}).
\tag{70}
\]
The separately supplied counting interface
\(N_+(T)=T[\log(T/(2\pi))-1]/(2\pi)+O(\log T)\),
with compact finiteness and finite multiplicities, gives unbounded actual heights. If a single fixed \(f,E,h\) had conditional mean
\(\cos\Theta(g)=1-1/[2(g^2+1/4)]\) at every supported height, taking those heights to infinity would force \(C_f=1\), then bound an algebraic deficit by the exponential in (70). This is impossible since
\(e^{\alpha g}/(g^2+1/4)\to\infty\) for \(\alpha>0\).
For zero diameter or no queries the mean is height independent already.
This rules out that exact fixed finite-query implementation. It does not rule out the temporal protocol with an \(h\)-dependent fine grid, a growing horizon, unbounded statistics or added spectral apparatus. Repeated query times still use one label.

The frozen RH proof method has another exact common-object requirement. The supplied declarations Data.exists_family_covolumeSq_le and Data.integral_forms_long, used by the global star_inequality, concern admissible arithmetic Data \(D\). Write
\[
d=\mathrm{rowDim}>0,\quad H=\mathrm{mainHeight},\quad
R=\mathrm{remainder},\quad \mathcal B=\mathrm{budget},\quad
L=(\log b)\mathcal B.
\]
The upper supplier gives one and the same independent row family
\(y:\mathrm{Fin}\,n\to\mathrm{rows}\), with
\[
n\ge(1-4/b^2)d,\quad
\mathrm{IndexLe}(y,\delta_{\rm ind}),\quad
\delta_{\rm ind}\le5d\log(1+b^2)\mathcal B,
\]
and, at every complex automorphism \(\sigma\),
\[
\mathrm{covolumeSq}(\Theta1\circ y,\sigma)
 \le\exp[n(H-mR+L)].
\tag{71}
\]
The lower declaration consumes that same \(n,y,\delta_{\rm ind}\) and all-conjugate bound, giving
\[
d(H-3L)\le n(H-mR+L)+2\delta_{\rm ind}.
\tag{72}
\]
The source's near-full dimension and crude-height bounds yield
\[
d(H-3L)\le d[H-mR+L+4x^{99}
 +10\log(1+b^2)\mathcal B].
\]
Only after independently proving \(d>0\) does the source divide by \(d\) and cancel the common \(H\); admissible scales then give
\[
mR\le(\log b)^2\mathcal B.
\tag{73}
\]
Two separately attainable covolumes, equal numeric ranks, or independent height estimates cannot be substituted for the joint family in (71)–(72).

The supplied primeError is the weighted residue-class expression
\[
\sum_{\nu\le x}\Lambda(\nu)(1-\chi_K(\nu))
 1_{\nu\equiv1\pmod M}(1/\nu-1/x)
 -\log x/\varphi(M)-\operatorname{Re}\mathrm{logDerivMean}(1).
\]
The source's eventually_primeError_le_rpow, for its Parameters and
\(0<\epsilon/6,\ \epsilon<1/100\), gives an eventual one-sided bound
\(x^{8\epsilon-1/2}\). It is not (57) or an absolute \(\psi-x\) bound.
The separate one-sided zero-free criterion uses its actual unit residue class, prime and coprimality hypotheses.

A sufficient method-transfer interface would supply actual native-linked admissible Data, that same row family/index/all-conjugate covolume and independently positive dimension, together with an independently proved same-source/history/clock relation
\(J=c_0R+\eta\), \(c_0\ge0,\ |\eta|\le e\).
For \(m>0\), reuse (73) then yields
\(J\le c_0(\log b)^2\mathcal B/m+e\).
The observable relation must be proved from the native variables, not defined by the desired bound. No such native Data or relation is supplied here; their nonexistence is not claimed. In particular the present parity obstruction must be satisfied by any bridge proposing that \(J\) identify the arithmetic and native address readouts.

**12. Exact Omega carriers, clock errors and remaining applicability.**

The supplied Omega interfaces preserve the following distinct objects.

- Omega.Ternion.RayEquiv concerns nonzero integer quaternions and equality after common nonzero integer scales of either sign. The heap is \(a\bar b c\). triad_left_absorption concludes RayEquiv, not equality of raw representatives.
- Ternion.kappa is squared normalized dot. Its congruence and heap invariance conclude IntRatio.Equivalent under their nonzero/ray premises.
- PythSpinor has a positive radius and a square-norm certificate. Equivalent is signed cross-multiplication with positive radii, so antipodes remain distinct. For \(h=p/q\), \(p,q>0\), Phi at \((q,p,2p,3p)\) has numerator
\((q^2-14p^2,2pq,4pq,6pq)\) and radius \(q^2+14p^2\); coordinate division is exactly (3).
- spin_affine identifies signed dot with \(2\kappa_{\rm spin}-1\), as IntRatio.Equivalent; quadratic_kernel identifies its square with projective fidelity. Squaring loses the sign needed for (4).
- Cayley3D.Ad acts on RatVec3. ad_dot concludes IntRatio.Equivalent for nonzero quaternion input; ad_scale gives RatVec3.Equiv; ad_hom_eq gives its stated representative equality with nonzero inputs. These do not assert surjectivity from a parameter chart onto all real rotations.
- QuaternionComparisonModel uses real unit quaternions and the affine reading \((1+\langle x,y\rangle)/2\). Its two-point homogeneity supplies arbitrary real unit factors taking equal-reading pairs to one another. It supplies neither a literal Hurwitz controller nor native roof/history transport.
- QuaternionFractran.Step is right-only exact integer multiplication and scalar division, \(p\ne0,\ \psi A=pq\). Equal norms need not imply equal enabling. It is a different legality relation from (4).
- The public PhaseGate select_normalized_phase requires a prime flag, work norm coprime to it, coprime rotor denominators, a nonincreasing index list containing the selected exponent, and rotor norm equal to denominator squared. It selects the flagged right rotor and gives normalized work times that rational unit rotor. Its conversion helpers are private. That source chooses the official Mathlib backend. No bilateral P7/P8 compiler, arbitrary complex phase control, strict-backend result or axiom-closure replay follows from it.

A simple protocol calculation in the identity prototile also illustrates the limits of endpoint language. For \(q_0=1,\ q_1=(1+i)/\sqrt2,\ q_2=i\), the direct rank-one final test has probability zero. The intermediate accepted branch has final joint probability
\(|\langle q_0,q_1\rangle|^2|\langle q_1,q_2\rangle|^2=1/4\).
The complementary intermediate branch contributes another \(1/4\), so unread binary measurement gives \(1/2\). Full raw-slot pinching instead gives \(1/8\), since the initial and final encoded populations are each \(1/8\). Selected acceptance and an unread instrument are different observables. This identity-seed experiment has neither the free native carrier nor its signed strict clocks. A single native legal step cannot reach an orthogonal endpoint, directly from (4); the one/two relations in Section 8 are legal nonorthogonal factorizations, not a proof of general orthogonality equivalence.

For a used legal overlap, error \(e_u<\min(u,1-u)\) preserves its guard and gives
\[
|-\log\widehat u+\log u|
 \le e_u/(u-e_u).
\tag{74}
\]
This follows by integrating \(1/t\) between \(u\) and \(\widehat u\).
Errors add over ordered roofs, with the initial age error counted once.
Queries need their resulting total timing error smaller than their distance to seams. The maximal upper-guard margin \(1-U_{12}\) is of order \(h^2\); axis gaps are of order \(h\). Thus no fixed absolute tolerance is uniform over the whole family.

With unchanged legal support, if each log weight has error at most \(\beta\), its weight ratio lies in \([e^{-\beta},e^\beta]\), and normalizing gives probability ratios in \([e^{-2\beta},e^{2\beta}]\). Hence TV is at most \(\min(1,e^{2\beta}-1)\), and parity bias at most twice that. A sufficient error budget when the roof and exponent vary is
\(\beta=s\,e_\tau+\tau_{\max}e_s+e_se_\tau\).
Unbounded supported heights and the \(h\)-dependent gain prevent promoting a fixed absolute apparatus error to a uniform kernel guarantee.

A receiver clock \(t_R=c\,t_{\rm raw}+b+e(t)\), \(c>0\), requires a known conversion and a bound on \(e\). For endpoint duration differences, two timestamp errors contribute \(2\sup|e|/c\) in raw units, in addition to roof, preparation and drift errors. Algebraic conjugation of an operation does not assign zero physical cost to its implementation.

At an epoch, \(N\) actual roofs cost between \(N\delta\) and \(NL_h\). From a stationary cut, after excluding the first partial edge, completing \(N\) fresh instructions costs its actual residual plus their roofs, at most \((N+1)L_h\) and at least \(N\delta\). Neither estimate bounds waiting for a chosen rare word or source condition. Equation (39) is an expected stationary throughput, not a deadline guarantee. Arithmetic \(x\) and bin width, zero cutoff, native \(h,\gamma,\kappa\), native completions, settings 7/11 or four parity reads, fresh draws, auxiliary shots, preparation/reset/processing and receiver proper time are distinct resources. Serial backpressure, event loss or pausing changes the old clock unless a separate preservation proof is given.

The mathematical repairs have precise endpoints: cell-conditioned native weights are recoverable from matched complete one-XOR expectations and the proved anchors; pooled native parity needs another receiver or extra source information; temporal old-centre records count negative completions at sufficient bandwidth; registered full roofs classify instruction parity; an actual-address auxiliary supplies the published instrument while preserving every old coordinate. None supplies an arithmetic replacement for the original source, a hidden occurrence-sign port, physical phase calibration or the missing common arithmetic row family. Those are the remaining exact bridges, with the original native contract retained.

**Sources and licenses.**

[S1] Segmented Octant Clocks and Prime Readouts, especially the quantum-prototile, gate-tomography and native-address-controls passages, and its accompanying prime-octant-log-clock source, Books revision 16ccf12a28cedb28b75a17cacec2cc241ef92954. Its finite ranks, determinants, 7/11 settings, four-flip identity, 42 changes and numerical/spectral certificates are reused as source-reported results. The actual functions native_seed_outputs, Hamilton multiplication, verify_native_address_controls, verify_gate_tomography, prime_bins and the projector/measurement definitions fix (18)–(23) and (56).

[S2] A nonstatic reflection-positive limit in the original native raw clock, definitions G1–G14, proof G18–G46 and P4–P8; owning written Hurwitz, reachability, registration and channel sources at Books revision 7542ceedb66eb2dc19cbd5222d92442b1179017e. Lemma 1 reuses those general written facts and derives the finite geometry needed here. Its unrelated finite-query limit and reflection conclusions are not new results of this application.

[S3] The observed boundary of the unchanged native holding law, formulas (44)–(47), supplies the fixed-address cell distinctions. Native Cayley calibration from the original finite query record supplies the occurrence/Cayley dictionary and finite-query calibration obstruction; its public Cayley/Li sources are at Books revision 4e5805e88e0c75936f71b9584ffbba5c452955e1. Rational-h native dynamics and the norm-294 registered orbit, Sections 4 and 7, supplies the general full-law transport and normalized-extension principles. Its norm-294 apparatus is not identified with the present native process.

[S4] OmegaMath Ternion/Heap/Core, Fidelity and Spinor; Geometry/Cayley3D/Adjoint; Computability/QuaternionFractran. The supplied bodies fix the exact relations stated in Section 12. The native calibration identifies the Core/Fidelity/Spinor source revision c64650600c048fead65474535c97ea3586d63c28. QuaternionComparisonModel, QuaternionTwoPointHomogeneity and OmegaFractranPhaseGate are the supplied D5 source bodies; no unsupplied revision or import-closure verification is inferred. The OmegaMath notices declare Apache 2.0. The D5 headers do not independently supply every repository-level licensing detail.

[S5] D5/S3/Zeros/GRH and its New/Main, New/Endgame/LongForms and New/Endgame/PrimeError bodies. The global RH declaration is the existing frozen supplier for (7) and (64). The upstream attribution is Levent Alpöge's proof with Claude, grh-lean revision 72fead102f663d5c7a407964a13dc0cf9d977207, with Apache 2.0 notice and the supplied adaptation attribution. Main/LongForms fix the same-family telescope (71)–(73); PrimeError fixes its distinct weighted remainder. Nonvanishing, compact finiteness, counting, Li/Hadamard and the exact quantitative \(\psi\) bound retain their separate source or conditional-input status. No additional prose-snapshot redistribution license is specified by the supplied notices.
