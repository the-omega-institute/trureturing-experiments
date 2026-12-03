# A same-shell CKM sign test at conjugate Riemann zeros

Use the destination-row transport on the fixed nineteen-point Behrend shell, the positive spectral projector in the \(R=\omega\) character for every all-left charge, and the real single-orbit Higgs insertion. At the first Riemann zero the directed cubic gives \(J_{\rm CKM}(+\gamma_1)\in- [5.7639280272478,5.7639280272479]\times10^{-11}\) and \(J_{\rm CKM}(-\gamma_1)\) in the reflected positive interval. Both branches have the same singular values and CKM moduli. This is a conditional written derivation and a directed interval certificate. [Certificate](certificate.json) · [Replay](replay.py)

## Conjugating the zero at fixed oriented transport

Use the full degree diagonal and all 135 undirected unit edges. For \(i\to j\), write \(U_{ij}(\gamma)=g_{ij}e^{i\gamma \ell_{ij}}\) for the original Berry factor and signed clock length. Set \(H_q[j,i]=-U_{ij}^q\) and use the conjugate for the reverse entry. Keep \(g_{ij}\), the orientation, and the five charges \(q=(-4,-3,1,2,6)\) fixed. The site reflection \(J(x,y,z)=(y,x,z)\) conjugates \(g_{ij}\) and preserves the clock address. Thus \(T=JK\), with site conjugation \(K\), gives \(TH_q(\gamma)T^{-1}=H_q(-\gamma)\). This operation acts within each signed charge block. Since \(JRJ=R^{-1}\) and \(T\) is antilinear, \(R(Tv)=T(R^{-1}v)=\omega Tv\) when \(Rv=\omega v\). Plain \(K\) sends this character to \(R=\bar\omega\). The oriented shell and source use \(R(x,y,z)=(y,z,x)\). [Shell and locking](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-geometric-baryon-triality.md) · [Transport and all-left conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md)

Restrict to the six-dimensional \(R=\omega\) block. For any real polynomial \(p\), put \(D_q(\gamma)=p(H_q(\gamma))-p(H_q(-\gamma))\). Then \(TD_q(\gamma)T^{-1}=D_q(-\gamma)=-D_q(\gamma)\). Hermitian spectral calculus pairs every nonzero \(\lambda\) with \(-\lambda\). On a gapped block this gives
\[
P_{q,+}(-\gamma)=T P_{q,+}(\gamma)T^{-1}=I_6-P_{q,+}(\gamma),\qquad \operatorname{rank}P_{q,+}(\pm\gamma)=3 .
\]
With a kernel, the complementary formula subtracts the zero projector as well. The first-zero test certifies the gap for all five charges for \(p(s)=s^3\) and \(p(s)=s^3+s\). The existing density-one statement is for the original unit-charge cubic and the positive-ordinate marginal. [First-zero orientation and cubics](https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md) · [Density-one scope](https://github.com/the-omega-institute/trureturing-experiments/blob/a4651d9548b1f6b9fd591f99fd4ca1e69c99de4f/experiments/ch39-omega-research/replay/ch39-cubic-signature-density.md)

## Single Higgs insertion and the weak current

Let \(S_L K,S_R K\) represent \(T\) on the left and right **all-left** site coordinates. Use the ordered pairs \((1,-4),(1,2),(-3,6)\). Set \(L_\gamma=H_{q_L}(\gamma)^{\mathsf T}\), \(N_\gamma=H_{q_R}(\gamma)\) and use the Hermitian pencil with diagonal \(L_\gamma,N_\gamma\) and off-diagonal \(hB,hB^\dagger\), where \(h\) is real. In the normalized orbit basis the locked source is the rank-one bilinear \(B=-5ee^{\mathsf T}\) at the \((13,13,23)\) orbit. Its site form is fixed by \(J\overline B J=B\). In general all-left coordinates the condition is \(S_L^{\mathsf T}B S_R=\overline B\). The corresponding antiunitary on the pencil is \(\operatorname{diag}(\bar S_L,S_R)K\), because the upper block lives on the row dual. [Source and kinetic conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md)

If \(p(s)=\sum_k a_k s^k\), the upper derivative at \(h=0\) is
\[
 W_\gamma=\sum_{k\ge1}a_k\sum_{\ell=0}^{k-1}L_\gamma^\ell B N_\gamma^{k-1-\ell},
 \qquad W_{-\gamma}=\bar S_L\,\overline{W_\gamma}\, S_R^\dagger .
\]
This is the single-insertion derivative at fixed external frames. For the real directed response \(W_\gamma^{\rm odd}=W_\gamma-W_{-\gamma}\), one has both \(W_{-\gamma}^{\rm odd}=-W_\gamma^{\rm odd}\) in fixed shell coordinates and \(W_{-\gamma}^{\rm odd}=\bar S_L\,\overline{W_\gamma^{\rm odd}}\,S_R^\dagger\). In particular the linear insertion cancels from \(W^{\rm odd}\). The polynomial's linear term can still change the external projector through \(D_q\).

For either response form \(Y_\gamma=E_{L,\gamma}^{\mathsf T}W_\gamma E_{R,\gamma}\) with the corresponding replacement of \(W\) for the directed response. If \(E_{q,-\gamma}=S_q\overline E_{q,\gamma}U_q\) for unitary \(U_q\), direct substitution gives
\[
 Y_{-\gamma}=U_L^{\mathsf T}\overline{Y_\gamma}U_R .
\]
In \(T\)-paired frames the relation is simply complex conjugation for both responses. Applying \(T\) only to the external frames while holding \(W_\gamma^{\rm odd}\) fixed would supply an extra minus. The physical comparison changes the frames and the response together. The physical Dirac right frame is the conjugate of the right all-left frame, with conjugate hypercharge and \(R\)-character. In the mass-term convention \(-\bar q_L M_Dq_R+\mathrm{h.c.}\), \(M_D=\overline{Y}\). Consequently the left squared-mass operator \(K_f=\overline{Y_f}Y_f^{\mathsf T}\) obeys \(K_f(-\gamma)=U_L^\dagger\overline{K_f(\gamma)}U_L\).

With the canonical weak current the up and down sectors share their charge-one left frame and thus the same \(U_L\). Positive singular values and \(|V_{ij}|^2=\operatorname{Tr}(\Pi_i^u\Pi_j^d)\) are even. In increasing mass order use \(V_{ij}=\langle u_i,d_j\rangle\) and
\[
 J_{\rm CKM}=\Im\operatorname{Tr}(\Pi_u\Pi_d\Pi_c\Pi_s)
             =\Im(V_{ud}V_{cs}\overline V_{us}\,\overline V_{cd}).
\]
The quartet is conjugated, so the signed \(J_{\rm CKM}\) is odd. Nondegenerate masses fix the flavor projectors used here. Degenerate spectra still obey the singular-value statement, with mixing defined only up to the rotations of the degenerate subspaces. On the different \(T\)-invariant arithmetic light space the directed response can be made purely imaginary, with real left mass-squared operators and zero \(J_{\rm CKM}\). [Arithmetic-space control](https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md)

## Actual-zero certificate and finite weighted sample

The first-zero dyadic endpoints have full-strip counts \(0,1\) and Hardy \(Z\) signs \(-,+\). The replay encloses its height \(14.13472514173469\ldots\), obtains the strict positive frames independently at the two signs, and verifies their antiunitary relation. It evaluates the same real source for the charged leptons and both quark sectors. For each polynomial and response the signs below are strict. The nonzero directed cubic result at positive ordinate also agrees with the earlier one-sided certificate. [Earlier one-sided calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/certificate.json)

| Polynomial | Insertion | \(J(+\gamma_1)\), rounded | \(J(-\gamma_1)\), rounded |
| --- | --- | ---: | ---: |
| \(s^3\) | Forward | \(-1.2092112520\times10^{-14}\) | \(+1.2092112520\times10^{-14}\) |
| \(s^3\) | Reflection-odd | \(-5.76392802725\times10^{-11}\) | \(+5.76392802725\times10^{-11}\) |
| \(s^3+s\) | Forward | \(-1.2064293159\times10^{-14}\) | \(+1.2064293159\times10^{-14}\) |
| \(s^3+s\) | Reflection-odd | \(-5.77756448261\times10^{-11}\) | \(+5.77756448261\times10^{-11}\) |

The external direct 1 TeV comparison uses \(J\in[3.15,3.31]\times10^{-5}\) in the ordered CKM convention above. Positive model ordinate gives the opposite first-zero sign. Negative ordinate gives the benchmark sign and a magnitude about \(5.5\times10^5\) below the benchmark lower edge for the directed cubic. The certificate fixes the lattice, Berry signs, transport, polynomial, real insertion, weak current and flavor ordering before the comparison. An absolute match requires the physical map from clock and Berry orientation to the fixed external CP convention, as well as kinetic and scale matching. Selecting an arc or sign after inspecting the CKM target would be a fitted assignment. [External 1 TeV parameters, Table 2](https://arxiv.org/html/2510.01312v2#Sx1.T2) · [Pinned benchmark conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md)

For a finite illustration use all ten positive ordinates through height \(50\) and the fixed neutral-return weight \(W(t)=\operatorname{sinc}^4((t-1024)/128)+\operatorname{sinc}^4((t+1024)/128)\). With \(p(s)=s^3\) and the directed response, \(\sum WJ\in[7.89545213301951,7.89545213301952]\times10^{-10}\) and \(\sum WJ/\sum W\in[1.88939970176932906,1.88939970176932907]\times10^{-7}\). This prefix of the neutral-return window is an arithmetic average of the signed observable, with no physical population law implied. The first and second positive zeros already give opposite signs. [Weight source](https://github.com/the-omega-institute/trureturing-experiments/blob/31a3360bbac4e72767b4f10b344f66482c8b2904/experiments/ch39-omega-research/standalone/ch39-grounded-site-prime19-window/README.md) · [Per-zero enclosures](certificate.json)

## Ensemble and physical time orientation

For a probability law pairing \((+\gamma,-\gamma)\) with equal weights at fixed real couplings, Berry orientation and prescription, every integrable odd signed quartet cancels in the ensemble average. In particular \(\mathbb E[J]=0\) and, for the above finite example with both signs included, \(\mathbb E[WJ]=0\). Conditioning on a fixed ordinate and its orientation retains the nonzero signal in the certificate. Conditioning on positive ordinates retains the stated nonzero weighted mean in that finite sample. Even statistics such as \(\mathbb E[|J|]\) can also survive. These are averages of observables evaluated in each branch.

For each gapped conjugate pair \((P_+(+\gamma)+P_+(-\gamma))/2=I_6/2\). It has trace three. An equal incoherent ensemble of the two normalized projector states has density \(I_6/6\). Each component still carries three positive modes. The averaged operator gives half occupation on all six directions and is no longer a sharp family projector. Inserting it into \(2P-I\) would give Wilson mass zero in the character, outside the two gapped kernels used for the count.

A positive-frequency restriction requires an oriented physical clock or time translation and a state, boundary condition, or dynamical selection that fixes its relative orientation to the Berry data and to the external flavor CP convention. For example, with the convention \(e^{-i\omega t}\), a specified time generator and its positive-energy state can distinguish frequency signs if the microscopic model derives the identification of \(\omega\) with the shell clock. A symmetric action could instead need a dynamical selection of one of two conjugate sectors. The symmetric pair of zeta ordinates and CP-even thresholds give equal weights to the two sign alternatives under the assumed ensemble. A mathematical decision to list positive ordinates leaves the physical orientation and its population law undetermined.

## Scope across the four questions

| Question | Effect of \(\gamma\mapsto-\gamma\) in this model | Derivation still required |
| --- | --- | --- |
| Q1 · Gauge and Higgs | Pairing preserves the positive heavy masses \(M\lambda^+\) at fixed units and the real Dynkin weights. The sharp one-loop logs and fixed light-flow comparison are even. The original fixed benchmark uses \(u=1-[2(\gamma^2+1/4)]^{-1}\), so its prescribed scale, equal couplings and light-flow inputs are even as well. Both first-zero branches give a projected mismatch greater than \(3.3056\) including the pinned light flow. | Physical bridge masses, gauge and Higgs matching, higher orders, and the electroweak and Higgs scales from the action. |
| Q2 · Chirality and families | Three positive directions per charge survive, with complementary carriers within \(r=1\). At unit links in the assigned free overlap kernel this gives three free Dirac cones. | Dynamical character and sign selection, exclusion of mirrors and other characters, and the interacting Weyl operator, measure and index. |
| Q3 · Flavor and proton | The charged singular values and CKM moduli are even, with the signed quartet reversed. The fixed residual character selection for local operators has the same hypotheses in both branches since \(T\) preserves \(r=1\). The parity test covers the specified charged vertices. | Physical time orientation, kinetic and Yukawa matching, neutrino flavor, and an interacting measure preserving the residual symmetry for proton stability. |
| Q4 · Gravity and vacuum | The specified bare Regge Planck scale is \(v/g_{\rm low}\) times \(\sqrt{(2\pi/\mathrm{geom})(\gamma^2+1/4+30+2/15)}\), with constant \(\mathrm{geom}=3\sqrt5/2\). The fixed signed proper-time sums \(S_0=\sum g_i E_3(m_i^2/Q^2)\) and \(S_R=\sum\alpha_i E_2(m_i^2/Q^2)\) have the same masses and signed multiplicities. Thus the local vacuum coefficient including its sign, and the induced curvature coefficient, are even at fixed prescription. At the fixed first-zero cutoff the cubic gives \(\rho_{\rm loop}/Q^4\simeq-0.708344084\) on both branches. | A stable Lorentzian helicity-two limit and absolute Newton and vacuum normalization from the action. |

The Q4 statement is for the local parity-even proper-time coefficients with the same curvature couplings, regulator, and bare and tree volume terms. Complex determinant phases or new CP-odd gravitational couplings require separate inputs. The count of complete original questions solved by a common no-fit action remains \(0/4\). [Common thresholds](https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-first-zero-common-cubic/README.md) · [Free overlap](https://github.com/the-omega-institute/trureturing-experiments/blob/7badc8183762647835a77b384e02cd71df8c2822/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md) · [Residual character rule](https://github.com/the-omega-institute/trureturing-experiments/blob/98a499eb0be7564f441624e8eb1f9238c3939a89/experiments/ch39-omega-research/replay/ch39-baryon-selects-character.md) · [Bare Regge formula](https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/replay/ch39-common-shell-planck-scale.py) · [Signed vacuum prescription](https://github.com/the-omega-institute/trureturing-experiments/blob/ad295515918240fc9a79257c8d428bd4bb870049/experiments/ch39-omega-research/standalone/ch39-locking-gravity-supertrace/README.md)

## Replay

Run from the experiment repository with Python 3.12 and `python-flint==0.9.0` (FLINT 3.6.0). The replay requires the three Git objects below. A shallow checkout can fetch their exact IDs. The program verifies the pinned source hashes and checks both height signs for the fixed-parameter matrix, spectral, and threshold equalities. The 256- and 320-bit invocations give the same certificate. Decimal endpoints in the certificate are integer strings divided by \(10^{\text{decimal places}}\).

~~~sh
git fetch --no-tags --depth=1 origin \
  ad295515918240fc9a79257c8d428bd4bb870049 \
  44565c709255232978daa86b7b553019b312918c \
  7badc8183762647835a77b384e02cd71df8c2822
lab=experiments/ch39-omega-research/standalone/ch39-zero-conjugation-flavor-sign
python3 -B "$lab/replay.py" --repo . > "$lab/recomputed.json" &&
  diff -u "$lab/certificate.json" "$lab/recomputed.json"
~~~
