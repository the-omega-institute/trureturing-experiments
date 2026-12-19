# Folded cap 1293 with several prefix-free parents

The R254 mass budget extends to containers specified at multiple prefix-free parents. Two complete five-record parents can satisfy the same budget even though they require 18 six-record cylinders, beyond R254's limit of 17. A fixed mixed profile also gives an exact five-versus-six threshold for the union-mass calculation.

Use the registered record-deterministic nine-symbol model at paid cap 1293, the fixed supported public label, signed frame, assignment \(+1\), and the precommitted larger-allowance schedule. Erasures cost one attempt and early decisions freeze under padding. Release both R137 conditional floors at \((5,1)\), \(u=(7,2)\), and \(v=(8,3)\). At the other 33 two-record prefixes starting in 5 through 8, each worst good-port conditional risk stays at or above its R137 directed lower endpoint minus \(1/6000000\). First-record continuations 0 through 4 and the continuation at \((5,1)\) are arbitrary. On the common padded 1291-record suffix, \(D\) is the event that the controller accepts at \(u\) and rejects at \(v\). The reverse disagreement is arbitrary. Write \(N\), \(S\), and \(\overline S\) for the attained null, attained signal, and enclosing signal row banks. [Landed #3435 proof and inherited folds](https://github.com/the-omega-institute/trureturing-experiments/blob/13d805964918b1f6573da3dc940d7c330d7c6699/experiments/quantum-geometry/replay/folded-singlet-cap1293-single-cylinder.md) · [Six-record profile certificate](folded-singlet-cap1293-multiple-cylinders.md)

## Combining parent caps

Take a fixed, finite prefix-free set \(P\) of suffix words, called principal parents here. At \(p\in P\), allow at most \(k_p\) distinct extensions by \(m_p\) more records, with \(|p|+m_p\le1291\) and \(0\le k_p\le9^{m_p}\). A complete parent \([p]\) uses \(m_p=0,k_p=1\). All extensions have the indicated length at their own parent. The container \(E\) is the union of the selected descendant cylinders and may be chosen separately for each policy. Require \(D\subseteq E\).

For \(H=N,S\), let \(q_N=8/25\) and \(q_S=9/50\). Set \(x_H(p)=\min(1,k_p q_H^{m_p})\) at each principal parent. Give a child outside the occupied prefix tree value zero. At a proper ancestor \(z\) of a principal parent, proceed from deeper prefixes to shallower ones and put
\[
x_N(z)=\max_{n\in N}\sum_{j=0}^8 n_jx_N(zj),\qquad
x_S(z)=\max_{s\in\overline S}\sum_{j=0}^8 s_jx_S(zj).
\]
Write \(U_H=x_H(\emptyset)\). The disjoint extension cylinders below a principal parent each have conditional mass at most \(q_H^{m_p}\), by applying the column bound at every supported full raw past. The conditional mass of their union is also at most 1. At each ancestor, condition on its next retained symbol. The child bounds hold at each compatible full raw past, and the next-symbol row belongs to the corresponding hull. Backward induction therefore gives \(P_H^*(E)\le U_H\), where the star denotes the worst probability under legal hypothesis-\(H\) laws. One may replace the bound at any principal parent by any smaller bound proved uniformly over its admissible extensions.

Suppose every parent has \(k_p\le 2^{m_p}\) or uses all \(9^{m_p}\) extensions as its cap. The null formula is then the exact supremum over both containers and legal laws. For the first kind of parent choose \(k_p\) tails from \(\{3,4\}^{m_p}\) and paste \(N_0\), which gives each symbol probability \(8/25\). For the full cap, take the complete cylinder with conditional mass 1. At each proper ancestor paste a maximizing attained null row independently after all compatible full raw histories. For signal, the analogous construction uses tails from \(\{7,8\}^{m_p}\), with mass \(9/50\) per symbol under every attained signal row. The exact optimum in the attained bank is the same recursion with \(S\) in place of \(\overline S\). It equals the legal optimum whenever that value agrees with the enclosing upper bound. A sufficient condition for equality is \(x_S(z0)\le x_S(z1)\) at every proper ancestor in the enclosing recursion, since each extra enclosing row transfers symbol-1 mass to symbol 0. For first-symbol parents with \(m_p=5\) and counts \(k_p=k_j\), this recovers R254's profile formulas within its \(k_j\le32\) range and gives a valid enclosing upper bound for an unbalanced profile as well.

For \(a=809539/13750809539\), \(f=9/500\), \(c=4592547/250000000\), and the landed excess \(\delta\), the two same-mask folds give
\[
 C(B_0)\ \ge\ \frac1{100}+(1-a)\bigl(\delta-\min(cU_N,fU_S)\bigr)
 \qquad\text{when } C(A_0)\le\frac1{100}.
\]
Indeed, the two anchors share their hypothesis-wise suffix-law families. The null acceptance difference and signal rejection difference in the appropriate directions are each at most \(1_D\) pointwise. The difference of their separate suprema is bounded above by the supremum of the corresponding pointwise difference. Use the resulting \(A_u-A_v\le U_N\) and \(B_v-B_u\le U_S\) in the respective landed folds, take the stronger floor, and charge \(C(r)=a+(1-a)r\). In particular \(U_S\le 413343/3125000000=(9/50)^5(7/10)\) preserves R254's uniform miss floor. Any uniform bound with \(\min(cU_N,fU_S)<\delta\) gives a strict exclusion at the two \(1/100\) caps.

## Complete parents above R254's cylinder count

Use the R137 controller outside \(u,v\), accept precisely \(E\) at \(u\), and reject at \(v\). The 33 controlled continuations then meet both inherited floors and \(D=E\). For each witness in this note, evaluate two levels of null row maxima with the exact worst null mass at \(u\), zero at \(v\), and the R137 directed null uppers at the other two-record leaves. This gives the common charged-size upper bound
\[
 \frac{275016130665152417085260891}{27501619078000000000000000000}<\frac1{100}.
\]

| Complete parent cylinders in \(E\) | Six-record cylinders required | Exact \(P_N^*(E)\) | Exact \(P_S^*(E)\) |
| --- | ---: | ---: | ---: |
| \([17777]\cup[37777]\) | 18 | \(6561/19531250\) | \(6561/62500000\) |
| \([1773]\cup[37773]\) | 90 | \(19116/9765625\) | \(30861/312500000\) |

The signal upper bounds equal the attained signal values. In the first row, all interior digits have mass \(q_S\) and the maximizing first-row joint mass on symbols 1 and 3 is \(1/10\). In the second row, both first-symbol column maxima \(1/25\) and \(3/50\) occur in \(S_1\), and the two remaining products are \(q_S^2(3/50)\) and \(q_S^3(3/50)\). The null masses follow from the attained tree recursion. Both signal masses are below R254's uniform budget. The two witnesses each span distinct first symbols, which excludes single-cylinder containment in #3435. Every six-record word has positive support under a pasted null law. Their expansions consist of disjoint supported six-record cylinders, so any depth-six union containing either disagreement needs every displayed expansion word. R254's 17-cylinder theorem therefore gives strictly less coverage among size-admissible controllers.

## An exact cutoff for one mixed profile

Allow the complete parent \([1773]\) and at most \(k\) distinct six-record descendants of \([3777]\). Write \(q=9/50\) and \(r=4/25\). The four two-record tails in \(\{7,8\}^2\) each have conditional probability at most \(q^2\). Every other two-record tail has probability at most \(qr\), since all other columns of \(\overline S\) are at most \(r\). For \(k=5,6\) the exact supremal conditional mass is \(4q^2+(k-4)qr\). To attain it, take \(77,78,87,88\), then \(75\) for \(k=5\) and both \(75,76\) for \(k=6\). Row \(S_0\) supplies the two peak and two subpeak probabilities. Multiplying by the reach of \([3777]\) and adding the complete parent gives the exact uniform signal mass
\[
 \frac{1}{25}q^2\frac{3}{50}+
 \frac{3}{50}q^3\bigl(4q^2+(k-4)qr\bigr).
\]
Row \(S_1\) attains both first-symbol weights jointly and supplies the final symbol 3 on the complete branch.

At \(k=5\) this mass is \(520263/3906250000\), which is strictly below \(\delta/f\) and above the R254 signal budget. The charged miss floor for all containers in this profile is
\[
\frac{7741030173167284773280522228097609519894748019}
     {774101758948535523387609000000000000000000000000}>\frac1{100}.
\]
The attaining container requires 86 supported six-record cylinders. At \(k=6\) the attaining example has exact null and signal masses \(895293/488281250\) and \(559629/3906250000\). Both weighted losses exceed \(\delta\), and the example meets the charged-size cap under the R137 construction. Because the classes grow with \(k\), this gives a sharp uniform cutoff at five descendants for this profile's union-mass calculation. Cap-1293 feasibility at the enlarged premise remains open by this argument.

Even two complete five-record parents cannot be admitted by separate per-parent budget checks alone. Each of \([22222]\) and \([52222]\) separately has null and signal worst mass \((4/25)^5\), below the R254 signal budget. Their union has exact worst mass \(2(4/25)^5=2048/9765625\) under each hypothesis. Row \(N_3\) for null and \(S_2\) for signal maximize both first-symbol weights jointly, and both supply mass \(4/25\) to the remaining symbol 2. The union's smaller weighted mass is \(4608/1220703125>\delta\). The same size-admissible template realizes this disagreement. The global budget is necessary for this uniform mass argument.

## Replay

Place this proof and its Python checker beside the [six-record profile certificate and checker](folded-singlet-cap1293-multiple-cylinders.md). Use that certificate's Bash regeneration block. Before `cd "$work"`, add these two lines to locate this checker and choose its output file.

~~~bash
parents_checker="$PWD/folded-singlet-cap1293-prefix-free-parents.py"
parents_result="$PWD/folded-prefix-free-parents.json"
~~~

After the six-record profile checker succeeds and before the regeneration block exits, add the following lines. They use the same public R137 dispatch capture, registered tolerance source, and landed #3435 JSON generated in that block.

~~~bash
python3 -IB "$parents_checker" "$checker" single-cylinder.json \
    folded-singlet-charged-nine-symbol-tolerance.py dispatch-risk.tsv \
    > folded-prefix-free-parents.json
printf '%s\n' '01255da5ea1c3b413ceab75a321da0ce73127fcb85b846e033ede389fa52eaa5  folded-prefix-free-parents.json' |
    sha256sum -c -
mv -- folded-prefix-free-parents.json "$parents_result"
~~~

The landed #3435 and six-record profile outputs have SHA-256 digests `431b68934b3dbb6a3a3d7092a8b93eca15118f87871af3d66bcfb1488939a684` and `0d89f971a11da7f64b88b22a088ec0105c9c65744e5b696960c5a98a4829aea4`. The companion checker compares each variable-depth event to its explicit six-record expansion, checks the closed-form signal and budget comparisons, and replays the directed R137 size upper.

The result uses the main three-release mask of #3435 in the registered deterministic nine-symbol model. The separate fourth-release and shared-decision variants have their own fold excesses. Unrestricted deterministic feasibility remains open in the inherited \([1293,1294]\) bracket.
