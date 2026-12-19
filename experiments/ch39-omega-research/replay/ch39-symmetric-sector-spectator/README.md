# Symmetric spin sector with an untouched spectator

On the marked three-qubit cut, a completely positive trace-preserving (CPTP) endpoint that preserves the symmetric spin-\(3/2\) sector and leaves the spectator untouched fixes every operator supported in that sector. The matched four-label target and both standalone depolarizing resets are therefore excluded on this cut under those hypotheses, for any retained label count.

## Hypotheses

Use the complex cut \(H=(\mathbb C^2)_A\otimes(\mathbb C^2)_B\otimes(\mathbb C^2)_S\) in the marked \((0,32,16)\) order. Use the same calibration at both ends, pulling back any specified common frame transport first. Let \(P\) project onto the totally symmetric sector and \(Q=I-P\). Sector preservation means every positive input supported in \(P H\) has output supported there. Apply this condition to the matched endpoint and to each standalone reset for which the obstruction is claimed. The spectator premise is a map \(\Phi\otimes\mathrm{id}_S\) with \(\Phi\) acting on the joint \(AB\) algebra. [Marked cut and fixed local instruments](../ch39-folded-fixed-product-readout.md)

For a joint CPTP endpoint, preserving the spectator marginal on all input states implies the spectator premise. For inputs \(x\otimes |0\rangle\) and \(x\otimes |1\rangle\), purity of the output spectator makes a Stinespring isometry factor on each of those subspaces. Write the two induced isometries on \(AB\) into \(AB\) and the environment as \(V_0,V_1\). Preserving the pure spectator on \(x\otimes |+\rangle\) forces \(V_0x=V_1x\) for every \(x\). Tracing out the environment gives \(\Phi\otimes\mathrm{id}_S\).

## One-way preservation fixes the triplet

For Kraus matrices \(L_\alpha\) on \(AB\), the leakage of a symmetric ket \(w\) is \(\sum_\alpha\|Q(L_\alpha\otimes I_S)w\|^2\). Each term vanishes under sector preservation.

Write \(t_+=|00\rangle\), \(t_0=(|01\rangle+|10\rangle)/\sqrt2\), \(t_-=|11\rangle\), and \(s=(|01\rangle-|10\rangle)/\sqrt2\). In increasing excitation order the Dicke basis is
\[
t_+\otimes|0\rangle,\quad
(t_+\otimes|1\rangle+\sqrt2\,t_0\otimes|0\rangle)/\sqrt3,\quad
(\sqrt2\,t_0\otimes|1\rangle+t_-\otimes|0\rangle)/\sqrt3,\quad
t_-\otimes|1\rangle.
\]
For any allowed \(L\), the first and last kets imply \(Lt_+=a_Lt_+\) and \(Lt_-=c_Lt_-\). Indeed, a symmetric ket with spectator entirely \(0\) or \(1\) is proportional to the first or last ket, respectively. Compare the spectator-\(1\) component of the second ket after applying \(L\otimes I_S\). The coefficients on the second, third and fourth Dicke kets must be \(a_L,0,0\), giving \(Lt_0\in a_Lt_0+\mathbb C t_+\). Comparing the spectator-\(0\) component of the third ket gives \(Lt_0\in c_Lt_0+\mathbb C t_-\). Thus \(a_L=c_L\) and \(Lt_0=a_Lt_0\).

In triplet–singlet order the necessary and sufficient form and the trace-preservation equations are
\[
L_\alpha=\begin{pmatrix}a_\alpha I_3 & v_\alpha\\0 & b_\alpha\end{pmatrix},
\qquad
\sum_\alpha |a_\alpha|^2=1,\quad
\sum_\alpha \overline{a_\alpha}v_\alpha=0,\quad
\sum_\alpha (\|v_\alpha\|^2+|b_\alpha|^2)=1 .
\]
The Kraus space has dimension five. Each lifted \(L_\alpha\) acts by \(a_\alpha\) on \(P H\), so the CPTP map fixes that entire operator space, including matrix units. A trace-nonincreasing branch under the same premises acts there by \(h\,\mathrm{id}\), where \(h=\sum_\alpha |a_\alpha|^2\in[0,1]\). The success probability \(h\) is input-independent on the sector. A sum of positive branches can preserve \(P H\) only if each positively weighted branch preserves it there. If the preservation premise is imposed only on the completed endpoint, intermediate states may mix sectors.

Preservation of \(Q H\) as well gives \(P(L_\alpha\otimes I_S)Q=0\), so the adjoints also satisfy one-way preservation and \(v_\alpha=0\). Unitality gives the same restriction from the triplet block of \(\sum_\alpha L_\alpha L_\alpha^\dagger=I_4\). Each resulting \(AB\) channel fixes the diagonal triplet and singlet blocks and scales the triplet–singlet block by \(\gamma=\sum_\alpha a_\alpha\overline{b_\alpha}\) with \(|\gamma|\le 1\). The Choi rank is at most two. Every such \(\gamma\) is attained by \(\Pi_t+\overline\gamma\Pi_s\) and \(\sqrt{1-|\gamma|^2}\,\Pi_s\), where \(\Pi_t,\Pi_s\) project onto the triplet and singlet. For a product Kraus matrix \(L=A_0\otimes B_0\), even one-way preservation forces \(L\) to be scalar. For nonzero factors there is a qubit ket \(u\) outside both kernels, so the triplet scalar is nonzero. The identity \(A_0u\otimes B_0u=a_Lu\otimes u\) then makes both factors fix every qubit ray.

## Four finite spectator calibrations

A general joint CPTP map also fixes \(M(PH)\) if, on the four inputs \(w=u^{\otimes3}\) for \(u=0,1,+,-\), it gives outputs supported in \(P H\) with spectator marginal \(|u\rangle\langle u|\). The intersection \(PH\cap(H_{AB}\otimes\mathbb C u)=\mathbb C u^{\otimes3}\) follows from the Dicke basis for \(u=0\) and a collective rotation for any other \(u\). Thus each of these four outputs is the pure input. A Stinespring isometry takes \(w\) to \(w\otimes e_w\) with \(\|e_w\|=1\). The inner products imply \(e_w=e_{w'}\) whenever \(\langle w,w'\rangle\ne0\). Each computational ket overlaps both transverse kets, so the four environment kets coincide. The four inputs span \(P H\) since the projections of the two transverse kets onto the middle two Dicke coordinates are independent. The resulting identity action on the sector also holds with a coherent reference. The joint map can act differently outside the sector, as conjugation by \(P-Q\) shows.

## Exact leakage and controls

Use \(a=6/41\), \(b=23/164\), \(K_*=\operatorname{diag}(a,a,b)\) in \(X,Y,Z\) order, and
\[
\Lambda_*=D+\sum_{i=X,Y,Z}(K_*)_{ii}(T_i\otimes T_i),\qquad
T_i=[\sigma_i,\,\cdot\,]/(2\mathrm i),\qquad
D(M)=\operatorname{tr}(M)I_4/4 .
\]
The Hilbert–Schmidt self-adjoint, unital, trace-preserving \(\Lambda_*\) is the target of the unrestricted four-label construction. Its unnormalized computational Choi characteristic polynomial is
\[
z(z-\tfrac12)(z-\tfrac14)^8
\big((z-\tfrac14)^2-a^2\big)^2
\big((z-\tfrac14)^2-b^2\big).
\]
It is therefore CPTP with Choi rank 15. The one-way \(AB\) locality rank bound is five, and unitality lowers it to two. [Four-label certificate](../ch39-four-label-serial/README.md)

Write \(C_i=\sigma_i\otimes\sigma_i\) on \(AB\). The symmetric projection is \(I_8/2\) plus one sixth of the sum of all nine equal-Pauli pair products on \(AB,AS,BS\). The target kills one-site traceless operators and sends \(\sum_i C_i\) to \((a+b)(C_X+C_Y)+2aC_Z\). The sum \(\sum_i C_i\) is identity on the triplet. The compression of \(C_Z\otimes I_S\) to the Dicke basis is \(Z_P=\operatorname{diag}(1,-1/3,-1/3,1)\). Thus, with \(F=(a+b)I_4+(a-b)Z_P\), the pullback of the leakage and singlet effects to the symmetric sector gives
\[
\begin{aligned}
P(\Lambda_*^\dagger\otimes\mathrm{id}_S)(Q)P
 &\ \longleftrightarrow\ I_4/2-F/6
 =\operatorname{diag}(37/82,167/369,167/369,37/82),\\
P(\Lambda_*^\dagger\otimes\mathrm{id}_S)(\Pi_s\otimes I_S)P
 &\ \longleftrightarrow\ (I_4-F)/4
 =\operatorname{diag}(29/164,22/123,22/123,29/164).
\end{aligned}
\]
These are sharp probability ranges over all normalized symmetric inputs, including mixtures. The Dicke kets attain both endpoints. Any sector-preserving operation has zero \(AB\) singlet mass on such inputs, even if it accesses \(S\). For \(D\otimes\mathrm{id}_S\), the \(Q\) leakage is \(1/2\) on every symmetric input since \(\operatorname{Tr}_{AB}Q=2I_S\).

- The identity on the cut gives zero probability for both effects on every symmetric input.
- The \(AB\) Kraus pair \(\Pi_t,\ |00\rangle\langle s|\), lifted with \(I_S\), is CPTP with zero forward leakage. It sends the \(Q\)-supported input \(s\otimes|0\rangle\) into \(PH\) with probability one.
- Conjugation by \(X\otimes X\otimes I_S\) leaves the spectator untouched and sends \(|000\rangle\) to \(|110\rangle\), with zero singlet probability and \(Q\) probability \(2/3\).
- Conjugation by \(X^{\otimes3}\) preserves the symmetric sector. On \(|000\rangle\) it flips the spectator and changes the symmetric input.
- Under \(\Lambda_*\otimes\mathrm{id}_S\), the input \(|000\rangle\) is an eigenvector of the output with eigenvalue \(1/4\). The output of any endpoint with both preservation premises is the pure input, giving exact trace distance \(3/4\) between the two outputs on this input.

An experiment can therefore discriminate the target \(AB\) marginal using a symmetric preparation and an \(AB\) singlet effect, or measure the full sector leakage with \(Q\). The Folded MODEL must supply the common physical sector and spectator calibration, the preservation premise at the tested instrument endpoints, and the requisite preparations and effects. A deployment on another code or with sector mixing still requires physical regional access, coherent transport, and label-controlled instruments. In unrestricted \(AB\) channels, four uniform labels and a four-dimensional travelling register suffice, and the minimum label count remains three or four. The separate cyclic reference test uses a different coefficient matrix and requires coherent matrix-unit access to its reference. [Cyclic reference test](../ch39-native-reference-qubit.md)

## Exact replay

From this directory, use Python 3.11, SymPy 1.14.0 and mpmath 1.3.0. The original receipt was reproduced with Python 3.11.18. Run with assertions enabled.

~~~sh
python3 -IB replay.py | diff -u replay.json -
~~~

The original R420 script constructs its matrices from the Pauli and Dicke definitions and checks the Kraus constraint ranks, coherent calibration spans, leakage effects, and Choi data using exact arithmetic. The script and receipt retain the original R420 bytes. [Replay](replay.py) · [Expected receipt](replay.json)

| R420 source | SHA-256 |
| --- | --- |
| Original proof, before restoring its math notation | c72b0388726740ee0f30d36079643f82db73f302df7e5904b1b71f219d69e907 |
| Replay | 770fb46c52cb9f747e741b9556fc1492f777fdac3ddcd635cafab0ea824863c6 |
| Expected receipt | acdc2c3427677fd2161946084c5668bd72b11282ca36e0b2cf92981133a7a855 |
