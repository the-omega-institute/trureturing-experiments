# Low-\(q\) companion for the adjoining slack band

At trial \(3583/250\), the marked crossing \(s=5427/20000\) is excluded on the closed box
\[
[2827/8000,283/800]\times[0,29/8000]\times[1/4,65/256]\times[1/16000,1/8000]
\]
in coordinate order \((y,f,q,L)\). The 17 deficit leaves have strictly positive lower bounds for the lifted latitude excess. The weakest bracket is \([43505633,43505634]/10^{12}\) at path `00010`. The union with the closed rectangle of #3544 extends over \(L\in[0,1/8000]\) with floor \(43505633/10^{12}\). The global trial remains open. [Rectangle proof](README.md#extending-the-certificate-to-a-closed-rectangle)

The replay uses the same marked-crossing reduction, signed floor, and finite-radius and latitude arguments as the rectangle. The four crossing reference margins are strictly positive. The entry-cap margin is \(23759/32000\), the shifted-deficit capacity is at least \(23759/31884\), and the strict trace lower bound is \(40819/320000\). The retained square \(r_3\) lies in \([9507/40000,9677/40000]\), below the mark. The signed evaluator checks the kernel moment guards and the strictly positive remaining linear coefficients for slack rates \(1/2\) and \(3/4\) with \(L_{\mathrm{lo}}=1/16000\). [Signed floor](../14332-mixed-core/signed-floor.md)

At the latitude node, the trace enclosure and defect bound give a positive majorization margin of \(1437290589631/1250000000000000\) for the tail cutoff \(9/200\). The resulting coefficient on \(e_4\) is \(1618/827\). Write \(k=362523071557/333446400000\) and \(S_{\mathrm{up}}=-323545099/9600000000\). For the finite-radius argument at squared radius \(1/200\), use the joint bound \(r_3+f=R+\delta\ge2413/10000\). The gap after the linear debit is positive, and its square exceeds the side-trace radicand by \(237311979800978563/2068735257107200000000\). Thus the bottom side-trace excess is strictly above \(2/25\). The added old signed floor \(c=25348831/32010566375\) comes from the off-diagonal first-minor baseline. Given the signed floor \(d\), the directed lifted bound is obtained from \(k(d+c)-(k-1)S_{\mathrm{up}}\). A crossing requires the lifted excess to be nonpositive. [Finite-radius and latitude derivations](README.md#finite-radius-and-the-side-trace)

The complete depth-seven tree partitions the closed deficit square. Its clipped leaves cover the ordered triangle, including ties and saturation. Transposition supplies the opposite order. Restricting the incident trees to \(L=1/16000\) checks the entire shared face, including the boundaries between its six closed \((f,q)\) cells. The lower-slab and upper-band trees give these directed floors in units of \(10^{-12}\).

| \(f\) | \(q\) | Lower slab | Upper band |
| --- | --- | ---: | ---: |
| \([0,139/40000]\) | \([1/4,129/512]\) | 197153875 | 169996790 |
| \([0,139/40000]\) | \([129/512,65/256]\) | 197204028 | 171424098 |
| \([139/40000,9/2500]\) | \([1/4,129/512]\) | 106788758 | 2161391471 |
| \([139/40000,9/2500]\) | \([129/512,65/256]\) | 113989009 | 2164108639 |
| \([9/2500,29/8000]\) | \([1/4,129/512]\) | 162799402 | 2215161607 |
| \([9/2500,29/8000]\) | \([129/512,65/256]\) | 170006933 | 2217881931 |

Run from this directory. The companion authenticates and reproduces the #3544 rectangle and #3537 paired-entry transcripts byte for byte.

~~~sh
set -o pipefail
python3 -IBS verify_larger_slack.py | cmp - exact-larger-slack.json
~~~

[Companion verifier](verify_larger_slack.py) · [Exact companion transcript](exact-larger-slack.json)
