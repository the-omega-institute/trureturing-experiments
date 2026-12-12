# High-\(q\) edge of the 14.332 regional exclusion

At trial \(3583/250\) with marked square \(s=5427/20000\), the latitude excess is at least \(34543730/10^{12}\) on the closed box
\[
[173189999/500000000,89/250]
\times[19999/10^9,20001/10^9]
\times[1/2,16/25]
\]
in \((y,f,q)\). The certificate covers all \(0\le L=\delta+z/2+4\Delta/5\le47/4000\) and both orders of physical shifted deficits \(a_U,a_V\in[0,1-q/(1-f)]\). It uses the established raw complex Hermitian PSD Gram, unit complex product cap, rank-five truncation and least-spread pencil. The crossing and latitude guards require \(\mathcal E\le0\) at a marked crossing. The global \(14.332\) trial remains open. [Connected certificate](../14332-connected-core/README.md) · [Crossing reduction](../residual-gram-crossing-14334.md)

| Closed \(q\) range | Closed cells | Lower bound on \(10^{12}\mathcal E\) |
| --- | ---: | ---: |
| \([1/2,13/25]\) | 42 | 491,111,051 |
| \([13/25,11/20]\) | 84 | 767,039,077 |
| \([11/20,16/25]\) | 1 | 34,543,730 |

The slabs share the full closed faces \(q=13/25\) and \(q=11/20\). On the outer slab the trace term stays strictly negative. A single closed cell covers the full slack interval, including \(L=23/2000\) and \(L=47/4000\). The new box meets the previous narrow-\(f\) box at its upper \(y\) face over \(q\in[1/2,13/25]\). The previous broad-\(f\) box still meets the previous narrow-\(f\) box at the original mixed-minor tile. The overall scope is the union of those three boxes.

## Lower bound across the trace sign change

Use \(w=11901/20000-y-f\), \(m_*=\min(s,w)\), \(M_*=r_1r_2\min(s,w+z+\delta)\) and \(t=(1-A-y-f-q)/2\), with \(A=167/1250\). Adding each kernel trace lower bound to its shifted axial mass gives \(T_\Sigma-1\ge t-\Delta/(5y)\), where \(T_\Sigma=(\operatorname{tr}G_U+\operatorname{tr}G_V)/4\). The signed first-minor decomposition includes the term \(M_*(T_\Sigma-1)\). [Signed decomposition](../14332-mixed-core/signed-floor.md)

The inequalities \(r_1r_2\ge1-\delta\) and \(r_1r_2\le1\), together with the monotonicity and unit Lipschitz bound of \(u\mapsto\min(s,u)\), imply
\[
m_*-s\delta\le M_*\le \min(s,m_*+\delta+z).
\]
For \(t_+=[t]_+\), \(t_-=[-t]_+\), use the lower mass for \(t_+\), the upper mass for \(t_-\), and \(M_*\le s\) for the spread debit. This gives
\[
 M_*(T_\Sigma-1)\ge m_*t-s\delta t_+-(\delta+z)t_- -s\Delta/(5y).
\]
The formula includes the face \(t=0\). For example, at \(f=20001/10^9,\ q=13/25\), the consecutive values \(y=346379998/10^9,\ 346379999/10^9,\ 346380000/10^9\) give \(t=1/(2\cdot10^9),\ 0,\ -1/(2\cdot10^9)\).

On a cell, set \(t_b(y)=(1-A-y-f_u-q_l)/2\), so \(t\ge t_b(y)-(q-q_l)/2\). In the product \(\rho(y)m_*t_b(y)\), use the lower endpoints \(\rho(y_l)\) and \(\min(s,11901/20000-y-f_u)\) when \(t_b(y)\ge0\). Use the upper endpoints \(\rho(y_u)\) and \(\min(s,11901/20000-y-f_l)\) when \(t_b(y)\le0\). The scalar minimum splits where \(t_b(y)=0\) and where either mass reaches \(s\). Each piece is quadratic in \(y\). Its minimum is computed at the endpoints and at the vertex when the vertex belongs to that closed piece. The \(q-q_l\) correction combines with the positive principal-minor \(q\) term. The remaining two trace debits use the upper endpoints of \(t_+\) and \(t_-\) before the slack tangents are applied. The previously certified rank-two mixed fourth-minor credit applies on the full normalized square.

## Replay

Use Bash and Python 3.10 or later with assertions enabled. From this directory run

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.json
~~~

The verifier first replays the earlier connected certificate byte for byte using the updated signed floor. It then verifies the 127 closed cells, including brackets on both sides of the trace sign change and the closed joins. The root grid is \(10^{-14}\) and directed floor units are \(10^{-12}\). [Rational implementation](../14332-mixed-core/core_floor.py) · [Verifier](verify.py) · [Exact transcript](exact.json)
