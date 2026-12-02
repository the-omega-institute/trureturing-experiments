# 固定交点的半周角在每个非平凡和乐子群中都有低能竞争点

取书库已合入的原五塔一圈模型，固定 \(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\)、原 1 TeV 中心输入和精确半周交点的同一个光滑、保联络 \(C_5\) 等变、自对偶荷三 \(SU(2)\) 味联络。令 \(b\in\mathbb T^4\) 表示平坦超荷和乐，\(e=(0,0,1,-1)\)，\(h=e/2\)，共同自旋角色为 \(h\)。对于每个非平凡闭子群 \(H\le\mathbb T^4\)，定义
\[
G(H)=\frac{V_F(h)-\min_{t\in H}V_F(h+t)}{M_{\rm KK}^4}.
\]
则 \(G(H)>0.00012410\)。在这些子群中，\(G\) 唯一取最小于 \(H_3=\langle e/3\rangle\)，两个等能竞争角为 \(e/6\) 与 \(5e/6\)，且 \(0.00171878<G(H_3)<0.00183421\)。这是对固定味联络的相对势的书面证明与数值证书。[书库 #5520][book] · [源势差 dd3e074][energy] · [复算][replay]

## 1. 奇数阶子群的平均势差

沿用源势差的归一化。原电荷与色弱重数 \((q_r,m_r)\) 为 \((1,6),(-4,3),(2,3),(-3,2),(6,1)\)，每塔的平坦角色为 \(h+q_rb\)。负手征平方热迹 \(K_\theta\) 含两份秩二味谱，每个正谱层计作一个四维 Dirac 层。共同手征零模与局部反项在相对势中抵消。各塔的相对势系数为 \(2m_r/(4\pi)^2\)，热迹按 \(d\tau/\tau^3\) 积分。

绕行 \(w\in\mathbb Z^4\) 的自由系数和曲联络损失为
\[
q_*(w)=\sum_iw_i^2-\frac{(\sum_iw_i)^2}{5},\qquad
k_w=\frac{\pi^2}{\sqrt5\,\tau^2}e^{-\pi^2q_*(w)/\tau},\qquad
\delta_w=4k_w-a_w .
\]
由源文的四元数结构和覆盖热核支配，\(a_w\) 为实，\(0\le\delta_w\le8k_w\)，且 \(\sum_w\delta_w=D_0=4\Theta_0-K_0\)。相对势的 \(w=0\) 项抵消。对 \(w\ne0\)，以 \(k_w\) 的积分所得的 \(q_*(w)^{-4}\) 为可求和控制，故势差连续且可逐项取平均。[覆盖热核与归一化 §§1–2][energy]

设 \(H\) 有限且阶为奇数。令 \(k=w\cdot e=w_3-w_4\)，\(s_w=(-1)^k\)，并以 \(\chi_w\) 指示字符 \(t\mapsto e^{2\pi i w\cdot t}\) 在 \(H\) 上非平凡。角色在起点 \(b=h\) 的符号为 \((-1)^{(1+q_r)k}\)。有限群平均消去非平凡字符。乘 \(-4,2\) 在奇数阶群上可逆，乘 \(-3,6\) 的核与乘 \(3\) 相同。逐塔相加得到归一化的 Haar 差
\[
\begin{aligned}
D(H)&=\frac{V_F(h)-\int_H V_F(h+t)\,d\mu_H(t)}{M_{\rm KK}^4}\
&=\kappa\sum_{w\ne0}\frac{B_w}{q_*(w)^4}
-\frac{1}{8\pi^2}\int_0^\infty\sum_{w\ne0}B_w\delta_w\frac{d\tau}{\tau^3},\\
B_w&=(6+6s_w)\chi_w+(2+s_w)\chi_{3w},\qquad
\kappa=\frac{3}{\sqrt5\,\pi^8}.
\end{aligned}
\]
特别地，\(0\le B_w\le15\)，且 \(G(H)\ge D(H)\)。[五塔原场表][fixed] · [绕行积分][energy]

## 2. 包含全偶绕行的统一损失界

设 \(a=11/20\)。短时段逐项用 \(\delta_w\le8k_w\)。写 \(w\) 为五元组 \((w_1,w_2,w_3,w_4,0)\) 模公共整数平移的类，记直径为最大项减最小项。直径一有 \(\binom5j\) 个取值为 \(0,1\)、恰有 \(j\) 个一的最小值零代表，其 \(q_*\) 为 \(j(5-j)/5\)。直径 \(d\ge2\) 的类数为 \((d+1)^5-2d^5+(d-1)^5=20d^3+10d\)，因为最小值零代表必须同时出现 0 和 \(d\)。五元组围绕自身平均值的平方和即为 \(q_*\)，最大项与最小项的贡献已不少于 \(d^2/2\)。

对 \(A=\pi^2 q\)，置
\[
I(q)=\int_0^a \tau^{-5}e^{-A/\tau}\,d\tau
=\frac{e^{-A/a}}{A^4}\left[(A/a)^3+3(A/a)^2+6(A/a)+6\right].
\]
除指数外的因子随 \(q\) 递减。故直径 \(d\ge2\) 的和以首项 \(180I(2)\) 和比值上界 \(r=(3/2)^3e^{-5\pi^2/(2a)}\) 作几何控制。对 \(B_w\le15\)，短时损失小于
\[
\frac{15}{\sqrt5}
\left[\sum_{j=1}^4\binom5j I\bigl(j(5-j)/5\bigr)
+\frac{180I(2)}{1-r}\right]<0.00003693 .
\]
式中没有使用曲联络系数在倍绕行下的任何缩放关系。全偶绕行与其余绕行使用同一个覆盖热核上界。[短时积分与热核支配][energy] · [直径分壳复算][replay]

中段 \([a,10^4]\) 的损失被 \(15/16\) 倍的源框架上界 \(5.446\times10^{-5}\) 控制。该框架上界估计的是 \(\pi^{-2}\int 2D_0\,d\tau/\tau^3\)，本题逐时以 \(15D_0/(8\pi^2)\) 为上界。长时 \(D_0\le4\Theta_0(10)\)，且源框架常数给出 \(\Theta_0(10)<1+5.060\times10^{-6}\)。因而 \(\pi^{-2}\int_{10^4}^\infty 2D_0\,d\tau/\tau^3<4.1\times10^{-9}\)。用 \(15/16\) 倍这个长时界仍足够。三段相加给统一损失 \(<0.00008799\)。当 \(B_w\le12\) 时，同一未取整上界乘 \(12/15\)。[源 Fourier 框架与区间证书 §§3–4][energy] · [复算][replay]

## 3. 闭子群的严格降能与唯一最小子群

闭子群定理给出 \(H\) 的单位连通分支为环面，分支群有限。因此，正维闭子群含二阶元，零维闭子群有限，偶数阶者也含二阶元。每个这样的子群复用十五个二阶位移的证书，得到 \(G(H)>0.03919531\)。[十五个二阶位移][torsion]

其余非平凡闭子群为有限奇数阶。令 \(v_1,\ldots,v_4\) 为四个标准基绕行，\(v_5=-\sum_{i=1}^4v_i\)。绕行 \(v_1,v_2,v_5,e\) 生成 \(w_3-w_4\) 为偶数的指数二子格。证法是前两坐标由 \(v_1,v_2\) 自由调节，后两坐标由 \((-1,-1),(1,-1)\) 生成同奇偶的整数对。它们的共同核至多为二阶，故至少一条在奇数阶 \(H\) 上非平凡。该绕行有 \(B_w\ge12\) 和 \(q_*(w)\le2\)，正反一对贡献至少 \(24\kappa/2^4\)。扣去统一损失即得 \(G(H)>0.00012410\)。这一步只用一对绕行。非闭子群可取闭包，再由连续性在原群近似严格低能点。

为比较最接近半周的子群势差，记短线为 \(\mathbb T e\)。若奇数阶 \(H\) 不在短线上，\(v_1,v_2,v_5\) 至少一条非平凡，因为这三条的共同核正是短线。该绕行有 \(q_*=4/5\)，从一对即可得 \(G(H)>0.0081969\)。若在短线上，\(H=\langle e/m\rangle\)，其中 \(m\ge3\) 为奇数。当 \(m\ge5\) 时，取五元组直径至多 3 且 \(|k|=1,2,4\) 的绕行。此时 \(m\) 既不整除 \(k\) 也不整除 \(3k\)，故 \(|k|=1\) 的权为 1，偶数 \(k\) 的权为 15。有限和扣去统一损失后给 \(G(H)>0.00374\)。[复算][replay]

当 \(m=3\) 时，\(B_w=12\,\mathbf1_{2\mid k,\ 3\nmid k}\)。源热迹为实余弦展开，因而 \(V_F(h+t)=V_F(h-t)\)，两个非零位移给同一势。由严格降能可知两者同为最低点，\(G(H_3)=3D(H_3)/2\)。有理复算在直径 \(\le12\) 枚举两次，分别取第五项零和最小项零为代表。两种表示的分壳数一致，包含 40088 个非零权绕行。令 \(P\) 为有限和 \(\sum B_w/q_*(w)^4\)，则 \(\lfloor10^9 P\rfloor=8601686653\)。对直径 \(d>N\) 用 \(q_*\ge d^2/2\) 和壳计数，未乘 \(\kappa\) 的尾严格小于
\[
12\left(\frac{80}{N^4}+\frac{80}{3N^6}\right).
\]
取 \(N=12\) 并计入三段损失，得到文首区间。其上端小于所有其他类别的下界，故唯一性成立。[两种整数枚举与区间复算][replay]

## 4. 整数字符与自由补偿角

设附加势 \(W(b)=F(Lb\bmod 1)\)，其中 \(L\) 是四列整数矩阵。半周能作为某个连续 \(F\) 下的全局极小点，当且仅当 \(L\) 的行格为 \(\mathbb Z^4\)，等价于全部四阶子式的最大公约数为一，秩不足四时按零计。必要性由 \(H=\ker L\) 的低能点给出，因为两点的 \(W\) 相同。充分性是存在性结论。行格满时有整数左逆 \(J\)，取 \(F(z)=-V_F(Jz)+\sum_{i=1}^4(1-\cos(2\pi(Jz-h)_i))M_{\rm KK}^4\) 即给严格全局极小。核、行格和子式的等价性来自 Smith 标准形。给定物理势 \(F\) 时，还需逐位移满足 \(W(h+t)-W(h)\ge V_F(h)-V_F(h+t)\) 才能选中半周。

对联合势 \(V_F(b)+S(b-c)\)，若可变补偿角允许对每个 \(t\in C\) 做联合位移 \((b,c)\mapsto(b+t,c+t)\)，则从任何 \((h,c)\) 出发，\(S\) 沿整条联合轨道保持原值。半周在该轨道上极小当且仅当 \(C=\{0\}\)。若 \(C\) 非平凡，沿一个严格低能的 \(t\) 可直接降低联合势。对闭 \(C\)，在 \(c_0+C\) 上先极小化补偿角时，有 \(\min_{c\in c_0+C}S(b+t-c)=\min_{c\in c_0+C}S(b-c)\)，所以同一降能也适用于消去补偿角后的势。这里的闭群极小化取连续 \(S\)。轨道结论只需两点都允许且标量项仅依赖相对角，因此独立于固定边界的标量构造。

## 5. 算术边界与复算入口

两个三阶竞争角的短线圆坐标为 \((1/2,\pm\sqrt3/2)\)。在 OmegaMath 的整数射影 Cayley 读出中，坐标是 \(((q^2-p^2)/(p^2+q^2),2pq/(p^2+q^2))\)，总为有理数。若扩展坐标域，\(\mathbb Q(\sqrt3)\) 对这两个精确读数既必要也足够，可取射影对 \((p:q)=(\pm1:\sqrt3)\)。这是该读出方式的有限算术条件。原实际零点双钟同时指定味联络与短线角。还缺在同一味联络上实现竞争角的精确算术输入，或由主作用导出允许变分的子群和固定补偿角的边界条件。冻结的 \(\mathrm{RH}\) 声明给出临界线约束。来源 `9ccb78954` 的低差钟带排除覆盖任意共同固有时窗口和一圈匹配能标，属于独立算术筛选条件。这里的子群定理使用固定 \(M_{\rm KK}\) 下的费米子相对势。[OmegaMath Cayley 圆][circle] · [冻结 RH][rh] · [双钟交点][fixed] · [低差钟带排除][low-band]

用 Python 3 和 `python-flint` 在本目录运行。复算校验固定来源 SHA-256，重放原谱与二阶位移证书，再以精确有理数和 Arb 区间验证本结果。上游证书依赖断言，复算程序在两个入口下都以启用断言的子进程运行它。复算使用 Python 3.12.13 与 python-flint 0.9.0。

~~~sh
python3 -B ch39-fixed-crossing-wilson-closed-subgroup-obstruction.py
python3 -B -O ch39-fixed-crossing-wilson-closed-subgroup-obstruction.py
~~~

[book]: https://github.com/the-omega-institute/trureturing-books/pull/5520
[energy]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[torsion]: https://github.com/the-omega-institute/trureturing-experiments/blob/78557f201fe765e97ff17129d56d70d046e39f24/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-two-torsion-obstruction.md
[fixed]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[low-band]: https://github.com/the-omega-institute/trureturing-experiments/commit/9ccb78954
[circle]: https://github.com/the-omega-institute/trureturing/blob/778fa34bb890f75a63d5e2791fe3e1c56707a9d6/src/OmegaMath/Projective/Circle.lean#L29
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-fixed-crossing-wilson-closed-subgroup-obstruction.py
