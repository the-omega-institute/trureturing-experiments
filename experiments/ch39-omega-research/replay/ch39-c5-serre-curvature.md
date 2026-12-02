# 五循环等变的 Serre 物质曲率与实际零点驻定筛

固定原五步四环面、五座 Dirac 味塔、自旋 \(0011\)、两档共 168 个周期味单态复标量、零标量 VEV 和 \(M=2\times10^{16}\,\mathrm{GeV}\)。对每个光滑荷三、保联络 \(C_5\) 等变的自对偶 \(SU(2)\) 味联络 \(A\)，固定 \(A\) 与 \(M\)，沿 \(b=de\)、\(e=(0,0,1,-1)\) 改变以周计的角 \(d\)。令 \(F_A(d)=[V_A(de)-V_A(0)]/M^4\) 为原全固有时一圈相对物质势。统一界为
\[
6.45261<F_A''(d)<31.63857\qquad (|d|\le 93.49\times10^{-9}).
\]
同一界包围 \(F_A'(d)/d\) 于非零角。仅用精确有理有限壳及有理常数界便得下界 \(6.43355\)。在自身稳定联络上，六个既有实际规范候选的非零角均不可能由原物质势单独驻定。对固定真实素数 \(2,3\) 等权、原完整 609 路由，额外排除低角正支第 \(11\,261\,467\,729\) 枚及两枚外支。[原物质势][kernel] · [原场表及 Ewald 证书][ewald] · [复算][code]

## 去掉自旋扭转的覆盖热核

取标记格 \(\Lambda=\mathbb Z^4\) 的五步 \(v_1,\ldots,v_4=e_1,\ldots,e_4\)、\(v_5=-\boldsymbol1\)。原 \(R v_i=v_{i+1}\)（下标模五）在五步上的 Gram 矩阵是 \(I_5-J_5/5\)，故 \(R\) 为晶格等距变换。稳定原 Serre 构造的酉提升保联络，因而在普适覆盖上的提升 \(\widetilde R_x:E_x\to E_{Rx}\) 与甲板纤维识别 \(D_w(x):E_x\to E_{x+w}\) 满足
\[
D_{Rw}(Rx)\widetilde R_x=\widetilde R_{x+w} D_w(x).
\]
设 \(\mathcal K_t(y,x):E_x\to E_y\) 是秩二协变标量热核，算子为 \(\nabla_A^*\nabla_A/(4\pi^2)\)。由算子协变及热核唯一性，
\[
\mathcal K_t(Ry,Rx)=\widetilde R_y\mathcal K_t(y,x)\widetilde R_x^{-1}.
\]
因此把 \(D_{Rw}(Rx)^{-1}\mathcal K_t(Rx+Rw,Rx)\) 的迹拉回即得 \(D_w(x)^{-1}\mathcal K_t(x+w,x)\) 的迹。该迹在 \(x\) 上为格周期函数。以概率体积在基本域积分、改变量 \(x\mapsto Rx\)，得到去自旋绕行热系数 \(a_{Rw}(t)=a_w(t)\)。系数 \(a\) 已乘二，计两份负手征旋量。平行四元数结构使迹实，热核伴随与平移改变量使 \(a_{-w}=a_w\)。[原等变几何][geometry] · [覆盖热核与计重][kernel]

写 \(w=\sum_{j=1}^5w_jv_j\)，系数只差共同整平移，可取 \(w_5=0\)。\(R\) 将系数向右循环一格，重取 \(w_5=0\) 只减共同整数。度量平方是 \(q_*=\sum_j w_j^2-(\sum_j w_j)^2/5\)。短线角色的整数读数是 \(\ell=w_3-w_4\)，自旋角色 \(\sigma=(0,0,\tfrac12,\tfrac12)\equiv e/2\pmod{\mathbb Z^4}\) 给 \(e^{2\pi i\sigma\cdot w}=(-1)^{w_3+w_4}=(-1)^\ell\)。所以五次旋转依次读出 \(\Delta_i=w_i-w_{i+1}\) 各一次。若非平凡旋转固定平移类，迭代五次给共同平移为零。循环步长与五互素，五坐标必相等。于是每个非零类的轨道长均为五。等变性作用在 \(a_w\) 上，自旋符号在轨道内逐项乘回。[五步 Gram 与循环矩阵][cyclic] · [短线自旋约定][kernel]

自对偶性使负手征平方由两份协变标量算子给出。非零荷排除平行截面，正手征指标零模是每塔三枚且随角不变，在相对势中相消。超荷为 \(6Y_r\)。外部四维动量积分后，一份复标量的 Schwinger 权为 \(-1/(16\pi^2)\)，一份四维 Dirac 层为 \(2/(16\pi^2)\)，两者再乘 \(t^{-3}\)。原覆盖 Kato 界是 \(|a_w(t)|\le4k_w(t)\)，其中 \(k_w(t)=\pi^2 e^{-\pi^2q_*/t}/(\sqrt5\,t^2)\)。这给原五塔费米绝对权 \(8\sum_r D_r(6Y_r)^2=960\)。复标量的轻、重荷平方矩是 \(60,1194\)。对每个非零 \(w\)，\((2\pi)^2(16\pi^2)^{-1}\int_0^\infty t^{-3}k_w(t)\,dt=kq_*^{-4}\)，其中 \(k=3/(2\sqrt5\pi^6)\)。原绝对绕行尾允许交换求和、积分与两阶求导，并给 \(F_A'(0)=0\)。[原手征和行列式计重][kernel] · [场表与固有时积分][ewald] · [一致二阶尾][drift]

## 有理壳与全尺度界

令 \(S=\sum_{w\ne0}\ell^2/q_*^4\)、\(S_\beta=\sum_{w\ne0}\ell^2B_\beta(q_*)/q_*^4\)，其中 \(\beta=5\times10^{-8}\) 且 \(B_\beta(q)=\frac16\int_0^\infty v^3e^{-v-\beta^2\pi^2q/v}\,dv\)。对每个轨道，先合并 \((-1)^{\Delta_i}\Delta_i^2\)，再用绝对热核界。记
\[
S_{\rm orb}=\sum_{w\ne0}\frac{|\sum_i(-1)^{\Delta_i}\Delta_i^2|}{5q_*^4}.
\]
因 \(q_*\) 保持且每轨道五个代表，分母中的五恰好抵消每个轨道的重复。零角曲率满足
\[
k[60S+1194S_\beta-960S_{\rm orb}]\le F_A''(0)
 \le k[60S+1194S_\beta+960S_{\rm orb}].
\]
直径 \(j\) 的全壳允许将 \(\ell^2\) 换成五邻差平方的平均。由此 \(D=S-S_{\rm orb}\) 是逐项非负级数，可下截且其尾至多同区间的无号尾。旧的 Ewald 包围给 \(21.76656591669446<S<21.76656591669449\)。重标量损失以 \(1-B_\beta(q)\le\min(1,\beta^2\pi^2q/3)\) 控制。按直径壳对称性，\(\ell^2\) 的壳和可用 \(q_*/2\) 的壳和替换。以 \(q_*\ge j^2/2\) 和壳计数 \(20j^3+10j\) 在 \(J=10^6\) 截断，再加 \(40/J^2+10/J^4\) 的二阶尾，给 \(S-S_\beta<4.51\times10^{-11}\)。[Ewald 复算][ewald] · [绝对尾][drift]

有限证书把五元组整体移到最小坐标为零，按第一个零的位置分成五个互斥集合。直径至 13 共 166,530 个非零代表、33,306 个轨道。令 \(L=5q_*\) 是整数。每个代表给精确有理增益
\[
\frac{125}{L^4}\left(\sum_i\Delta_i^2-\left|\sum_i(-1)^{\Delta_i}\Delta_i^2\right|\right).
\]
按 \(L\) 累加整数分子后精确求和，以十进制有理端点核对 \(2.9669047269784<D_{13}<2.9669047269785\)，并给出 \(21.6736492738422<S_{13}<21.6736492738424\)。程序另外在最初两壳以 \(w_5=0\) 直接分轨道核对长度和自旋符号。本壳的 \(S_{\rm orb,13}\) 约为 18.70674454686382。分数 \(D_{13}\) 的标准 \(\texttt{numerator/denominator}\) 字符串 SHA-256 为 `26166b74188f552a523b13188f5f2f287a3d9a8519ca5487aef9eec49fabf849`。将 \(D\ge D_{13}\) 代入零角界并利用 \(S_\beta\le S\)，得到下侧 \(6.452618756080255\ldots\)、上侧 \(31.63856498615004\ldots\) 的认证估计。改用 \(S\ge S_{13}\)、Machin 公式的有理上界及整数平方根包围，纯有理下侧仍大于 \(6.43355+2.46\times10^{-8}\)。此部分只需整数与有理数，可在 OmegaMath 的有限算术中重放。[复算][code]

沿用原全族的曲率漂移 \(|F_A''(d)-F_A''(0)|<2.46\times10^{-8}\) 于 \(|d|\le93.49\) 纳周。积分从零角出发，得到同一开区间内的平均曲率 \(F_A'(d)/d\)，也给 \(F_A(d)>6.45261\,d^2/2\) 于该段非零角。轨道余项满足 \(D-D_{13}\le S-S_{13}\)。因此即使算完所有壳，只使用轨道绝对值这一步的零角下界仍低于 \(6.515\)。反向绕行的实对称性保留每轨道同一有号和。若要认证 \(>8\)，需要对不同绕行系数施加额外联合限制。有限有理壳界不依赖平坦字符分解，带外频率的绝对估计只用未加权 Kato 主控。[原漂移与高阶尾][drift] · [复算][code]

## 实际编号

六枚零点以全临界带计重 \(N(\gamma_-,\gamma_+)=(n-1,n)\) 和内盒 Hardy \(Z\) 变号认证。复算把有号差钟 \(d_n=k_n-\gamma_n(\theta_{804}-\theta_{724})/(2\pi)\) 及相位都从同一高度盒推出，\(\theta_j=\arccos(1-j/1734)\)。首钟 \(u_n=\{\gamma_n(\theta_{724}-\theta_{244})/(2\pi)\}\) 到半整数格均超过 \(0.005\) 周。已有精确稳定域证书于是给出各自的光滑稳定 \(A(u_n)\)。[编号与双钟隔离][clocks] · [精确实稳定域][stable]

对给定额外自由能 \(U(d)\)，驻定需要 \(c_{\rm req}=-U'(d_n)/d_n\) 落入 \((6.45261,31.63857)\)。原物质单独给 \(c_{\rm req}=0\)，六枚全部排除。表中为方便阅读取近似值，严格区间由脚本向外输出。星号表示在 \(d\) 方向排除。自由相位列使用相位最低化后的势。[等幅双臂][clocks] · [Haar][haar] · [单素数固定三循环][mirrors] · [温比 \(29/21\)][c3] · [609 路由][routing]

| \(n\) | 等幅双臂，自由相位 | Haar，\(T=1\) | \(C_3\)，真实素数 2，\(T=1\) | \(C_3\)，自由相位，\(T=29/21\) | 609，真实素数 2、3 等权 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11,261,467,729 | 142.1097* | 19.5512 | 20.1150 | 22.9433 | −0.418* |
| 17,407,131,733 | 141.4097* | 19.5494 | 17.1685 | 22.9084 | 9.072 |
| 8,533,062,591 | 46.1129* | 18.1269 | 15.4631 | 18.2036 | 8.279 |
| 9,246,927,185 | 46.0973* | 18.1260 | 13.6271 | 18.2026 | 8.310 |
| 1,665,780,304 | 3.3643* | 3.2176* | 2.9961* | 3.3643* | 3.1702* |
| 2,852,211,511 | 3.3630* | 3.2164* | 3.2648* | 3.3630* | 1.2814* |

固定真实首钟作双臂相位时，六枚均排除。固定真实素数 2 作双臂相位时，仅第 \(8\,533\,062\,591\) 枚通过该方向的必要检验。既有证书在允许独立变分素数相位时以另一个非零导数排除该枚。固定素数 2 的 \(C_3\) 模型已有同联络镜像能量比较排除另外三枚内支作为全局极小点，第 \(11\,261\,467\,729\) 枚在这套模型下仍需计算其自身联络的实际平均曲率。[双臂相位原检验][clocks] · [十九态镜像][mirrors]

609 一列沿用 21 源、29 汇、每源 609 个标记与每汇 609 个十九态壳、真实相位的固定等权和按标记归一化。令 \(w(d)=(2^{i\gamma_n}+3^{i\gamma_n})(e^{2\pi i d}-1)/(2\lambda)\)，\(\lambda=5\times10^{-8}\)。对于两个实输入 \((\Re w,\Im w)\)，\(K(w)=\log Z_w/N\) 是有限正权指数和的对数除以 \(N\)，沿每条仿射线凸。用 \(w(d)\pm 10^{-18}w'(d)\) 的两条割线夹住方向导数 \(D K(w(d))[w'(d)]\)，乘 \(\lambda^2/d\) 得所列所需刚度。区间传播覆盖原真实高度的全盒。第 \(11\,261\,467\,729\) 枚严格落在 \((-0.41847,-0.41739)\)，总势在该正角有正斜率。两枚外支在这些附加模型里都要求刚度小于 \(3.365\)。[原任意固定复幅配分式][routing] · [复算][code]

## 算术与变分范围

冻结声明 `D5/S3/Zeros/GRH.riemannHypothesis` 给出经典非平凡 ζ 零点的全局临界线位置。六枚实际编号及相位的窄盒来自有限 Arb 计数和 Hardy 变号。有限壳、有理比较、Ewald 包围和绕行热核论证各按其证据使用。角向结果针对一圈全固有时势与各自固定的自对偶保联络等变背景。带符号的驻定筛取相应附加作用的明定相位处理、温比及等权归一；通过必要区间的编号仍缺实际 \(F_{A(u_n)}'(d_n)/d_n\) 的认证值。半周 Wilson 点、其他自旋、其他场表、径向和混合稳定性、跨联络基线与两项规范差严格相等各需要相应的分析。第 39 章仍需从共同作用导出这些输入。[OMEGA MATH][omega] · [冻结 RH][rh] · [统一问题研究图谱](../README.md#统一问题研究图谱)

## 重放

用 Python 3.12.13 与 python-flint 0.9.0，在本目录运行 `python3 -B ch39-c5-serre-curvature.py` 或 `python3 -B -O ch39-c5-serre-curvature.py`。两次退出 0，标准错误为空，标准输出相同。程序核对固定公开依赖摘要。源码 SHA-256 为 `438f805d1522e5a8289f3d78a96202aa64358ecabbefa0178cb19adcaea29f1b`，标准输出 SHA-256 为 `cd62d30a2c6ed8e48b787b886a841cf48313a3bcab2dd34d33c240d587d1c7e1`。[复算程序][code]

[code]: ch39-c5-serre-curvature.py
[ewald]: https://github.com/the-omega-institute/trureturing-experiments/blob/d4af2649970d303dd3f77d01b920bafefc036b19/experiments/ch39-omega-research/replay/ch39-serre-integer-wall-haar-curvature.md
[kernel]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd3e074e209411ea78d3fe8aa7c4527cc207f6a8/experiments/ch39-omega-research/replay/ch39-fixed-crossing-wilson-vacuum-energy-competitor.md
[geometry]: https://github.com/the-omega-institute/trureturing-experiments/blob/4a0fd49b801d95db84805d4a145287d4cba1ca04/experiments/ch39-omega-research/replay/ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md
[cyclic]: https://github.com/the-omega-institute/trureturing-experiments/blob/61933acbd859d5edd5fb3411b8776de20a74ffd0/experiments/ch39-omega-research/replay/ch39-cyclic-five-step-orbit-serre-index.md
[stable]: https://github.com/the-omega-institute/trureturing-experiments/blob/93fa51bfbe12983f52d356755c733b769fafea2b/experiments/ch39-omega-research/replay/ch39-adjacent-serre-real-phase-separation.md
[drift]: https://github.com/the-omega-institute/trureturing-experiments/blob/0b7f81b9708c2c4e371b74ecdcecd0be5b322d49/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-short-line-restoring-force.md
[clocks]: ch39-native-clock-interference-stationarity.md
[haar]: ch39-two-arm-finite-haar-wilson.md
[mirrors]: https://github.com/the-omega-institute/trureturing-experiments/blob/81b5726a5daad81d04571d9bf41670249ab810b2/experiments/ch39-omega-research/replay/ch39-nineteen-shell-gibbs-mirrors.md
[c3]: ch39-berend-c3-minimum-count-temperature.md
[routing]: ch39-routed-actual-zero-trial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
