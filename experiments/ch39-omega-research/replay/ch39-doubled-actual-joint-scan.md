# 第 n 枚参考塔配第 2n 枚目标塔的闭窗联合判定

在每个整数 $1\le n\le38576$ 上，固定以第 $n$ 枚实际正零点的双角生成一座参考塔，以第 $2n$ 枚的双角生成十二座目标塔。固定十九站连续弧、五荷 $(1,-4,6,2,-3)$、1 TeV 源耦合 $(0.467453,0.63811,1.0583)$ 与原纯规范两圈阶跃流。目标条件为质量 $139/40$ 的原完整单位荷 Wilson 核可逆且净指数 $I=+3$，并在原闭窗内有三支规范耦合共同交点。**38576 个配对全部排除，联合命中 0 项，未决 0 项。** [倍号配对](ch39-indexed-reference-two-tower.md) · [完整 Wilson 核](ch39-free-reference-candidate-magnetic-index.md)

写 $A_i=\alpha_i^{-1}$、$L=\log(\mu/(1000\,\mathrm{GeV}))$。规范交点要求 $F=(A_1-A_2,A_3-A_2)=0$，检验窗口为

$$
D_0=[-9/20,-2/5]\times[12\log 10,13\log 10].
$$

| 覆盖来源 | 排除的配对数 |
|---|---:|
| 固定提交的全参考联合排除在偶目标上的限制 | 38,402 |
| 两套固定谱的十条必要投影 | 67 |
| 两套固定真谱的闭窗区间 Newton | 107 |
| 合计 | 38,576 |

### 自由选角与预定配对

在 `338f1938dcd694200672e4fb9483bfb4cd7a0bc2` 上重放闭格覆盖及逐号规范筛。原 3,625 个目标编号组成集合 $C$，其中 $G$ 为 3,284 个全参考规范排除。令 $P$ 为 $C$ 按实际编号升序的前 64 项。其中 48 项有 $I\ne+3$，其余 16 项由公开的全参考规范证书排除。重放核对 $|G\cap P|=60$，故 $C\setminus(G\cup P)$ 恰有 337 项。升序清单与预给清单逐项相同，其中 174 项为偶数。自由选角量化每个目标的整个参考环面，这份清单是其联合条件的上界。固定配对的后续判定消去全部 174 个偶目标。337 项中的 163 个奇目标在倍号规则的取值域之外。自由选角下这些候选的存在性仍待逐号检验。 [固定公开基线](https://github.com/the-omega-institute/trureturing-experiments/tree/338f1938dcd694200672e4fb9483bfb4cd7a0bc2/experiments/ch39-omega-research/replay) · [第 34 枚](ch39-real34-free-reference-gauge.md) · [七项规范排除](ch39-first-eight-index-three-gauge.md) · [八项规范排除](ch39-next-eight-index-three-gauge.md)

对于每个偶目标 $m$，参考地址已由整数式 $m/2$ 决定。共复核 348 个不同编号的认证高度码。每个码 $h$ 的两个端点为 $t_\pm=(2h\pm1)/2^{81}$，在端点重算零点计数 $N(t_-)=k-1$、$N(t_+)=k$ 与 Hardy $Z$ 的变号，隔离实际编号为 $k$ 的零点。以整个高度球构造两个相位 $x(t)=((\theta_{724}-\theta_{244})t,(\theta_{804}-\theta_{244})t)\bmod 2\pi$，其中 $\theta_d=\arccos(1-d/1734)$。每个配对的两个原编号和高度码都写入重放输出。 [高度格式与计数](ch39-free-reference-real-zero-candidates.md)

### 合并必要投影

每荷的两套九层轻谱先用九站零能 Schur 界包围。写 $E_{q,j}(x)$ 为真实连续弧轻能量，$W_{u,q}=u b_q/(2\pi)+uB_qg_* /(8\pi^2)$，其中 $g_*=(36,28,33)/1000$。沿用十条零和行 $u$，其谱项为 $S_u(x)=\frac12\sum_{q,j}W_{u,q}\log E_{q,j}(x)$。将源值、标准模型流、质量位移及补偿后的余项合记为 $C_u$。共同交点的必要条件为

$$
S_u(x_{2n})+\tfrac1{12}S_u(x_n)=-\tfrac1{12}C_u .
$$

在每个参数子窗，用同一批候选的逐秩阈值外包围传播 $C_u$。批次阈值允许独立变动，因而包含批内每个真正的固定配对。左端始终逐号使用该配对的两套谱值包围。只要某一行的两个外包围严格分离，就从该闭子窗删去该编号。细分只传递父窗中的存活编号，闭子窗联合仍覆盖每个可能根。 [逐秩谱式](ch39-all-phase-light-tower-floor.md) · [补偿包围](ch39-catalog-free-reference-gauge-filter.md)

| 每轴划分数 | 实际计算的闭子窗 | 仍有相容子窗的目标数 |
|---:|---:|---:|
| 8 | 64 | 174 |
| 16 | 96 | 134 |
| 32 | 60 | 115 |
| 64 | 108 | 107 |

### 真谱与闭窗排除

对余下 107 项，在两座各自固定的双角上，用十九站连续弧铅笔的严格惯性包围每荷九个轻能级，并确认平方能量 20000 下恰有九层。每荷一共代入 117 个轻阈值，逐个检查相对开启时刻属于 $(-6,0)$ 且首个重层晚于 $L$。在参数盒 $D$ 的中点 $p$，用逐阈值区间 Taylor 流包围 $F(p)$，并以带阈值跳项的灵敏度传播给出均值雅可比包围 $DF(D)$。取经核验可逆的点矩阵 $M$，每个 $D$ 内的真实根均落在

$$
K(D)=p-MF(p)+(\mathrm{Id}-MDF(D))(D-p).
$$

若 $K(D)$ 与 $D$ 有严格分离坐标，则排除 $D$。否则只保留交集继续验证。所有剩余固定配对的闭窗均完成排除，根盒为空。磁分段只用于规范有根项，这一批次没有这样的目标。 [弧铅笔惯性](ch39-continuum-arc-two-loop.py) · [Taylor 流](ch39-sharp-gauge-taylor.py) · [灵敏度](ch39-closed-down-transverse-roots.py)

另一次复算仅作公共 $8\times8$ 投影，随后对全部 174 项执行真谱闭窗判定，逐号排除结果一致。165 项各用两次 Newton 映射，9 项各用三次。最后一盒在 $w$ 坐标均严格分离。最小向外取整间隔出现在 $(n,2n)=(8062,16124)$，为 $637846541/10^{12}$。该号最后一盒的 $w$ 上界为 $-399999999905/10^{12}$，其 Newton 像的 $w$ 下界为 $-399362153364/10^{12}$。

### 复算与范围

在公开实验仓根目录运行，环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0。命令从固定提交提取依赖，重建 337 项清单及补段高度码。输出逐号提供判定，真谱排除项附参数盒和 Newton 像的外包围，单位均为 $10^{-12}$。给最后一条命令加 `--projection-depth 0` 可走全部 174 项的真谱判定。

```sh
replay=experiments/ch39-omega-research/replay
work="$PWD/.cache/ch39-doubled-actual-joint-scan-replay"
mkdir -p "$work"
git archive 338f1938dcd694200672e4fb9483bfb4cd7a0bc2 "$replay" | tar -xf - -C "$work"
base="$work/$replay"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$base/ch39-free-reference-chiral-gauge.py" --part cover --size 512 --cells > "$work/cover.stdout"
python3 -B -u "$base/ch39-catalog-free-reference-gauge-filter.py" "$work/cover.stdout" > "$work/baseline.stdout"
python3 -B -u "$replay/ch39-doubled-actual-joint-scan.py" --sources "$base" --prior-replay "$work/baseline.stdout" > "$work/scan.stdout"
```

| 对象 | SHA-256 |
|---|---|
| 先前的 337 个联合候选，紧凑升序 JSON | `1a7c51d99639fa1bf74ca55540198642f5127b47458c20c5ff012d30d72fe003` |
| 本次的 174 个偶目标，紧凑升序 JSON | `e28193a1928f6177734df9861e0bb771229910b0417b2f7c62059410bf7f7c93` |
| 348 个 `[编号, 高度码]`，紧凑升序 JSON | `d05765c978c09e7ae0f66e0c4f6e2218e409615257818c5143a017b7c0a5321b` |
| 67 个投影排除目标，紧凑升序 JSON | `ea5e4391a0d13113b8801f65dd8cff5b48bac4c23c5f862ff2299b0b84286422` |
| 107 个真谱复查目标，紧凑升序 JSON | `9c95d9cfecb2d74f6b04e5705315f4901a250f853bf855fe2c0ee26ec30de0fe` |
| 基线筛查末行 JSON，无换行 | `9f54897f83dc613819a7921f8c316433ffba68412f2799425397002cb02e596e` |
| 默认扫描 stdout | `eb998cd64783b1198e8cb28c7dd83120f04a71169e91dcb1854421c89acca4ec` |
| 默认扫描末行 JSON，无换行 | `18096153f8f264593402a6acaf4c3a70fc59c86d28be965427f42052f2d85aa8` |
| Python 源码 | `4dec0655d208b11101ffef90d5e238e635bd6c494300d0827d91f22c945f3b10` |

有限结论只用已认证编号、预定配对及数值可核验的严格外包围。参考双角随编号确定，覆盖的补集来自独立的全参考排除。基线覆盖的 38,402 项是联合排除，其中可有规范交点。更高编号、其他阈值流与自由参考环面的完整联合存在性仍待判定。书中原四问仍开放。 [原开放问题](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
