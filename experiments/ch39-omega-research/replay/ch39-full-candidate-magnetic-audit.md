# 旧闭格留下的 3,625 个实际编号的完整磁指数

前 77,152 枚正零点中，旧双角闭格筛选留下 3,625 个原编号。对这些编号逐一认证原 $13^4$ 周期格、严格闭合第五链、单位磁线和 Wilson 质量 $139/40$ 的完整核，**3,625 项全部可逆，其中 903 项的净指数为 $+3$**。复算没有未认证项。903 个编号提供了固定模型下的磁组成，可按原编号与其他实验的目标名单求交。[闭格及认证高度清单](ch39-free-reference-real-zero-candidates.md) · [逐项磁核证书](ch39-free-reference-candidate-magnetic-index.py) · [全表复核与编号导出](ch39-full-candidate-magnetic-audit.py)

| 原编号范围 | 磁核数 | $I=0$ | $I=1$ | $I=2$ | $I=3$ | $I=4$ |
|---|---:|---:|---:|---:|---:|---:|
| 1–72,152 | 3,376 | 1,980 | 101 | 344 | 839 | 112 |
| 72,153–77,152 | 249 | 152 | 6 | 20 | 64 | 7 |
| 合计 | **3,625** | **2,132** | **107** | **364** | **903** | **119** |

2,722 个磁核的指数异于 $+3$，连同旧闭格已排除的 73,527 个原编号，两项必要条件共排除 76,249 个。完整净三名单由复核程序的 `index_three_numbers` 按升序导出。前五项为 34、94、125、318、442，末五项为 76,784、76,785、76,951、77,029、77,117。`uncertified_numbers` 为空数组。

在原纯规范两圈流和自由第十三参考塔的闭窗中，另有独立证书排除第 34 枚、随后的七枚和再随后的八枚。这 16 个不同编号都属于磁净三名单，只与这三组逐号证书求交时余 887 枚。对完整双角环面的规范与磁联合排除，已覆盖这一模型在前 77,152 枚中的全部编号，联合命中为 **0**。[第 34 枚](ch39-real34-free-reference-gauge.md) · [七枚](ch39-first-eight-index-three-gauge.md) · [八枚](ch39-next-eight-index-three-gauge.md) · [完整环面的联合排除](https://github.com/the-omega-institute/trureturing-experiments/blob/5300a7705757a47fdba84ddb32575055cdd77850/experiments/ch39-omega-research/replay/ch39-newton-remainder-reference.md)

## 完整谱隙与分段核对

每个编号使用认证高度码给出的整段高度。259 个活动站点提供维数 1,036 的四自旋支撑。区间矩阵认证 Schur 块的负、正惯性，自由块的惯性为 $(518,518)$。完整指数为 $I=n_- -518$。若该项 Schur 谱隙严格大于 $s$，则支撑空间的逆矩阵恒等式给出完整 Wilson 谱隙严格大于 $[10+100(20+400/s)]^{-1}$。全表记录的最小 Schur 下界为 $9\times10^{-7}$，最小完整 Wilson 下界为 $22\times10^{-12}$。[磁核、惯性与全格隙的推导](ch39-free-reference-candidate-magnetic-index.md)

复核程序对分块按起始候选序号排序，逐行核对原编号、两种惯性、指数和两个谱隙，并从各行重建分块末尾统计。设 $K=10^{12}$、$s=S/K$，则以 $1/K$ 计的完整隙下界整数为 $\lfloor KS/(2010S+40000K)\rfloor$。程序以整数运算复查该值。原扫描复用了已发表的前 64 项，并接续 37 个不重叠的分块。合并后候选序号恰为 $1,\ldots,3625$。前缀逐项与已发表的 64 行相符，整表与原扫描控制器的终态汇总一致。

| 核对对象 | SHA-256 |
|---|---|
| 候选清单原始文件（含末尾换行） | `bb37365629841148e8c177eace2554afc9d66b776734ae388a9e819d4d9151aa` |
| 按候选序号排序的 3,625 个行对象 | `29820957f532164268054879f7362576e961c6b32ec641006aa935b1205d82b5` |
| 按原编号升序排列的 903 个净三编号 | `23ed460ab336c0dad82984e724f8c2ed6c1943f50859bcc7f173fd3eaa0d38d7` |

后两行均对整个紧凑 ASCII JSON 数组求摘要，无末尾换行，行对象的键按字典序排序。

## 复算

在公开复算包的解压目录中，使用 Python 3.12、NumPy、python-flint 0.9.0 和 FLINT 3.6.0。下面用一个区间重放完整磁扫描。已有完整分块时，最后一个命令可接多个 JSONL 文件，分块必须无重无漏覆盖 3,625 项。另有原控制器终态 JSON 时可加 `--controller-summary summary.json` 对照。

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B ch39-free-reference-chiral-gauge.py --part cover --size 512 --cells > cover.stdout
python3 -B ch39-free-reference-real-zero-candidates.py cover.stdout --extend --indices > candidates.json
python3 -B ch39-free-reference-candidate-magnetic-index.py candidates.json --first 1 --last 3625 > magnetic.jsonl
python3 -B ch39-full-candidate-magnetic-audit.py candidates.json magnetic.jsonl > audit.json
~~~
