# 512 个独立均匀相位格的盲测结果

在第 35 枚实际正零点给定的参考塔、十二份目标塔及原高能窗内，联合事件要求恰有一个三支规范交点，同时等权希格斯基态满足 $J>0.49196$。冻结的 512 个等面积小格中，**6 格整格满足联合条件，505 格整格被排除，1 格未能判定**。未判格按首个未完成的判定步骤计数，`yukawa-lower-bound-insufficient` 有 1 格。 阳性行的零起始编号为 14、104、248、257、335、416。[逐格证书记录](ch39-phase-density-audit512-rows.jsonl)

| 覆盖方式 | 归一面积下端（精确分数） | 上端（精确分数） | 百分比近似 |
|---|---:|---:|---:|
| 两端各自单侧 95% | $5624548397/1099511627776$ | $1754124629/68719476736$ | 0.511550% 至 2.552587% |
| 双端同时至少 95%（主区间） | $1185378929/274877906944$ | $30748333427/1099511627776$ | 0.431238% 至 2.796545% |

抽样置信度以两角独立均匀、有放回抽格为前提。所有未判格均留在分母中。采用预注册的精确二项尾和，端点向外舍入到 $2^{-40}$ 网格。两组百分比只作近似，精确端点见分数栏。[统计方法与预注册](ch39-phase-density-audit512.md)

在 RH 及此模型的双钟等分布与边界结论下，同一连续相位面积给出实际零点上联合事件的自然密度。独立的整格覆盖已将该面积确定性地夹在 $146\times10^{-6}/\pi^2$ 与 $329/4096$ 之间。[确定性面积界](ch39-global-gauge-yukawa-natural-density.md)

公开预注册提交为 `190b66e221805e7bbb09ca015663da28b18ecaaf`，随后公开原始字节的提交为 `b0a9fa006bea9da939f5566ef2b46daca4db6d7f`。评分从后者的复算包运行，行编号为 0 至 511，每行的两个 24 位格号按原始字节顺序大端解码。原始字节 SHA-256 为 `0a5541869e91411e9302535cf682091fcd32e1cf289d40760a15fd38d07f1431`。[冻结的规则](https://github.com/the-omega-institute/trureturing-experiments/commit/190b66e221805e7bbb09ca015663da28b18ecaaf) · [冻结的抽样字节](https://github.com/the-omega-institute/trureturing-experiments/commit/b0a9fa006bea9da939f5566ef2b46daca4db6d7f)

在复算目录可重新运行全体评分与汇总。

~~~sh
python3 ch39-phase-density-audit512.py score ch39-phase-density-audit512.u48be --workers 12 > scored.jsonl
python3 ch39-phase-density-audit512.py summary ch39-phase-density-audit512.u48be scored.jsonl
~~~
