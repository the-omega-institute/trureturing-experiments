# 第 72153–73152 枚规范交点预测的逐号验真

在原目录以外的首批 1000 个连续编号中，真实零点高度给出 6 个唯一规范交点，其余 994 个编号全窗无根。事前公开的平滑中点预测误判 4 项，一次有限主和割线预测误判 2 项。两列预测和计分规则在读取这些真实零点前已随提交 `5144b52b2480f30a9167826383b708944c10e9d1` 公开。[冻结的预测提交](https://github.com/the-omega-institute/trureturing-experiments/commit/5144b52b2480f30a9167826383b708944c10e9d1) · [预测名单](ch39-next-thousand-secant-forecast.md)

真实有根的全部编号依次为 **72196、72362、72439、72527、72682、72848**。表中每个编号权重相同。“漏判”表示真实有根、预测无根，“误报”表示真实无根、预测有根。

| 目标高度估计 | 真阳性 | 漏判 | 误报 | 真阴性 | 全部漏判编号 | 全部误报编号 |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| 平滑中点 | 4 | 2 | 2 | 992 | 72196、72362 | 72361、72770 |
| 一次有限主和割线 | 6 | 0 | 2 | 992 | 无 | 72604、72770 |

| 从平滑中点换为一次割线 | 数量 | 编号 |
| --- | ---: | --- |
| 挽回漏判 | 2 | 72196、72362 |
| 挽回误报 | 1 | 72361 |
| 新增漏判 | 0 | 无 |
| 新增误报 | 1 | 72604 |

第 72770 枚两列都误报。修正列找齐全部 6 个真阳性，同时保留了这个误报并新增第 72604 枚误报，合计 2 项。

## 真实高度和验真顺序

预测程序对真实零点的 12 次请求全都指向第 35 枚参考零点，新段请求为 0。预测文件已公开后，验真程序才用 Arb 的 `acb.zeta_zeros(72153, 1000)` 生成真实目标目录，核对 1000 个包围均在临界线上并且严格递增。最前、最后的纵坐标分别约为 56000.7536596130486、56691.0131644045204。在首项下界之下、末项上界之上各取距离 $1/1024$ 的高度，两端的真实零点计数分别为 72152 与 73152。

每个真实高度取最近的 $2^{-80}$ 整数码，逐枚检查半码区间包含 Arb 的原高度包围。每个编号都直接使用完整的连续弧谱和全参数窗分类，参考塔仍固定在第 35 枚真实零点，十二份目标塔来自该编号的真实高度。规范交点要求三支逆耦合在 $-0.45\le w\le-0.40$、$10^{15}\le1000e^L\le10^{16}$ GeV 的矩形内相交。每枚都完成全窗排除或唯一根认证，未决数为 0。程序先产出全部真实标签，再核对已公开的预测文件摘要并逐号计分。[验真程序](ch39-next-thousand-secant-verification.py) · [原全窗分类器](ch39-decoded-catalog-gauge-first-hit-census.py)

在本目录运行 `python3 -B ch39-next-thousand-secant-verification.py --workers 12` 可重算这一千枚。运行 `python3 -B ch39-next-thousand-secant-verification.py --audit` 可由冻结清单、真实命中列表与位图核对计分。真实位图和高度摘要使用与预测相同的打包方式。

```json
{
  "prediction_commit": "5144b52b2480f30a9167826383b708944c10e9d1",
  "inclusive_indices": [
    72153,
    73152
  ],
  "direct_full_window_cases": 1000,
  "unresolved": [],
  "files_sha256": {
    "ch39-next-thousand-secant-verification.py": "605b64eab15c944d64b3cffda61e5b20385b9d460a14c18b0eed9460ed030209",
    "ch39-next-thousand-secant-forecast.md": "828f14debb106434a89d513ddb903043facbecc800a5364bc41c195e5570810c",
    "ch39-next-thousand-secant-forecast.py": "e58333624c6ae4c96a67a0c543a971d09895c981c67c0ee8068ebf2487ecd0ec",
    "ch39-decoded-catalog-gauge-first-hit-census.py": "f9bfcd807be080350c21de1c0fa966981c47bbbd511c42e1d44270e03c4e76dc",
    "ch39-charged-unification-decade.py": "6369858b23e856626b592c92e98d7ae019f978119477c1f35bd7a8cb186d50d5"
  },
  "actual_heights": {
    "endpoint_heights": [
      "[56000.7536596130486 +/- 5.71e-15]",
      "[56691.0131644045204 +/- 2.34e-14]"
    ],
    "endpoint_counts": [
      72152,
      73152
    ],
    "heights_i128be_sha256": "407cc92729da2c5b8b56287d05d5d6fa3697554852b68d8cc555e90a9683d7b8"
  },
  "score": {
    "actual_hits": [
      72196,
      72362,
      72439,
      72527,
      72682,
      72848
    ],
    "actual_bitmap_sha256": "a19819c622071e9f9d2dc9c44291da3d948617959e69bef4f51f4f28f409cf21",
    "smooth": {
      "tp_fn_fp_tn": [
        4,
        2,
        2,
        992
      ],
      "fn": [
        72196,
        72362
      ],
      "fp": [
        72361,
        72770
      ]
    },
    "secant": {
      "tp_fn_fp_tn": [
        6,
        0,
        2,
        992
      ],
      "fn": [],
      "fp": [
        72604,
        72770
      ]
    },
    "fixed_fn": [
      72196,
      72362
    ],
    "fixed_fp": [
      72361
    ],
    "new_fn": [],
    "new_fp": [
      72604
    ],
    "net_fewer_errors": 2
  }
}
```

