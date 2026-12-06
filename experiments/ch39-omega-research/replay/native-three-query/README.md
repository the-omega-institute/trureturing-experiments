# 三次原生调用的有理证书

《Omega 统一论》附录 G 研究通过三次普通信道调用猜中隐藏双位的最优正确率。四个隐藏块的先验相同，每个块内的初始门在十六个门中均匀抽取。相邻两次调用之间独立施加原生反转重置。并行策略可使用任意有限参考，自适应策略还可以在相邻调用之间处理量子记忆。

| 三次调用策略 | 经过核验的下界 | 经过核验的上界 |
| --- | --- | --- |
| 并行 | 2203019181/4000821760 | 6883827/12500000 |
| 自适应 | 319447561849805/562949953421312 | 91/160 |

自适应下界严格大于并行上界。这里给出有限维数值见证的整数和有理数核验。两个最优正确率的精确值仍待确定。[模型、证明与原始见证](https://github.com/the-omega-institute/trureturing-books/blob/98cd0aa43b436b20d18b41740332d6635e5ebb75/books/omega-unification/zh/appendix-g-finite-trigram-channel-moments.md#ou-native-adaptive-parallel-three-call)

## 在实验舱复算

从本目录运行以下命令。示例使用 Python 3.12，依赖文件列出了 Linux x86_64 和 macOS arm64 的 wheel 摘要。复制仓库及依赖到本机后，四项计算都可以离线进行。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: --require-hashes -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python verify_adaptive.py
.venv/bin/python verify_parallel.py
.venv/bin/python verify_pgm.py
.venv/bin/python verify_marginal.py
```

前两项从三个 NPZ 文件核对自适应及并行测试器的上下界。后两项核对平方根测量与单比特边缘界。四项按上述顺序输出的 UTF-8 文本共 2,059 字节，SHA-256 为 `3f621b9caf408e0f92f6f7f56632e853fbb2013fb2e4ad0d490dc7d699eb54ee`。五个 Python 文件、三个 NPZ 文件与依赖清单均从书库原样迁入，原始 Git 目录对象为 `5a021e05f3adcd7f0cf9a5b6bf68323bf09403e8`。[九个文件的原始版本](https://github.com/the-omega-institute/trureturing-books/tree/98cd0aa43b436b20d18b41740332d6635e5ebb75/docs/project/native-three-query)
