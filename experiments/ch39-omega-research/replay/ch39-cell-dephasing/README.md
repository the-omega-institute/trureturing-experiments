# 三格的逐格退相干强度与一拍的形式

三个复二能级因子（三格）处在纯态 $\psi$ 上。第 $i$ 格约化态的布洛赫半径记作 $r_i$，逐格退相干强度取 $\eta_i=1-r_i$。本目录给出三条结论的推导和精确复算。它们是三比特量子力学内部的结论，不依赖第 39 章的解释性前提；把它们读成「世界的一拍」需要下面逐条标出的模型条件。

## 一、三角律

**结论**：任意三格纯态满足 $\eta_1\le\eta_2+\eta_3$ 及其两个轮换。$\eta_i$ 在逐格幺正门下不变。

**证明**：设 $\rho_i$ 的小本征值为 $\lambda_i=\eta_i/2$，$P_b,P_c$ 是第 2、3 格约化态的大本征值投影。由 $(1-P_b)\otimes(1-P_c)\ge0$ 得 $\langle P_b\otimes P_c\rangle\ge1-\lambda_2-\lambda_3$。$\rho_{23}$ 与 $\rho_1$ 同谱，秩一投影 $P_b\otimes P_c$ 的期望不超过 $\rho_{23}$ 的最大本征值 $1-\lambda_1$。两式合并即得。

反方向（满足三角不等式且 $\lambda_i\le1/2$ 的三元组都能由某个纯态实现）是文献结果，这里没有重证：A. Higuchi, A. Sudbery, J. Szulc, *Phys. Rev. Lett.* **90**, 107902 (2003)，式 (2)。

**整数种子上的读数**：对整数分量的 $\psi=\lvert0\rangle e_0+\lvert1\rangle e_1$（按第 $i$ 格展开），$r_i^2=1-4G_i/N^2$，其中 $N=\lVert\psi\rVert^2$，$G_i=\sum_{j<k}(e_{0j}e_{1k}-e_{0k}e_{1j})^2$。`eta_triple.py` 枚举分量取自 $\{-1,0,1\}$ 的 6560 个非零种子：三角律无一违反，$r^2$ 共有 13 个取值，无序三元组 23 种，其中 4 种取等号。

## 二、一拍只能是交换相互作用

**条件（模型）**：一拍是三格上的幺正算子，与共同旋转 $g\otimes g\otimes g$（$g\in SU(2)$）可交换，并且对三格的六个置换不变。

**结论**：这样的算子除整体相位外是 $U_\varphi=P_{3/2}+e^{i\varphi}P_{1/2}$，其中 $P_{3/2}=(S_{12}+S_{23}+S_{13})/3$。生成元是交换作用 $H=S_{12}+S_{23}+S_{13}$，只剩一个角 $\varphi$。

**证明**：共同旋转的对易子是 $\mathbb C\oplus M_2(\mathbb C)$（复维数 5），置换群在其中生成全部元素，所以与置换也可交换的元素恰是对易子的中心，由 $P_{3/2}$ 与 $P_{1/2}$ 张成。幺正性给出两个模一的系数。`exchange_law.py` 用精确线性代数核对：维数 5 与 2；若只要求与 24 元的二元四面体群可交换，维数是 6 与 3，多出一个参数。这与[有限对角门群](../ch39-finite-diagonal-gates.md)的分类一致。同目录的[三自旋交换模型](../ch39-three-spin-exchange/README.md)用的是对易子里不要求置换对称的那部分。

**从 $\lvert001\rangle$ 出发的一拍**：$\eta_1=\eta_2=\tfrac49(1-\cos\varphi)$，$\eta_3=1-\lvert1-\tfrac89(1-\cos\varphi)\rvert$。$\cos\varphi\ge-1/8$ 时 $\eta_3=\eta_1+\eta_2$，三角律取等号。

## 三、实的有理一拍只有一个

**条件（模型）**：一拍在计算基下是实矩阵。

**结论**：$e^{i\varphi}=\pm1$，非平凡的只有 $U_\pi=2P_{3/2}-1=(2H-3)/3$。它是对合，$3U_\pi$ 是整数矩阵。两格上同样的条件只留下恒等和交换，不产生退相干，所以产生 $\eta$ 至少要三格同时参与。

**读数**（`real_beat.py`）：$\lvert001\rangle$ 一拍后 $r^2=(\tfrac1{81},\tfrac1{81},\tfrac{49}{81})$，$\eta=(\tfrac89,\tfrac89,\tfrac29)$。前两格同向、第三格夹角 $\theta$、$x=1-\cos\theta$ 时，$r_1^2=r_2^2=1-\tfrac{20}{81}x^2$，$r_3^2=1-\tfrac8{81}x^2$。

## 复算

环境是 Python 3.13 与 SymPy 1.14。三个程序都在一分钟内结束，输出与 `expected/` 下的同名文件相同。

```bash
python3 eta_triple.py | diff - expected/eta_triple.txt
python3 exchange_law.py | diff - expected/exchange_law.txt
python3 real_beat.py | diff - expected/real_beat.txt
```

## 没有做的

没有推出实条件本身。没有处理 $U_\pi$ 与逐格门交替作用的长时间行为。$U_\pi$ 是幺正的，三格整体仍是纯态；作用在整个三格上的退相干仍需要三格以外的自由度。
