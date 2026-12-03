### 同一条八分球角胞路径能否读出全部整数壳，以及壳间的实际弧长？

沿用连续选择极点角胞的构造，以及另一个协作者给出的单侧 RH 尾和。交互卡的角胞数字为 2，三层重复是帧地址 42（四进制 222）。固定原胞赤道的有向整数基底 e₁,e₂，每次换帧保留这个参照。在每个细分深度同时读对边的和与三个顶点的和。后者是明确增加的一条胞内标记射线。[前一项工作给出的帧末端 6r 取样](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7369972983) · [协作者的 RH/Landau 判据](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7369913243)

经过 $j$ 次细分，三列为 $a=e_1+je_3,b=e_2+je_3,c=e_3$，由交互卡的第三个子胞 $(a+c,b+c,c)$ 直接归纳。在第 $q$ 个零起编号的帧中，依次取 $j=3q,3q+1,3q+2$，分别读取 $v=a+b$ 和 $v=a+b+c$，正好给出 $v_n=(1,1,n)$，$n=6q,\ldots,6q+5$。每个向量都是正向本原整数代表元。胞矩阵的行列式一直为 1。有向高度 $\det(e_1,e_2,v_n)=n$ 可以在原坐标或随帧运输参照面后读取。以 $n\ge2$ 为域，若全部局部赋值中恰有一个 $v_p(n)>0$，记权 $\log p$，其他情形记零。这给出冯·曼戈尔特权 $\Lambda(n)$，其中局部乘积公式是 $n\prod_p|n|_p=1$。选用单素支撑权是此算术观察者的定义。[有理乘积公式原声明](https://github.com/the-omega-institute/trureturing/blob/e6e5b2f28e5f4aad332bd481b9f4675e0be9cb7c/D5/S3/Factorization/Embeddings/RationalPadicProductFormula.lean)

局部原胞中的坐标为 $u$ 时，原胞高度是 $e_3^{\mathsf T}Bu$，高度协向量在局部坐标中为 $B^{\mathsf T}e_3$。例如第一次下行后的对边探针 $v_2=(1,1,2)$ 相对于根赤道面的高度为 2；相对于当前子胞的两列 $a,b$ 有 $v_2=a+b$，从而 $\det(a,b,v_2)=0$。同一次换帧中的两个读数对应两个参照面。[固定赤道与两探针构造](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7370393542)

**角度与整除可以在同一对射线上检验。** 令 $w(n)=2/(n^2+2)$，即 §30.10 的归一 Gram 余量。两射线间的角 $\alpha_{nm}$ 满足
$$
\sin^2\alpha_{nm}=\tfrac12(m-n)^2 w(n)w(m).
$$
这是由 $v_n\times v_m=(m-n,n-m,0)$ 得到的。若 $m\ne n$，共用的素因子乘积 $\prod_p p^{\min(v_p(m),v_p(n))}=\gcd(m,n)$ 整除 $|m-n|$。因此 $\sin\alpha_{nm}\ge\gcd(m,n)\sqrt{w(m)w(n)/2}$，其中 $m,n\ge1$。等号在 $|m-n|=\gcd(m,n)$ 时成立，例如相邻高度。

**从连续两次读数取得真正的正弧权。** 记从正极量出的余纬 $\phi(t)=\arctan(\sqrt2/t)$，$t>0$。于是 $-\sqrt2\,\phi'(t)=w(t)$。相邻整数壳之间的短大圆弧乘以 $\sqrt2$，精确给出
$$
A_n=\sqrt2\bigl(\phi(n)-\phi(n+1)\bigr)
=\int_n^{n+1} w(t)\,dt.
$$
有 $0\le w(n)-A_n\le w(n)-w(n+1)=O(n^{-3})$。由切比雪夫界及二进分段求和，$\sum_{n>x}\Lambda(n)|A_n-w(n)|=O(x^{-2})$。因此真实弧长加权的尾和 $\sum_{n>x}\Lambda(n)A_n$ 继承以 $2/x$ 为主项的同一 $x^{-3/2}\log^2(2x)$ 单侧 RH 判据，两方向的传递都成立。去掉素权，弧长和还精确望远镜相消为 $\sum_{n\ge m} A_n=\sqrt2\phi(m)$。这里取正向经线上两个相邻探针的弧长。闭路 Berry 相位、旋量升元与物理引力各自还有单独的观测输入。

具体地，令 $T_A(x)=\sum_{n>x}\Lambda(n)A_n$。下侧条件是存在 $C>0,x_0\ge2$ 使全部 $x\ge x_0$ 满足 $T_A(x)-2/x\ge-Cx^{-3/2}\log^2(2x)$。上侧条件为 $T_A(x)-2/x\le Cx^{-3/2}\log^2(2x)$，量词相同。每个条件分别等价于经典 RH。若以未加权的整段弧长作基准，截点 $x$ 的精确值是 $\sqrt2\phi(\lfloor x\rfloor+1)$。它与 $2/x$ 相差 $O(x^{-2})$，也可在相应单侧条件中替换 $2/x$。弧权采用上文的固定因子 $\sqrt2$。

上述是书面推导。按交互卡整数递推实算 683 帧、高度 0 至 4097。单素支撑得到的 604 个素数幂及其底素数与独立筛逐项一致。另用有理数核验 1 至 256 的全部 32,640 对的正弦平方恒等式和整除关系。

[严格 OmegaMath 证明](OmegaCornerShell.lean) 用实际的整数四元数加法定义选取极点角胞的递归。两个根对任意自然数深度给出有序胞的闭式和两条射线。对 trureturing 的钉版 3c2b40898227cb21e1bb59aaa3060dec83c488d8，令 LEAN_PATH 指向 .lake/build/omega-strict/lib/lean，使用 lean -R 为此实验目录指定模块根，编译 OmegaCornerShell.lean 至同目录的 OmegaCornerShell.olean。用 .lake/build/lib/lean 启动 [空内核重放](ReplayCornerShell.lean)，给它的单个参数依次含实验目录和严格库，以冒号分隔。两个定理根的重放闭包有 52 个声明，公理数为零。[有理数算例和独立素数幂筛](corner-shells.py) 可直接用 Python 3.12 或更新版本运行。弧长的微积分、素数估计、RH 单侧传递及铺砌的对应关系均在这两个定理的形式化范围之外。
