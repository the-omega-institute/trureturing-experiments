# 双精度认证与复演

`bash run.sh` 在当前包目录各运行一次 256 位和 320 位 Arb，随后运行 Lean 和记录比较。默认使用 `/tmp/burnol-cycle8/venv/bin/python`（python-flint 0.9.0、FLINT 3.6.0、SymPy 1.14.0、mpmath 1.3.0）及 `/Users/auricstudio/.elan/bin/lean`（固定 `leanprover/lean4:v4.35.0`）。可通过 `CYCLE15_PYTHON` 与 `CYCLE15_LEAN` 指向同版本工具链。FLINT 单线程运行。

`*_exact.csv` 的每一行对应一个精确记录。梅滕斯乘积以十六进制 `分子/分母` 存完整约分值。Möbius 扫描的 SHA-256 输入是依次连接的有符号 1 字节 $\mu(n)$ 与有符号小端 4 字节 $M(n)$，$n=1,\ldots,10^6$。有限范围内 $M(n)^2\le n$，从而 $M(n)^{2k}\le n^k\le n^{k+1}$ 对所有整数 $k\ge1$ 成立。

`*_balls.csv` 中一行对应实数外包区间，复数分实、虚部，两端点都是整数尾数乘 $2$ 的整数幂。展示列为约 16 位有效数字。区间端点由 Arb 向外舍入，比较器用精确有理数核查 $L_{256}<L_{320}<U_{320}<U_{256}$，并按键统计吻合、重叠和严格内含。

$E_1(z)$ 的两个半平面支路由水平积分 $e^{-z}\int_0^\infty e^{-u}/(z+u)\,du$ 计算。对 $\Im z\ne0$，截断在 $u=256$，乘 $e^{-z}$ 前的尾项模上界为 $e^{-256}/|\Im z|$。Arb 的直接 `expint(1)` 与原区间有重叠。用 `ei` 交叉验算时使用 $-\operatorname{Ei}(-z)-i\pi\,\mathrm{sgn}(\Im z)$。mpmath 1.3.0 的对应函数名为 `e1`，以高精度作独立数值对照。另用 Arb 在 $u=\ln 2$ 到 $\ln 100$ 积分 $e^{-(s-1)u}/u$，核查两个 $E_1$ 之差，并在 $\Re s>1$ 用另一条实路径及有界尾项核对 $E_1((s-1)\ln 100)$。

`lean_audit.txt` 包含精确版本和单条公理审计。零导入源文件用 `by decide` 核验两个有限有理乘积、六个整数音差分离见证、$M(100)=1$、$M(200)=-8$ 及逐项平方界至 200。

要独立复演，请在空目录只复制以下九个输入，再运行脚本。将新旧目录下各 CSV、`agreement.json`、`lean_audit.txt`、`summary_manifest.json`、`SHA256SUMS` 用 `cmp` 逐项比较。完整包可用 `shasum -a 256 -c SHA256SUMS` 检验。

```sh
cp /path/to/bundle/{analysis.md,certification.py,omega_prime_sieve_check.lean,run.sh,suite1_commas_and_diophantine.py,suite2_strobe_waiting_discrepancy.py,suite3_euler_sieve_and_rh_strip.py,verification.md,verify_agreement.py} .
bash run.sh
shasum -a 256 -c SHA256SUMS
```
