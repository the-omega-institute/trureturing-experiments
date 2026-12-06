# Phase 1 核验与重放

工具链为 CPython 3.12.13、python-flint 0.9.0、FLINT 3.6.0、SymPy 1.14.0、mpmath 1.3.0 和 Lean 4.35.0（eb6cafb7290e8bd5f2937522d8d804f58f02bafc）。用 bash run.sh 执行。工作精度为 256 位和 320 位，各 Python 进程中 FLINT 线程数为 1。

每条 Arb 结果向外扩垫 \(2^{32-\mathrm{prec}}\)，以精确二进有理端点 \([\text{mantissa},\text{exponent}]\) 保存。验证脚本以有理数比较四个端点，要求 320 位区间严格在 256 位区间内部。两精度的 exact 数据逐项比较。320 位上下端点各自以精确有理数进行六位小数舍入，中点和两个端点必须产生同一字符串。结果记录在 agreement.json，三个套件分别核验 33、44、10 个区间，共 87 个。精确数据差异为 0。

golden_self_reference_check.lean 只用隐式 Init。它检查 \(n=1,\ldots,15\) 的 Fibonacci 矩阵幂和 Cassini、91 对 d’Ocagne 指标、81 个三元矩阵的分类及射影阶、3,720 个范数点和 15 个 Fibonacci 范数，以及五条整系数恒等式。顶层声明由 by decide +kernel 核验。lean_audit.txt 唯一一行为

    'cycle19_golden_self_reference_check' does not depend on any axioms

干净目录重放时只复制 run.sh、五个 Python 源文件、Lean 文件和两个 Markdown 文件。再次运行 bash run.sh 后，用 diff -ru 比对六个精度 JSON、agreement.json、lean_audit.txt、summary_manifest.json、SHA256SUMS。生成的 SHA256SUMS 覆盖所有其他交付文件。summary_manifest.json 记录执行版本、数值核验计数和源文件及主要生成文件的 SHA-256。
