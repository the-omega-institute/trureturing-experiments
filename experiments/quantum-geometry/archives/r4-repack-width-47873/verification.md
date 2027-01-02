# 同请求搜索验收的重装整数位宽

`UnpackSeam` 使用同一原有终带，传递原 `originalRead`、`unpack`、`pack` 和重装验收。成功分支的整数宽度至多 8·max(2·(wire.size+C), D)，C 来自原上下文，D 来自原声明。无证书分支不重装，原搜索终带读回零。

`BoundedRepack` 对任何 `TypedSKGoalCodec.encode Γ a < 2^width`，从原目标的分隔帧推出 2C≤width、D≤width，再用 `receipt_exists` 的原搜索输出界消去 C、D。**同一原重装整数的位宽 ≤ 8·(2·outputWidth(width)+width)**。原终带、相同重装请求、最终验收的真停观察、搜索和验收合计预算及峰值仍在定理内。148 位原固定应用搜索输出 545 位，实际后续接收参数为 790 位。在固定例不求值整个合法输入类的 outputWidth。

二进制位宽是重装参数的尺寸。重装的纸带格数、总运行成本和生产接收分别由原验收结算。 [实际数值译码上游归档](https://github.com/the-omega-institute/trureturing-experiments/commit/95bf79e9403cc2b5befa79b1ff5d197bee3727ef) · [原 R4 #47873](https://github.com/the-omega-institute/trureturing/issues/47873) · [R5 #47](https://github.com/the-omega-institute/omega64mm0/issues/47)

[原参数和对象摘要](runs.tsv) 绑定两次原 Lean 4.35.0 单线程 `--trust=0`，均内外 0、stderr 空、公开定理只用标准三公理。[原运行与被保留的前驱](original/) · [固定归档清单](SHA256SUMS)
