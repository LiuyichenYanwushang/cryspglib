# R64 连续参数分导：最终验证记录（2026-11-26）

本文件记录在最终代码 `35628d2` 上重新执行的历史回归与验收证据。它不增加表示族数量：
正式验收为 **4,831 / 5,376**，剩余 **545** 个全部属于 SG200–230 的立方族，未完成、未计数。

## 1. 全靶测试（最终代码）

- 默认特性：92 个 harness，**1,211 通过 / 0 失败 / 7 忽略**。
- `--features test-utils`：92 个 harness，**1,251 通过 / 0 失败 / 7 忽略**。
- 7 个忽略 = 4 个历史诊断 + 3 个 R64 显式 opt-in（packed 抽样普查、边界见证回放、几何导出）。
- 文档测试两种特性各 **32 / 32 通过，0 失败**。
- 日志：[默认电池](<../target/r63-r64-final-battery-default.txt.gz>)、[特性电池](<../target/r63-r64-final-battery-feature.txt.gz>)、[默认 doctest](<../target/r63-r64-final-doctests-default-v2.txt.gz>)、[特性 doctest](<../target/r63-r64-final-doctests-feature-v2.txt.gz>)。

## 2. 历史全域分导审计

`audit_irrep_subduction --require-complete --require-w-complete --require-full-decomposition` 在最终库上给出
**VERDICT complete**：

- 366,260 / 366,260 个探针完整分导成功，identity-only = 0，missing = 0，error = 0。
- W73：1,006 记录 / 5,756 行全部发出并计算，字符表 5,756 冻结、0 阻塞，失配 0。
- hard_failures = 0，accounting_violations = 0，census_mismatch = 0。
- 证据：[全域审计日志](<../target/r63-r64-final-global-audit.txt.gz>)。

## 3. 旧路线字节等价

- 旧 Debug 探针（280 个 SG3–5 分区 + 2,800 份完整逐点报告）在最终库上重新构建运行，
  与历史基线**逐字节相同**：54,704,370 字节 / 3,081 行 /
  SHA-256 `e24e41e2735d338cc1996d4efc3b82ee0a8c5525d39dc66205571a212bdde9cc`。
- 普通全域普查在 4 与 8 线程下生成的三张表与历史固定表**逐字节一致**：
  probe 42,074 行 `c7b8606e…`、blocks 80,294 行 `07dedd42…`、recount 11,010 行 `a14598c1…`。
- 磁标量 gamma 表与历史基线逐字节一致：20,516,088 字节，SHA-256 `655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd`。
- 磁矩阵表（ordinary 源族）逐字节一致：14,395,741 字节，SHA-256 `0ca1b6ce4f72305f6300ce3e613c6e50821a8495615a582d18df37affba918c9`。
- 磁复合表逐字节一致：2,764,045 字节，SHA-256 `30f1057705aabf0a9877ff31a182886bf92a8a97e10a5d529dc2bf89dbf61e9c`。

## 4. 已验收夹具在最终库上的公开回放

38 个已验收 12 列夹具、共 **3,920,342 行**在最终库 ELF（`3b2cec77…`）上以多核分片方式
全部回放成功，逐夹具核对行数、具名项与完整键集合；汇总见
[回放汇总](<../target/r64-final-replay-all-v2.json.gz>)。

## 5. 身份集与边界

- 原始基线账本 5,376 个身份（gzip `30c52305…`、decoded `9e8e9ae6…`）逐条核对。
- 注册表精确给出 4,830 个连续 PIR，加上 SG1/PIR9 的独立入口，共 **4,831**；
  **多余身份 0**，**缺失 545**，且缺失项全部 `SG ≥ 200`。
- 形成 38 个已验收夹具（合计 3,920,342 行），与账本和文档一致。

## 6. 未完成与限制

- **SG200–230 的 545 个立方族未完成**：静态证明骨架与计数普查已准备
  （[原始](<../target/r64-cubc-raw-oracle.py>)、[几何](<../target/r64-cubc-geometry-review-v1.py>)），
  但估计需要约 90 万–200 万行图集与 17–30 小时单核算力；五路枚举已中断并按证据保留为
  `*-interrupted1`。没有任何立方 200–230 族被计入验收。
- 严格 Clippy 未在本轮重新执行；历史已知 18 条旧工具链诊断，不能称为严格 Clippy 通过。
- 磁混合三维目标表（38,380 行，历史 SHA `6b7d6333…`）的重生成在本记录写作时仍在运行；
  未完成前不得声称该历史表回归通过。
- 没有推送、部署、磁非 Γ、双群或兄弟项目改动。