<!-- deep-ptc:project-cards v1 next=R1,F5,Q1,T15 -->
# Project cards

> Maintained by Deep PTC in DeepSeek Harness: edit in a Deep PTC conversation, view 特点卡片 / Project cards.
> User-approved settings guide this project. Features and requirements are records that can be checked and corrected.

## Completed tasks / 已完成任务
<!-- card id=tasks kind=tasks rev=14 updated=2026-12-24T05:04:17.752Z -->

- **T1** [done] 查看 cryspglib 仓库最新的未提交改动 (12/23)
- **T2** [done] 完善 cryspglib 的共面自旋群实现，并在 spin-space point group（NSSPG/SSPG）层 (12/23)
- **T3** [done] 提交并推送 cryspglib 仓库当前未提交改动 (12/23)
- **T4** [done] 将现有共面非共线点群表/识别层替换为共面自旋空间群（SSG）表示与验证层：空间部分为空间群，自旋部分为有限点群操作，并提 (12/24)
- **T5** [done] 提交并推送 cryspglib 当前未提交改动（共面 SSG 表示/验证层替换点群层） (12/24)
- **T6** [done] 对 cryspglib 整个 crate 做性能审计与优化，处理所有可能出现的性能问题 (12/24)
- **T7** [done] 核查共面自旋对称性识别 — 理想螺旋符合预期，已确认默认容差下两类拟合错误及跨晶体复用风险。未改生产代码。 (12/24)
- **T8** [done] 复核共面识别修复 — 上轮反例修复；仍有角域端点漏判和旧证书误复用。 (12/24)
- **T9** [done] 核查 Rustb 共面自旋群哈密顿量强制对称化 — 共面定向测试 7/7，单轨道三点螺旋 18 组动量空间独立对照通过，未修改源码。 (12/24)
- **T10** [done] 修复共面自旋对称性识别中 solve_action 的非正交伸缩误判/漏判问题，按 O(2) 的两分支与逐原子容差求解并 (12/24)
- **T11** [done] 复核 cryspglib 第二轮共面识别修复 — 旧反例全部修复，独立算例确认 0 与 2π 共同端点仍可漏判。未改项目源码。 (12/24)
- **T12** [done] 修复 coplanar 角度回退中圆周区间交集对 0 与 2π 同一端点的处理，并显式测试零角度旋转/反射矩阵，避免极窄 (12/24)
- **T13** [done] 复核 cryspglib 共面识别圆周端点修复 — 12 项定向回归及 6 组跨零对照通过；24 组非零反射对照中，π 参数下存在 2 例极窄边界漏判。 (12/24)
- **T14** [done] 修复共面角度回退中 sin(π) 等浮点重建误差导致的主角度反射/旋转漏判：对 0、π/2、π、3π/2 的旋转与反射显 (12/24)


## Implemented features / 已实现功能
<!-- card id=features kind=features rev=1 updated=2026-12-26T19:30:57.589Z -->

- **F1** cryspglib 0.4 默认开启 irrep（debug-corep 隐含 irrep）。关闭默认功能仍可用结构、磁性、自旋群及 SpaceGroup::symmetry_ops；test-utils 独立。Cargo.toml 只对使用表示层的测试及示例设置 required-features。验证：cargo test -p cryspglib --no-default-features --all-targets，另加 --features test-utils。
- **F2** src/irrep/query.rs 的 kpoints_of 与 src/irrep/bridge.rs 的 SpaceGroup::kpoints 返回共享静态切片，按 230 群 × 两套标签按需初始化；需要所有权时用 .to_vec()。无效 u8 返回空，公开数据集的越界编号不得截成其它群。验证：cargo test -p cryspglib --test irrep_labels。
- **F3** irrep::query::data_hall_number 使用 SpaceGroupNumber 严格查询 HallNumber，不以首个设置替代。Rustb 的 CrystalSymmetryDataset 按已校验数据 Hall 返回整群，不能把它当作特定 k 点的特征标表列。验证：cargo test -p Rustb --no-default-features --features openblas-system,cryspglib --release --lib -- crystal_symmetry::。
- **F4** src/symmetry.rs 按候选方向的长度和非周期轴预选，保留完整度量及角度重试；src/hall_symbol.rs 按数据库原序逐槽匹配，旋转和平移长度不一致时在改写原点前返回 false。验证：cargo test -p cryspglib --no-default-features --lib -- symmetry::tests:: hall_symbol::tests::。
