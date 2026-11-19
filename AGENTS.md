# AGENTS.md

Guidance for coding agents working in this repository: the round-by-round ledger,
the current baseline and the verification gates that must be re-run after every
change.

History of the name: this file used to be `CLAUDE.md`.  On 2026-09-23 it absorbed
the progress/risk list that had been drafted as `AGENT.md` and was renamed to
`AGENTS.md` -- the workspace-instruction candidate list of the harness in use is
`["AGENTS.md", "CLAUDE.md"]` (plus the `.local.md` overlays), so the singular
`AGENT.md` is **not** loaded as workspace instructions.  Historical entries below
that say "按 `CLAUDE.md` 跑基线" refer to this same file.

---

## 当前状态：进度、剩余工作与已知风险（先读这一节）

> 本文件的工作区指令预算是 65536 字节，超长时**只加载开头部分**，所以这一节放在最
> 前面；下面是按时间累积的轮次账本，保留历史措辞，**勿把中间阶段的数字当当前结论**
> （每个被推翻的阶段都在原处标注了撤销）。
>
> 本节原始基准：`00d85ef`（2026-09-24；本轮性能改动尚未提交）。当前风险与待办
> 见 §3。

### 正交 γ 标量物理线（P4 / R63，2026-11-20；基线 aeb694c）

[实现](<src/irrep/subduction_physical_line/orthorhombic.rs>)接入 SG25–27 各 16 条 LD/Q/G/H 物理配对，共 48 条。
保留原始 PIR 与实际单一 CIR 身份，参数沿 e_z，保留四类横向偏置；原始 irtranslation 等于 Seitz 平移，
共享字符核继续使用完整 t。母群动量周期都是 1，具名字符周期分别为 1、2、2；
SG26/27 的 b+1 按含轴向半平移的操作翻转点符号而置换具名来源。W73 和高层路由未改。

[独立端点证明](<target/r63-endpoint-report.md>)覆盖 80 个固定上下文和 1,280 个同母群配对（含 960 个跨族配对）。
56,576 个精确臂方程的 37,440 次候选根出现全在切点，4,480 个开区间没有固定目标命中。
[夹具](<tests/physical_orthorhombic_line_boundaries.tsv>)核验 5,760 个闭点及 11,520 个有序目标身份；
1,184 个不等价字符对保留正确的 constituent 顺序。[最终复核](<target/r63-final-delta.md>)通过。
新回归覆盖 20,480 次限制和 662,400 个完整矩阵；[最终库 A/B](<target/r63-lead-legacy-final-cmp.txt.gz>)
与旧库逐字节匹配 280 份分区和 2,800 份完整分导结果。

发布版默认 1,194/0、test-utils 1,234/0（各 4 个历史忽略，分别 90 个 harness）；doctest 各 32/0，
debug 公开 25/0、模块 2/0，四组严格 Clippy、fmt/diff 与原始档案核对通过。普通 366,260 次完整分导、
W73 的 5,756 行及[普通/磁四八线程整表](<target/r63-battery-v7-fullfield.txt.gz>)与旧基线一致。
单核串行，运行 DATA512MiB；大测试编译与 lint 切到 DATA5120MiB，其余编译 4096MiB，保留失败回执。
SG4 原始重验仅资源读数不同，科学字段完全相同。测试日志和表即时校验压缩；[193 件执行产物](<target/r63-accepted-binary-archive-v2.json>)
由 3,500,633,136 字节压为 335,489,663 字节，逐成员复验后仅清理[清单原件](<target/r63-binary-cleanup-v2.json>)。

原 5,444 缺口已接 **68 条**，余 **5,376**，不与 W73 混计。其余连续族、磁非 Γ、P5–P7 尚未完成。
按用户指令 R63 收尾后停止，未开始 R64，未推送、部署或修改其它项目。

### 一般胞共线 SSG 识别（2026-11-18；feat/spin-group-general-cell）

用户要求做破坏性 API 变更：标准胞精确 API 只留作 test 用，默认公共入口改为一般胞识别。
分支从 `b8c2606` 建立，最终代码/文档提交 `67686c6`（本账本提交在其后；未 push；旧 `feat/spin-group` 已删除）。

- **S1 `88507a1`/`de049e0`**：私有 `standardization.rs`。空间投影送普通 MSG Type-I 辨识，
  采用 `x_std=T x_in+shift`、`R_std=T R_in T^-1`、`t_std=shift-R_std shift+T t_in`；
  通道从不映射成 MSG time reversal；记录 frame 用合成不变度规，1,421 条全部可标准化。
  独立复核 `target/spin-group-general-s1-review.md` PASS(bounded)，指出 L0/type-II 投影折叠、
  原胞中心化扩展与残余 gauge；独立测试 `src/spin_group/standardization/independent_tests.rs`（11 项）。
- **S2 `4971464`/`682989b`**：私有 `frame_matching.rs`。把输入直接复合到每条记录自己的
  frame，不压缩记录本身；先 exact phase，再按需做 origin gauge（RREF 有理候选）、
  Preserve-only 平移陪集扩展（`det<1`）和 proper signed-permutation normalizer 搜索。
  全部 1,421 条在自 frame 识别；独立复核 `target/spin-group-general-s2-review.md` 初判
  FAIL(bounded)，F1 大记录 origin 假阴性与 F2 调用者 tolerance 被忽略已在 `682989b` 修复，
  17 项 frame 测试（含 reviewer 11 项）通过；残余 F3–F6 见
  `target/spin-group-general-s2-followup.md`。
- **S3 `1b03579`/`0a16cbb`**：默认公共 API 改为
  `identify_collinear_spin_space_group(&Crystal, &CollinearSpinGroup)` 及 tolerance 变体；
  旧标准胞 `identify_collinear_standard_cell*` 与 raw `identify_collinear_signature*`
  仅在 Cargo feature `test-utils` 下暴露，四个旧 integration 测试文件加
  `#![cfg(feature = "test-utils")]`。新增默认 `tests/spin_group_general_identification.rs`（6 项）
  和 reviewer 独立文件 `tests/spin_group_general_identification_independent.rs`（默认 11 项，
  feature 12 项）。Crate version 升到 `0.3.0`。S3 独立复核
  `target/spin-group-general-s3-review.md` PASS(bounded)；F1/F2 文档与命令、F3–F8 已在
  `0a16cbb` 关闭，见 `target/spin-group-general-s3-followup.md`。
- **S4 最终证据**：HEAD `67686c6`（默认）与同 HEAD `--features test-utils` 各跑全量
  all-targets，均 exit 0：默认 **90 result 段、1,192 passed / 0 failed / 4 历史忽略**，日志
  `target/battery-general-final-default.log`，SHA-256 `033d3a6bf5f63a0bd0211b349620c9396b52fe4ec7b0ccf836fc55a49ebc986a`；
  feature **90 段、1,232 passed / 0 failed / 4 历史忽略**，日志
  `target/battery-general-final-feature.log`，SHA-256 `db241ca962b0ffd9e71c1766cb51801aed7f017709a88c3f94b4ebb20638ab5c`。
  doctest 32/0；默认与 feature 严格 clippy `-D warnings`、包 fmt 通过。S4 独立复核首轮
  `target/spin-group-general-s4-review.md` 为 FAIL(bounded，仅 release/docs/metadata)；
  `67686c6` 修复 VERSION/依赖 0.3.0、MSG 独立性措辞、stub、固定 standardization symprec 文档，
  见 `target/spin-group-general-s4-followup.md`。reviewer 写的
  `tests/spin_group_general_final_acceptance.rs` 17/0（默认与 feature），其完整默认统计为
  1,175+17、feature 为 1,215+17。
- 已文档化的边界：有限原点/proper signed-permutation normalizer，不是任意 affine normalizer；
  中心化原胞缺失平移只按 Preserve 提升（type-II 自旋平移应用常规胞区分）；部分横向反平移
  超胞会显式 `NoExactMatch`；回退搜索有界但大输入可达数秒；标准化 symprec 固定 1e-5；
  `Ambiguous` 是防御性分支。所有不支持情形 fail closed，不静默返回错误编号。
- Rustb 迁移指南和 `docs/spin-group.md` 已改用 `&crystal,&group` 入口；共面/非共面、
  一般 setting 归一化、SU(2) 相位、轨道 sewing/H 投影仍不在范围。未 push，未删除其它项目。

### 自旋群数据库与共线识别（2026-11-11；feat/spin-group）

用户目标缩减为只完成共线部分；共面/非共面推迟。新公共层 `src/spin_group/` 独立于 MSG：
`CollinearAction` 通道与 `OperationKind` 反幺正性分离，完整群含幺正半群与 `A0=[C2_perp T||E]`
反幺正陪集；共线商签名不引入有向磁轴，全局自旋旋转是等价。
钉死 FindSpinGroup 共线数据库 1,421 条（release id=2，source_sha256 `fcb74e80…`，manifest
`4216cdee…`，identifier list `29fa9858…`），生成 `src/spin_group/database/ssg_collinear_data.rs`
（29,457 条商签名操作）；公开编号 `G0.L0.k_index.map_index.L`，不是旧文档写的 `G0.L0.it.ik`
（独立 S1 复核纠正）。标准胞精确识别 `identify_collinear_spin_space_group` /
`identify_collinear_signature`：无 setting/basis/supercell 搜索，非匹配返回 `NoExactMatch`；
平移容差默认 1e-8 且可显式覆盖；全部 1,421 条签名自识别通过。独立子代理复核分别给出
S1/S2 PASS 并把独立 Rust 测试入库：
`tests/spin_group_database_independent.rs`（9 项）与
`tests/spin_group_identification_independent.rs`（12 项）。
旧 `collinear_spin` 公共 API 已删除（模块转私有，26 项旧测试迁入 `src/collinear_spin_tests.rs`
作为内部引擎回归）；README、`docs/spin-group.md` 已更新，旧 `docs/collinear-spin-group.md`
保留为迁移 stub。当前公开共线测试：`tests/spin_group_collinear.rs` 7 项、
`tests/spin_group_identification.rs` 10 项、database 9+9 项，另有 lib 内旧引擎回归。
S4 已完成。最终全量 all-targets 电池（HEAD 8c4e1c0）exit 0：87 个 result 段、1,164 passed、
0 failed、4 项既有历史忽略（无新增忽略）；日志 `target/battery-s4-final.log`，SHA-256
`eb5357e8f1aa1b86911b58825ec21c7f90a79e7dd71d0dc4580976a91e62701c`。doctest 32/0，严格
all-targets Clippy 与包 fmt 通过。最终独立复核 reviewer-s4 给出有界 PASS；其唯一 MEDIUM N1
（显式容差 >1/3 时可合并不同操作并返回错误编号）已修复：新增 `MAX_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-2`
及上限校验和边界测试，N2–N6 的账本/生成器 rustfmt 说明/文档小问题已处理。最终公共测试：
`spin_group_collinear` 7、`database` 9、`database_independent` 9、`identification` 10、
`identification_independent` 12、`cutover_independent` 8、`final_acceptance` 9；lib 内旧引擎
`collinear_spin` 28 项（26 迁移 + 2 原有）。Rustb 迁移指南
`docs/rustb-spin-group-migration.md` 已提交并由最终复核对照 Rustb 源码逐行核查。分支
`feat/spin-group` 当前 HEAD 为账本提交前的 `8c4e1c0`；未 push。一般 setting 归一化、共面/
非共面、不可约表示/SU(2) 相位、轨道 sewing/H 投影仍不在当前实现。共线目标已完成。

### 共线 C2T 反幺正补全（2026-11-10；基线d5218ee）

用户指出常规无SOC共线模型还具有 `A0=[C2_perp T||E]`。原入口仍是幺正**子群**，不是否认该对称；
现由主agent亲自新增[显式扩展](<src/collinear_spin.rs#L210-L310>) `group.with_spin_only_time_reversal()`，返回只读
CollinearSpinTimeReversalGroup。调用者承诺不存在轨道TR破缺，不能由原子/磁矩自动认证实际H或Wannier规范。
A0保持up/dn但反幺正，k→−k，自旋1/2平方+I，不强迫Kramers或同k的up/dn简并；幺正Swap仍不共轭。

只在当前有限商层构造 `G x {1,A0}`：前n原幺正顺序，后n为gA0；总channel仍eta_g，kind独立决定共轭及动量负号。
拥有原证书、借用原映射，按基表及anti XOR算完整产品/逆元，不复制四倍表或重做八倍三元检查；所有非法索引先拒绝再取模。
真实W/t/整数q/epsilon不因anti取负。A0索引是原单位**商类代表**，不暗中归零；E的t=2+1e−6测试保留anti平方q=2/epsilon≈1e−6。
旧数值/搜索/验证核、MSG语义与irrep数据完全未改。

[新契约](<docs/collinear-spin-group.md>)区分连续核与有限层：A0反转U_z角度，完整连续spin group不称直积；
SU(2)中心和Bloch相位另证，anti Swap可平方−exp(−ik.q)，不由商类order2推出+I。
任意轨道规范需Q0(k)，输入k约定下gA0的sewing为P_g(−k)Q0(k)；共同实轨道规范才有H_sigma(−k)=H_sigma(k)*，
**不是**对Bloch H(k)直接取实部。H0/Hz都受A0约束，完整半线性平均分母2|G|；仍未实现Rustb轨道sewing或H投影。

新增[3项公开回归](<tests/collinear_spin.rs#L261-L505>)，本文件26/0；旧模块2/0保持。覆盖96元非交换cubic扩展全部triples、
四种kind×channel、原始代表/非零q/epsilon、边界索引、FM无Kramers及实hopping的复Bloch正控制；旧odd-sin toy保留为A0假设负控制。
[最终独立增量复核](<target/collinear-c2t-review.md>)有界PASS，绑定0495de8e实现；其9,216对/884,736三元组、96个4×4半线性产品与36项复gauge检查
是独立Python数学探针，reviewer未运行cargo，不冒称生产轨道表示或无限输入穷尽。旧数值复核报告原字节未覆盖。

冻结258输入的[新核心电池](<target/r62-battery-collinear-c2t-core-v1-audit.txt.gz>)16腿/81壳/85池全0：
1,093列出=**1,089通过/0失败+4历史忽略**，身份不变；实际日志另验32 doctest（含更新后的API示例），无忽略/过滤。
严格debug/release all-target Clippy、包fmt和暂存/工作区diff检查通过；debug26+2另在DATA512执行。
四组Python、oracle/方向串及[额外W行门禁](<target/collinear-c2t-pinned-other-wave-rows-final.txt.gz>)通过，仍73/1,006/5,756/0失败。
三张普通完整TSV的4/8字节、原SHA及含表头42,074/80,294/11,010行保持。单CPU7、低优先级串行，编译4096/运行512MiB DATA是逐进程限制而非总RSS；
不把调度差异当性能结论，不冒称旧P4磁Γ/物理源专项cohort重跑。P4计数及整体待办不变，项目整体仍未完成。

日志/TSV即时校验压缩。[新93件归档](<target/collinear-c2t-binary-archive-receipt.json>)含5个同inode别名，
1,848,534,272原始逻辑字节压为180,759,230字节；逐成员字节/SHA及gzip EOF/CRC核验后，
[清理回执](<target/collinear-c2t-binary-cleanup-receipt.json>)只删93个逐项核对的精确生成路径。旧档案保留，未删其它项目、push或部署。

### 独立共线自旋群检测、验证与原子映射（2026-11-10；基线dcc31da）

按用户本次新需求，由主agent亲自实现[独立模块](<src/collinear_spin.rs>)及根导出：
`detect_collinear_spin_group` / `validate_collinear_spin_group` 接受原始 Crystal、Signed/Vectors 磁矩和三个独立绝对容差。
Preserve/Swap 只是**幺正有限商群**的独立通道标记，不借用 MSG time_reversal，不随空间旋转套轴矢量规则，
不添加复共轭或动量负号。旧 MSG/TR 语义、irrep 数据与算法均未改。完整[契约](<docs/collinear-spin-group.md>)明确
输入胞整数平移格、连续轴向旋转、SU(2) 中心相位及 no-SOC 适用边界；**没有实现 Rustb 的轨道规范、sewing 或 H 投影**。

结果只读，保留输入操作顺序和原始位置/Seitz 代表，逐原子输出 permutation、i64 cell shift、分数位置残差及有符号磁矩残差；
乘法表保留商代表、整数 q 和实际 epsilon。验证单位、重复、全部有序乘积唯一命中、两侧逆、结合律、置换/整数运输复合与 q cocycle。
显式目标不增删操作，发现后的完整候选也经同一验证器；不闭合或数值不可解析具型拒绝。零矩仍参与结构匹配，全零/不可辨识磁轴拒绝；
向量先检查共线性，实际范数的舍入界进入大小比较，不能只比正负或用横向容差掩盖大小差异。

数值防线包括整数/小数拆分、i128 输运、原始坐标下重建、逆矩阵 BA/Neumann 外包、最多4096周期像和歧义拒绝；
FMA/TwoSum 外包贯穿 affine、Cartesian 距离、metric、Seitz 及向量规范化/投影/范数，无法辨别的容差临界带返回 NumericalRange。
仅在[两个既有搜索入口](<src/delaunay.rs>)与[旋转转换](<src/symmetry.rs>)复用新增[宽 determinant/checked cast](<src/mathfunc.rs>)，
避免候选返回前 i32 中间溢出；范围检查放在旧 mat_is_int_matrix 之前，无法完整表达旋转时全搜失败而非返回饱和子集。

新增[23项公开回归](<tests/collinear_spin.rs>)及2项模块回归：FM 独立轴、半平移 AFM、带非磁 marker 的 C4 altermagnet、
复 hopping 的消费者 toy、螺旋/换代表元、偏斜周期像与非法输入，并覆盖审计发现的大整数消去、奇异假逆、大 W/metric/Cartesian 消去及向量范数误判。
H/P 仅是 toy oracle，不冒充生产轨道表示、全实空间 covariance 或幂等投影。
[最终独立只读复核](<target/collinear-final-review.md>)绑定7b9e9d54实现，给出有界PASS；
68,915项 Fraction scalar、12,000项范数、12,000项 Decimal 磁轴分量检查是独立数学探针，不冒称 Rust 二进制测试或无限输入穷尽。

冻结258输入后的[核心电池](<target/r62-battery-collinear-core-v2-audit.txt.gz>)16腿/81壳/85池全部退出0：
1,090列出 = **1,086通过/0失败 + 4历史忽略**，忽略身份不变；实际日志另核验32 doctest（含新示例）、无过滤/忽略。
严格debug/release all-target Clippy、包fmt、暂存/工作区diff检查通过；debug新增23+2也分别在DATA512下执行。
四组Python单元、oracle/方向串门禁及[额外W行检查](<target/collinear-pinned-other-wave-rows-final.txt.gz>)通过，后者仍73源/1,006记录/5,756行、checks_failed=0。
三张完整普通TSV的4/8字节、原SHA和含表头行数42,074/80,294/11,010均保持。不把本核心电池称为R62专项磁Γ/物理源大cohort重跑；
旧P4物理20入口及5,424缺口计数未变，**整个项目仍未完成**。

初版独立审计的反例保留在[历史报告](<target/collinear-review-independent.md>)，均明确绑定旧哈希；最终报告只绑定修复后版本。
实跑debug-v3曾22通过/1失败，证实范围检查在旧整数判定后会静默丢操作，前移后23/23通过。
核心v1仅因PATH的Python3.7缺少标准库方法失败在发现阶段，未冒充验收；最终v2及子进程显式用系统Python3.10全跑。
所有失败日志保留，未放宽门槛。单核低优先级串行，编译4096MiB/运行512MiB DATA是逐进程限制，不是总RSS，也不作并发性能结论。

每腿日志/TSV即时压缩并校验。最终[93件归档回执](<target/collinear-binary-archive-receipt.json>)含5个同inode别名，
将1,848,015,256原始逻辑字节压为180,629,643字节，逐成员字节/SHA和gzip EOF/CRC核验；
[清理回执](<target/collinear-binary-cleanup-receipt.json>)仅删除93个逐项核对的精确生成路径。未删其它项目、push或部署。

### SG5 C心标量β物理线闭合（P4 / R62，2026-11-07；基线4891692）

主agent亲自接入[四条SG5来源](<src/irrep/subduction_physical_line.rs>)：PIR79/80、89/90分别对应真实CIR83/84、93/94，
LD1/2与U1/2的偏置为0与(0,0,1/2)，点系数±1。只复用既有完整t相位、共同折叠/求解/重建和精确格坐标步长；
未改共享字符核、旧W73、单CIR单位周期guard或高层路由。每条保留一个实际CIR及其整字符共轭，不添加心格臂或伪造LE/UA行。

C心格为Z³+Z(1/2,1/2,0)，倒格(h,k,l)须h+k偶数。母群动量和具名字符周期均2，正负动量仅整数b碰撞；
b+1改变心平移字符而非SG4式点符号交换。G=gcd(2(L_H基矢)_y)、A=gcd(G,各代表2t_y)分别给碰撞/等价步长1/G、1/A；
U的实际(−1)^t_z不从字符中消去。仅SG5物理分区接纳完整C心格代表并验证2e_y的倒格条件。边界见[契约](<docs/physical-line-subduction.md>)。

[原始端点证明](<target/r62-boundary-review-report.md>)覆盖14上下文、50固定CIR/52臂/46owners，穷尽1,248方程；
712次根出现均在切点，160开区间无隐藏固定命中。[夹具](<tests/physical_centered_line_boundaries.tsv>)保留216次闭点/432完整有序tuple；
208次重复字符、8次为记录55的±i，55/57/65非零位移与U标签均保留。SG5 V1/L1为普通二维、多臂且确证不命中，不误称compound。
[正式新cohort](<target/r62-centered-cohort-audit-v1.txt.gz>)4/8各40,320调用/662,400原始2×2矩阵，19类破坏控制拒绝；
旧16来源的全部16字段逐字等于R61。20来源40腿总计每线程数201,600调用/3,542,400矩阵；720参数采样不冒称有理数穷尽。

[实际新库复核](<target/r62-final-review-report.md>)绑定d54d85e1 v3库及31件依赖闭包：17,208精确查询、1,912成功报告中
1,800完整矩阵重建、112仅用于非法目标控制准备；23,712原始矩阵及2,308来源操作通过。448极值尝试为112成功+336具型溢出拒绝。
旧16来源/28上下文的完整Debug为44,259,322字节，与真实旧库逐字相同；另旧73W表/旧两源/单CIR有界golden仍6,011,961字节。

[核心电池](<target/r62-battery-core-v1-audit.txt.gz>)16腿/84池/80壳，1,065列出=**1,061通过/0失败+4历史忽略**；
忽略身份不变，doc31另经实际日志数验。[补充电池](<target/r62-battery-supp-v1-commands.json>)31/31命令，debug公开23/模块2
（另554 filtered）、严格debug/release Clippy、exact-rank4及官方单斜13帧/262行/105非零原点/0差异通过。
Γ151,068、普通二维43,492/compound7,556、三维38,380完整TSV的全部字段4/8/R60保持；联合仍1,313源/16,721记录/240,496双η。
原三ordinary表42,074/80,294/11,010是**含表头总行数**，SHA和整表保持。全档案native SG3的53,277输出字节等于R60，
严格解析10,294 PIR/11,202 CIR；另新增本轮fresh SG4与[SG5原始证书](<scripts/verify_centered_line_sources.py>)，各按其有界前缀范围认证。

[最终独立证据复核](<target/r62-final-acceptance-review.md>)有界PASS。410输入、646核心、120补充及245物理/复核证据逐项核对；
245包含更多前置/实际库复核证据，不与R61仅72采样子集机械比较。原236清单保留，v2显式补入9个原始保留映射。
五次终审读取器的归档位置、libtest注记、表头计数、doctest资源层级和PIR数字字段解释修正均保留；完整v6复验通过，未改科学产物或降低门槛。

单核低优先级串行，DATA编译4096MiB/运行512MiB为逐进程限制，不是总RSS；SG4/5 native另有AS512，doctest编译4096而生成测试另限512。
补充总时13,353.74秒/最大单进程RSS3,157,692KiB，不作并发性能结论。终审修复**尚未执行的清理辅助脚本**在优化Python下跳过assert的风险，
显式非assert启动拒绝和六项拒绝控制通过。[90件归档](<target/r62-accepted-binary-archive-receipt.json>)将1,907,467,032原始逻辑字节
压为189,924,960字节，逐成员字节/EOF/SHA核验；[清理回执](<target/r62-binary-cleanup-receipt.json>)另验CRC后仅删除90个精确原路径。
四份被测说明/账本的[原字节](<target/r62-pre-ledger-preservation.json>)保留，功能源、测试和夹具不因收尾改写；旧封存不覆盖。

原5,444缺口现**20个**显式物理入口/分区（SG3八+SG4八+SG5四），另**5,424**待接，不混入旧W73。
其它连续族、磁非Γ（先SG1 Z1）、P5/P6/P7继续按[计划](<docs/completion-plan.md>)推进，**项目整体未完成**。
持久目标仍paused/disarmed、revision16（运行时拒绝恢复），按直接继续指令工作，不另建目标绕过。未删除其它项目、push或部署。

### SG4螺旋标量β物理线闭合（P4 / R61，2026-11-07；基线1a7715f）

主agent亲自完成八条SG4显式物理来源及精确分区；用户已明确继续，下面R60停止措辞仅为历史。
[实现](<src/irrep/subduction_physical_line.rs>)接入LD1/2、U1/2、V1/2、W1/2的PIR56/57、68–73，真实CIR为56/57、72–77；
六对编号不同，命名空间未合并。Seitz与irtranslation同含y=1/2，仍用完整t相位，未改共享相位核/求解器/旧W73/单CIR/高层路由。
新增parent_character_period()：SG3为1、SG4为2；动量周期仍1，b+1交换±来源，半整数碰撞仍保留±i，不当重复标量。
2gb整数/Ab整数条件分开；模2按整数商奇偶与分数余项比较，不构造溢出的规范化参数。范围见[契约](<docs/physical-line-subduction.md>)。

[原始子端点审计](<target/r61-boundary-review-report.md>)穷尽12上下文、24固定CIR/所有臂及20owner，2,432命中方程给出
512次点/1,024完整tuple、416开区间，无隐蔽固定命中；[夹具](<tests/physical_screw_line_boundaries.tsv>)已接公开回归19/0。
[八源采样审计](<target/r61-screw-cohort-audit-v1.txt.gz>)4/8各69,120调用/1,094,400原始矩阵，整表逐字一致；
旧八源4/8各92,160调用/1,785,600矩阵，全部16字段仍等于R60。720有理参数采样不冒充穷尽。
[最终独立实现复核](<target/r61-final-review-report.md>)绑定新37ca2622发布库及31件依赖闭包：30,208精确查询、
4,128成功（含192极值成功）、48,960原始矩阵、4,104来源操作、2,384拒绝控制；768极值尝试中的576是具型溢出拒绝。
旧73W及有界旧入口完整Debug与R60归档6,011,961字节相同，不是旧库重新执行或全部旧上下文完整Debug复查。

[核心电池](<target/r61-battery-core-v4-audit.txt.gz>)16/16腿、84/84池、80壳，1,061列出=**1,057通过/0失败+4历史忽略**；
忽略项身份与基线不变，不当通过。doc31、严格release Clippy及Python/oracle门禁通过；三张完整TSV原计数/SHA保持。
[补充电池](<target/r61-battery-supp-v1-commands.json>)29/29命令，debug公开19/模块2、严格debug Clippy、native全档案10,294/11,202
及SG3全部证书字段、exact-rank4、官方单斜13帧/262行/105非零原点/0差异通过。Γ151,068、普通二维43,492/compound7,556、
三维38,380在4/8下全部字段逐字等于R60；联合仍1,313源/16,721记录/240,496双η。矩阵7、目标13、新SG4 cohort13类破坏控制保留。
[最终证据复核](<target/r61-final-acceptance-review.md>)有界PASS，无已确认差异。冻结448输入、646核心产物、114补充产物及72物理证据，
执行后逐项校验；随后仅更新四份说明/账本并保留原字节。新TSV末尾空白已检查，最终暂存/工作区与收尾封存另留记录。

单核低优先级串行；DATA编译4096MiB/运行512MiB是逐进程数据段限制，不是总RSS上限。进程内jemalloc配置解决原优化级别编译；
Python单元线程栈缩为8MiB；[磁盘原始行适配](<target/r61-native-loader-review.md>)保留全量严格解析/交叉绑定和SG3证明，
53,277输出字节等于R60，峰值437,288KiB。旧OOM、计数/标签、线程创建、shell引用失败均保留；core-v2/v3仍算失败。
工作区fmt仅报兄弟Rustb两文件格式差异，未触碰；本包fmt通过。每轮日志/TSV立即校验压缩；
[90件执行产物归档](<target/r61-accepted-binary-archive-receipt.json>)将1,906,999,232字节压为189,768,730字节并逐成员核验，清理有单独回执。

原5,444缺口现**16个**显式物理入口/分区（SG3八+SG4八），另**5,428**待接，不混入旧W73。
P4其它族与磁非Γ、P5/P6/P7仍按[计划](<docs/completion-plan.md>)推进；不是全项目完成，不因历史R60停止而暂停。
持久目标仍paused/disarmed、revision16（运行时拒绝恢复），不另建目标绕过。未删除其它项目、push或部署。

### SG3 标量β物理线的八来源闭合（P4 / R60，2026-10-29；基线e71cac8）

主agent亲自增加六条不可变来源30/46/47/48/49/50及负C₂点表，形成LD1LE1/LD2LE2、
U1UA1/U2UA2、V1VA1/V2VA2、W1WA1/W2WA2的完整八来源窄域。真实CIR分别为LD1/2、U1/2、
V1/2、W1/2；SG3中PIR/CIR编号恰相同，但仍是两个档案命名空间，没有LE/UA/VA/WA存储行。
四组k₀依次(0,0,0)、(1/2,0,1/2)、(0,0,1/2)、(1/2,0,0)，方向均(0,1,0)，C₂点值±1。
[实现](<src/irrep/subduction_physical_line.rs>)复用已有完整k求值、整字符共轭、共同折叠/分导/重建及精确分区；
**没有改求解器、算术、公开API或载荷布局**。LD1与负点值LD2的seed_table均为Some，六个offset来源为None；
原29/45、W73、旧单CIR及高层路由不变。边界见[契约](<docs/physical-line-subduction.md>)。

[独立前置审计](<target/r60-contract-report.md>)及[原始核验器](<scripts/verify_physical_line_sources.py>)均确认
八条PIRdim2/CIRdim1/irtype3/kcount=pmkcount=1，E/C₂y完整Seitz与irtranslation为零，点矩阵I₂/εI₂。
完整字符为ε(R)exp(2πi(k₀+b e_y)·t)；实ε和2k₀只从配对等价条件中消去，不能从实际字符消去。
g/h切点与周期证明不变；每源36周期点代表/36区间，含右端点52次点出现。F1/G1两参数面与
GP1GQ1三参数体仍拒绝，不把八条标量线称为全部SG3。正式源证书有18,144 PIR、36,288 CIR/共轭
精确乘积、1,008复化、432端点矩阵及56范数模型；x/z轴、负点符号和合成irtranslation漏项控制保持。
前置审计独立穷尽46 owners/50原始固定CIR及各臂的3,584命中方程：48 CIR命中，无新增切点；
SG5 V1#89/L1#90不命中。记录39四分之一点的owner依次Z1Z2、E1E2、D1D2、C1C2，负点符号
交换种子/共轭归属及整数/半整数重复分支；不能复制正点来源的标签。

新增[3项公开回归](<tests/physical_line_subduction.rs>)，共14/0。独立x/z整数奇偶与点符号oracle：
1,280调用/24,800原始公式矩阵，49,792有理分类比较加MIN/MAX；另以[原始端点夹具](<tests/physical_line_boundaries.tsv>)
核对全部416次点的真实CIR/owner/component索引及288区间的三个内点，共1,280调用/24,880矩阵。
[正式八源采样](<target/logs/r60-accepted-v2/cohort-audit.json>)每个线程数4/8均为**92,160调用/1,785,600矩阵**，
每源11,520调用、720参数、144边界样本；八张完整16字段表4==8，原29与45逐字等于R59，无字段豁免。
11种cohort破坏控制及原两源各8种控制均拒绝。采样不冒称穷尽所有有理参数。

[最终独立实现复核](<target/r60-final-review.md>)实际链接新库SHA
c2b9428ffc01405848f1645677d150162403d7a17d16b27b078d2ecbf475ac32，给出有界PASS，无已确认缺陷。
独立1/48整数前向map、混合负平移、21,920精确查询（含MIN/MAX与2⁻⁹⁰/2⁻¹²⁰邻域）、3,840数值调用、
81,152完整原始2×2矩阵、3,480真实CIR/owner操作、2,640拒绝及576原始群律自检通过。原29/45源、
分区、逐点完整Debug与R59 **无任何归一化/字段排除**，并含旧73W及单CIR样本：6,011,961字节，
SHAb6d7362ed68cd25b99151be44eb66f4aeba85ae6efbbc723fa9ead7a5ee6f897。前置R59库仅作几何/目录证据，
没有冒充R60执行。两位审计全部作业收齐；最终复核不是全库保证或代跑完整电池。

最终v2冻结276输入、2父清单、14原driver及5份仅改输出路径的审计副本、6个相同产物、51参考。[完整电池](<target/logs/r60-accepted-v2/battery-audit.json>)
**1,052/0**（1,049+3），80壳、84/84池作业、16/16腿exit0；debug14/模块2、doc、严格debug/release
Clippy、Python/native源、exact-rank4、fmt/diff通过；官方单斜13帧/262行/105非零原点/0差异。
旧二维43,492/compound7,556全部14字段、三维38,380全部16字段4/8逐字等于R59；标量Γ151,068
仍等于R45。[Γ联合](<target/logs/r60-accepted-v2/gamma-domain-audit.json>)仍1,313源/16,721记录/240,496双η调用；
普通366,260及W73/1,006上下文/5,756行、三TSV行数/SHA保持。所有冻结项验收前后逐项通过，
仅随后更新三账本，其余273输入另验。全部后台作业收齐，无运行中工作，不作并发墙钟性能结论。

初稿Rust测试的tab字符未转义导致fmt拒绝，已在冻结前修正；read字符限额导致端点文件首次只返回394/417行，
完整性断言先拒绝，再分页读全生成416行夹具。JSON也分页读取。合并多个等待超过外层工具时限，后台验收
未被停止，恢复状态后逐个收齐exit0；收尾handoff工具程序一次括号语法错误无副作用，随后修正。
独立探针的初稿类型标注错误也已修正。以上不是数学红灯，没有放宽门禁或改变冻结driver来迁就结果。

首次完整验收后，暂存新增TSV才发现400行空尾字段触发git diff --cached --check；此前未暂存的新文件
不在普通git diff检查中。仅交换seed/conjugate两组owner与component列，让末列非空；测试仅作三处索引替换。
保留[原夹具](<target/r60-pre-format-boundaries.tsv>)与[原测试](<target/r60-pre-format-public-test.rs>)，
[原review清单](<target/r60-review-inputs.sha256>)不改，另建[仅两路径映射清单](<target/r60-review-preserved-inputs.sha256>)。
[最终独立格式等价复核](<target/r60-format-closure-review.md>)确认全部416行/13字段与原始表逐项相同、
832组种子/共轭tuple保持、Rust整个文件仅三个字符替换；未删断言或放宽门槛。旧Python的OrderedDict比较
因列顺序改变而拒绝，改为比较全部字段的dict映射后通过，不删除空组分。首位格式复核者在最终报告前失败，
不把其进度消息算完成；替代复核者独立重做并正式提交PASS。生产源、helper、脚本、契约及六产物字节保持。
**上述最终证据全部来自v2五腿完整重跑**，不是用首次成功替代；全部数字表亦逐字等于首次，最终暂存/工作区
diff检查均通过。原实现复核与后续格式等价复核分开记录，不谎称原review清单直接匹配换列后的文件。

原5,444缺口现有**8个**独立显式物理入口及分区，另**5,436**待接，不混入旧W73。
后续若获准恢复，候选是先核对[SG4原始螺旋线清点](<target/r61-sg4-inventory.json>)的矩阵、完整Seitz/irtranslation与字符周期，
不能直接套用P2整数平移/模1证明。已知该清点的PIR/CIR六对编号不同、螺旋的Seitz和irtranslation均含y=1/2；
尚未认证点矩阵或接入生产。其它线/面/体、磁非Γ（先SG1 Z1）、spinor、setting/OP、别名和交付继续按
[计划](<docs/completion-plan.md>)保留为未完成工作。**依用户最新指令，本批收尾提交后停止，不启动R61**；
持久目标将暂停，等待新指令，不把本批完成标成整个项目完成。未删除其它项目、push或部署。

### 显式非零偏置物理线 U1UA1（P4 / R59，2026-10-29；基线24b349a）

主agent亲自接入[SG3 PIR45 U1UA1](<src/irrep/subduction_physical_line.rs>)，k=(1/2,b,1/2)。
实际只有CIR45 U1，没有UA1行；两分量保留Seed45/Conjugate45。完整k₀+bv直接送入原有
LineArmSource.wave_vector，随后整字符共轭、共同折叠/求解/重建；未另写相位核或分导引擎。
两来源共享真实E/C₂y点值I₂/1、零Seitz/irtranslation；U的C₂y k−k=(−1,0,−1)为倒格矢，
所以只有一个空间种子臂，不能按未模倒格的affine像人为翻倍。U字符为(−1)^(t_x+t_z) exp(2πib t_y)。

**明确的访问器迁移**：seed_table()现在返回Option，LD1为Some、U1为None；外部旧调用必须处理None。
LittleCharacterTable没有offset，不能公开一个不完整U1表供旧零偏置接口误用。新的seed_label/offset/direction
分别给真实CIR与affine元数据，私有系数表不逃逸。源Debug新增offset，不声称完整旧Debug串不变。
既有物理入口签名、旧73W类型/数据、单CIR与高层路由不变；完整[契约](<docs/physical-line-subduction.md>)说明边界。

2k₀在母群倒格且所有母群平移为整数，因此offset只从两种比较条件消失，不从实际字符消失。
仍以2bg/2bh整性求精确碰撞/完整字符等价；16上下文共36周期点代表/36区间，含右端点为52次点出现。
不是一般affine分区、标签插值或gauge输运。U的具名目标不能复制LD：6个奇数横向原点情形
27/29/31/33/35/37改变C₂分支。U在记录38依次2A1/2E1/2A1/2E1/2A1；记录39依次
2A1#58、E1#66+E2#67、2A2#59、同一对、2A1#58，真实owner为E1E2而非Z1Z2。

新增[3项公开回归](<tests/physical_line_subduction.rs>)，共11/0：身份/None getter；160点/3,100原始矩阵
及逾100漏offset反例；全部52点的真实CIR与36开区间各3样本，共160调用/3,110矩阵；另6,224精确对照、
MIN/MAX与2⁻¹¹⁰邻域。原8测试保留。独立native oracle用横向整数奇偶，不读生产offset/table。
[正式U采样](<target/logs/r59-accepted/affine-audit.json>)4/8各11,520调用/223,200原始矩阵，整表逐字一致，
SHA3190fb3aad4180713f91f321c05e46656475e9895b236aacd9d11facf9f4e66a；144边界样本、10,800行pieces与LD不同，
8破坏控制拒绝。[旧LD采样](<target/logs/r59-accepted/physical-audit.json>)完整16字段逐字等于R58，
仍SHAaa8a84a96a5140f6a49baceadebe4af2a86607e23ed18636a7e40af2009cad57。采样不冒称穷尽无限参数。

[前置API/数学审计](<target/r59-contract-report.md>)穷尽46条具名目标命中方程，核对30原始CIR/398操作、
1,744精确参数上下文；没有新增切点。其R58库仅提供几何，不当作R59执行证据。
[最终独立实现复核](<target/r59-final-review.md>)使用固定新库SHA8b42f788fb3576967c974cb73fa899c7c93315af4393a4b07a71104851d6f0d7，
有界PASS：2,740精确查询、480数值调用、10,144原始2×2矩阵、435真实CIR/owner操作、155奇横向见证、
327拒绝控制；独立整数1/48前向映射覆盖6非零原点。旧73W、16单分区+128单CIR结果及16物理LD分区+128结果
完整Debug A/B相同，**仅去掉且核对一次新增零offset字段**，Option调用显式适配；输出SHA
28e615056fbc3f8ff4b34ce183fda66fce2f422d4ad19667c1e0abc965f8357c。不是全库保证或代跑全电池。

冻结275输入、2父清单、13driver、6产物、35参考。[完整电池](<target/logs/r59-accepted/battery-audit.json>)
**1,049/0**（1,046+3），80壳、84/84池作业、16/16腿exit0。debug公开11/模块2、doc2、严格debug/release
Clippy、Python/native源、exact-rank4、fmt/diff通过；官方单斜仍13帧/262行/105非零原点/0差异。
旧二维43,492/compound7,556/三维38,380全部字段4/8逐字等于R58；标量Γ151,068仍等于R45。
[Γ联合](<target/logs/r59-accepted/gamma-domain-audit.json>)仍1,313源/16,721记录/240,496双η调用；普通366,260及
W73/1,006上下文/5,756行和三TSV计数/SHA保持。全部后台任务和两位独立审计已收齐，无运行中工作。

所有冻结项验收后逐项通过。随后按复核建议，仅在契约的CIR70/71例子前明确写LD1LE1，保留
[原契约字节](<target/r59-reviewed-contract.md>)与[精确单处替换收尾说明](<target/r59-review-closure.md>)，
没有改实现/测试/二进制；原review清单保留，另有映射到原文的preserved清单。加三账本后，271其它输入另验。
初稿两个Rat借用拼写编译错误、formatter导致FS_STALE_VERSION均已读取/修正；正式运行前把审计regex
约束为独立ml字段，避免匹配row_ml，保留修正前driver清单再冻结。父向子UUID发消息失败未冒称送达；
自动报告正常收齐。不把工具/编译问题算数学红灯，没有放宽门禁，不作并发墙钟性能结论。

原5,444未注册连续族已有**2个**独立显式物理入口及各自精确分区，另5,442仍待接，不混入旧W73。
下一步先按原始档案清点同类SG3标量线能否成组复用现有证书，再推进其它线/面/体；磁非Γ仍先SG1 Z1。
一般复源、spinor、setting/OP、别名和交付继续按[计划](<docs/completion-plan.md>)推进；整体项目未完成。
目标active/armed、revision12/round26，历史R50暂停不适用。未删除其它项目、push或部署。

### 物理共轭线的精确参数分区（P4 / R58，2026-10-29；基线ab393e7）

主agent亲自实现并完成冻结验收。[新分区入口](<src/irrep/subduction_physical_line.rs>)
partition_physical_line_with_embedding仍只接受不可变SG3 PIR29 LD1LE1及固定记录/embedding。
保留源与几何身份，返回精确点单元、开区间、母群/子群动量碰撞步长和完整字符等价步长。
[旧分区模块](<src/irrep/subduction_line_domain.rs>)仅把两个原有算术helper改为pub(super)，函数体不变；
原73W、旧单CIR分区、逐点分导及高层路由不变，无新框架或依赖。

令g为L_H基矢y分量的GCD，h为g与所有代表y平移的GCD。P2每个旋转保持y，
所以y:H→Z为同态；由对偶格与Bézout，子群碰撞当且仅当2bg为整数，完整标量字符相同
另要求2bh为整数。实现复用原lattice-coordinate精确步长，以三坐标整性条件逐代表求交，
不另写GCD/同余求解器，不用采样猜切点。母群碰撞仍2b整数，little co-group始终C₂。

记录24–37切点为0、1/2、1；38/39另有1/4、3/4。
周期半开域[0,1)有**36个点代表及36个开区间**；每个记录把右端点1另列时，共52个点出现。
开区间均为两个不同单点星、各一个复标量。38的四分之一参数点是一条标量两份；39为两条不同的±i screw标量，
且39在b=1/2为**2GM2/CIR55**而非2GM1。SG5心格记录30–35没有四分之一参数切点。
动量周期1/g与完整限制字符周期1/h不可混淆：38皆1/2，39分别1/2和1；碰撞步长只是周期的一半。
此处给几何/复标量等价类，不插值存储标签、连续catalogue索引或gauge。边界见[契约](<docs/physical-line-subduction.md>)。

新增[4项公开回归](<tests/physical_line_subduction.rs>)，本文件现8/0：逐个核对52点的真实CIR、
每个开区间的3个内点，新增160调用/3,110原始矩阵重建；另6,224个有理整除对照、负/极大参数、
距切点2⁻⁹⁰、旧单CIR缺少跨分量切点及错误上下文控制。分类先精确模1，不乘大参数或用浮点吸附；
不改变旧逐点求值的Arithmetic边界。[4/8采样审计](<target/logs/r58-accepted/physical-audit.json>)
各11,520调用/223,200原始矩阵重建，新增5个分区字段逐行符合独立Fraction断言；新16列整表逐字一致，
SHA aa8a84a96a5140f6a49baceadebe4af2a86607e23ed18636a7e40af2009cad57。
前11字段逐字等于R57，8类破坏控制拒绝。这是采样验证，精确完备性来自同余证明，不冒称遍历无限参数。

[前置数学审计](<target/r58-math-report.md>)独立证明上述g/h并核对46条具名目标的精确命中方程；
其240次执行链接旧R57，不当作新实现证据。[最终独立复核](<target/r58-final-review.md>)使用固定新库
SHA75817bf74e270b59e757f4a307392b500fef433604186ac8be4c78450bc52c43，未发现范围内已确认缺陷。
独立GCD与整数1/48前向affine oracle完成2,740精确查询（含MIN/MAX与2⁻¹²⁰邻域）、116数值调用、
1,545原始矩阵及181拒绝控制；16旧分区+32旧逐点完整Debug载荷A/B逐字相同，
SHA41bc13d5d739daf3c30693d62430ae14efece969103166195f988b39e95cd358。不是全库保证或代跑全电池。

冻结275输入、2父workspace清单、12driver、6产物、27参考；[完整电池](<target/logs/r58-accepted/battery-audit.json>)
**1,046/0**（1,042+4），80壳、84/84池作业、16/16腿exit0。debug公开8/模块2、严格debug/release Clippy、
doc（含两physical示例）、Python/native源oracle、exact-rank4、fmt/diff通过；单斜仍13帧/262行/105非零原点/0差异。
[旧二维](<target/logs/r58-accepted/matrix-audit.json>)43,492/7,556全部14字段、[旧三维](<target/logs/r58-accepted/target-audit.json>)
38,380全部16字段4/8逐字等于R57；[标量Γ](<target/logs/r58-accepted/gamma-audit.json>)151,068仍等于R45。
[联合身份](<target/logs/r58-accepted/gamma-domain-audit.json>)1,313源/16,721记录/240,496双η调用保持；
普通366,260与W73/1,006上下文/5,756行、三TSV计数/SHA保持。所有冻结输入/产物前后不变；
仅验收后更新账本/计划/清点，其余272另核对。全部后台任务及两位只读复核均已收齐，未删除其它项目、push或部署。

初稿两次helper签名误用、文档转义产生的临时NUL、审计脚本换行转义均已在正式验收前修正；
文档因read/edit拒绝binary而作已知字节修复，后重新正常读取。审计器保留修复前driver清单并重新冻结。
复核探针原先误断言旧parent-domain候选表为空；zero/order2/added0哨兵并非增强，核对旧实现后修正探针；不是生产数学红灯。
未降低门槛，并发墙钟不作性能结论。

**下一步仍属P4**：接PIR45 U1UA1的显式k₀=(1/2,0,1/2)，不把offset塞进方向或冒充零偏置CIR表。
原5,444未注册连续族仍仅1个新增显式物理入口，现有独立几何/字符分区；余5,443仍待接，不混入73W分母。
面/体、一般复源、磁非Γ（先SG1 Z1）、spinor、setting/OP、别名及交付继续按[计划](<docs/completion-plan.md>)推进。
目标active/armed、revision12/round25，历史R50暂停不适用，项目整体未完成。

### 零偏置物理共轭线的逐点分导（P4首批 / R57，2026-10-29；基线78634e6）

主agent亲自实现并完成冻结验收。[新入口](<src/irrep/subduction_physical_line.rs>)只注册
SG3 PIR#29 LD1LE1，k=(0,b,0)，接受明确有理b、固定isotropy记录及其embedding。
物理源与定义限制几何的记录各自保留身份，不伪称该连续族拥有这条凝聚记录。
实际只有一个存储CIR#29 LD1；第二分量是同一源的派生共轭，以既有Seed/Conjugate标记区分，
不伪造LE1行或第二个源编号。原73条W表、查询、上下文发现、高层路由与旧结果保持不变。

[精确档案核验](<scripts/verify_physical_line_sources.py>)钉住P格、dim/type/count、beta槽、
k₀/方向、完整原始Seitz及irtranslation：两操作E/C₂y，所有平移与irtranslation为零；
PIR点矩阵I₂，CIR点值1。参考算法先验t−τ为格矢，再用t−τ+irtranslation。
原始实矩阵为[[cos,+sin],[-sin,cos]]，不是常用相反正弦约定；复化后为D⊕conj(D)，
字符2cosθ而非2D。源公式对整个P2成立；有限精确门禁另外检查4,536次PIR、9,072次CIR/共轭
乘积，252次各类复化/字符和/负参数对照、108端点矩阵、14范数模型及非格拒绝。
错误加倍、漏irtranslation、offset符号均有控制；#45数据见证不是其生产支持。

两个组件保留全部flat arm身份，进入**一次共同折叠/块求解/重建**，不拼接两个完整旧报告。
当2b为整数，母群±k重合但保留两份；little co-group始终C₂，不称小群增强。
端点给2GM1或2Z1。Z2记录39→SG4在b=1/4已发生子群折叠，却须保留CIR70/Z1与71/Z2各一份：
screw特征值±i，总迹0；错误倍增单个+b表会给2i。共同[字符核](<src/irrep/subduction_star_decompose.rs>)
只新增私有适配器并抽出显式操作列表，旧调用仍传原代表列表。新调用另验每个代表的L_H基矢
0/1/2混合平移，保留验证列表/两侧字符；平方可区分i+(-i)与1+(-1)的一阶矩假相同。
此核验限当前两条标量平移字符：一阶/平方确定各轴特征值对，混合项固定跨轴配对；
不宣称任意维数的通用有限矩证书。结果是普通字符分导，不是生产矩阵intertwiner API。

新增2项模块与[4项公开回归](<tests/physical_line_subduction.rs>)；后者160参数网格调用加4夹具，
3,180次独立原始2×2重建。另[冻结采样](<target/logs/r57-accepted/physical-audit.json>)覆盖16个固定
SG3记录、720个参数（分母≤24、负值与10⁹平移等），**4/8线程各11,520调用、223,200矩阵重建**，
整表逐字相同SHA d659899649f1fa5513cf6b31f527bea69f88ff9ca32acb49a5f24e1a086d22fe；6审计破坏控制拒绝。
包含SG4 screw、SG5心格及非零原点，使用生产验证立方体外的负/混合平移，逐copy匹配完整原始
复特征线并重建实矩阵。这是有界采样，不是整个参数族的精确分区。边界见[契约](<docs/physical-line-subduction.md>)。

冻结275输入、2父workspace清单、12driver、6测量/库产物与23参考。
[完整电池](<target/logs/r57-accepted/battery-audit.json>)**1,042/0**（1,036+6）、80测试壳、84/84池作业、
16/16腿exit0；debug模块2/0、公开4/0、严格debug/release Clippy、doc（含新示例）、Python、
四项exact-rank、fmt/diff通过；单斜仍13帧/262记录/105非零原点/0差异。
[旧二维](<target/logs/r57-accepted/matrix-audit.json>)43,492/7,556全部14字段、[旧三维](<target/logs/r57-accepted/target-audit.json>)
38,380全部16字段4/8均逐字等于R56；旧七/十三项破坏控制保持。
[标量Γ](<target/logs/r57-accepted/gamma-audit.json>)151,068仍逐字等于R45；
[身份联合](<target/logs/r57-accepted/gamma-domain-audit.json>)仍1,313源/240,496双η调用。
普通366,260与W73/1,006上下文/5,756行及三TSV计数/SHA全部保持。
所有冻结项验收前后逐项不变；随后只更新账本、计划与清点状态，其余272输入另核对。

[独立最终实现复核](<target/r57-final-review.md>)未发现范围内已确认缺陷；使用固定
[2509bdfe发布库](<target/r57-reviewed-libcryspglib.rlib>)，独立整数1/48前向映射及{-5,0,4}平移，
完成320模型、23,220原始矩阵重建、42,903目标乘法及37显式拒绝控制，含近端点和±(2⁹⁰+1)/8。
另旧73表与有界旧入口A/B逐字相同，全部输入哈希前后保持；不冒称该复核重跑整套电池。
初稿测试API拼写、review探针借用编译问题均已修正；多作业合并等待曾触发外层工具时限，
没有中断后台验收，最终全部逐个收齐exit0。不把这些工具问题算数学红灯，未降低门槛。
并发墙钟不作性能结论。未删除其它项目，没有push或部署。

**下一步仍属P4**：先补此物理配对的精确参数分区（旧单CIR分区不含跨组件碰撞），再接
#45 U1UA1的显式非零k₀；磁非Γ仍先SG1 Z1。原5,444未注册连续族中仅此1个获得独立逐点入口，
另5,443仍待接入；不把新入口混入73W分母或已分区计数。面/体、一般复源、spinor、setting/OP、
别名和交付继续按[计划](<docs/completion-plan.md>)推进。目标active/armed、revision12/round24；
历史R50暂停不适用，项目整体未完成。

### 三维混合目标分导与有限Γ源域闭合（P3b / R56，2026-10-29；基线 dc536db）

主agent亲自实现并完成冻结验收。[独立入口](<src/irrep/magnetic_matrix_subduction/three_dimensional_targets.rs>)
subduce_three_dimensional_gamma 借用R55认证模型，在一次收集中组合A₁/A₂/A₃、实scalar-H B₂、
实/共轭scalar-H C₂和纯幺正共轭packet。不是拼接旧完整二维报告，也不自动改旧高层路由。
源模型的source-only scope、旧二维源/四系数算子/返回载荷及门槛保持；原本d维的实目标算子
与复scalar算子经一个枚举复用，无新依赖、SVD或泛化矩阵框架。边界见[§16](<docs/magnetic-matrix-gamma-subduction.md#L493>)。

[共享修改](<src/irrep/magnetic_matrix_subduction.rs>)只抽出维数参数、源迹回调和群上下文，旧调用仍传2。
完整R27原始M列/索引/类来源、未决数据门槛、H data-Hall/存储整表认证和目标全群律保留；
新门槛按源3检查。A/C/pair/B的H范数分别1/2/2/4，字符重叠只排除零，不作生产重数。
正重叠的数据/范围/Hom错误均拒绝；保留全部真实H身份及matrix/standalone/CIR storage。
标量重复copy作残余投影后归一化，防非正交RREF基被丢弃；每份再独立重验复半线性方程。
B的四维实Hom只取一个二维copy；unitary packet不假设复不可约，从真实Hom实分量避开
I+iJ的秩一陷阱。二维/三维块在源3中至多一份；最终全部列共同证明Gram/投影I₃及每个
磁类的复基1/i、混合向量完整重建。仅适用于已认证的实非spinor非compound三维Γ源。

新增5项模块与[3项公开回归](<tests/magnetic_three_dimensional_targets.rs>)。175次公开模型/分导覆盖：
八种形状加实C/复A的双η/双标签40次、全部87个完整母群目标（含20非零源原点），以及48次
非零源原点/anti/非平凡嵌入。独立核对具名H存储、原始M索引、全部目标乘法、每份Hom、
全Gram/投影和复重建。合成控制含非正交重复scalar、秩一packet、四元数实核、错误平方、
重复/缺失copy、保持Gram却破坏anti的相位、正重叠缺失/非有限/错误H数据；不冒称官方缺陷。

[全域目标审计](<target/logs/r56-accepted/target-audit.json>)沿固定R47几何，87源、6,378记录、
19,190对×两η=**38,380次实际完整混合分导**，输入/目标错误0。八种形状及全部H身份逐行
等于先前预测：A₃ 2,738；三个不同A₁ 10,112；A₁+另一A₁两份9,852；单A₁三份5,982；
A₁+A₂ 7,204；A₁+B₂ 20；A₁+C₂ 2,206；A₁+unitary pair266（此处均为双η调用数）。
4/8线程及探索整表逐字相同，SHA6b7d6333736a1a794a562c1a44e1d471167f3660adb6ad6a5fcc63fa640dc0c1。
13种审计破坏控制拒绝；每行原12个R55源认证字段保持，其旧SHA仍c1dd86681a649548fe99f7bc7dd65f7230f1ff1c6982ce3f2752d5be4ea3ff2e。
完整来源/半线性群律/Hom由运行时及独立oracle检查，不以预测或64位Debug指纹代替矩阵证明；
指纹也不是完整矩阵字节或加密等同性证明。

[联合身份审计](<target/logs/r56-accepted/gamma-domain-audit.json>)与P1清单逐键相等：**1,313源**
=980实一维+177实二维+69二维compound+87实三维；16,721记录、120,248记录源对、
**240,496双η调用**均有完整路线。每个身份只计一次，不重复相加旧A/scalar等重叠接口。
这只是当前固定R47记录/几何域及四条显式来源路线闭合，不是spinor、非Γ、一般复源或全项目完成。
[旧矩阵审计](<target/logs/r56-accepted/matrix-audit.json>)43,492/7,556的**全部14字段**逐字等于R55，
旧B40、其它家族和七个破坏控制保持。[实一维Γ](<target/logs/r56-accepted/gamma-audit.json>)151,068
仍4/8逐字等于R45，全部错误/未决0；普通全域及73条已注册线的旧计数/SHA不变。

冻结271输入、2父workspace清单、9主driver、另一个联合审计脚本、4测量产物与16参考文件。
[完整电池](<target/logs/r56-accepted/battery-audit.json>)**1,036/0**（1,028+8），79测试壳、83/83池作业、
16/16腿exit0；debug模块48/0、新公开3/0、R55公开源4/0。严格debug/release Clippy、doc/Python、
exact-rank四控制、fmt/diff通过；单斜仍13帧/262记录/105非零原点/0差异。全部冻结项验收
前后逐项不变；仅随后更新账本与计划，其余269输入另核对。并发墙钟不作性能结论。

[独立只读复核](<target/r56-review.md>)覆盖六文件及直接证明链，未发现已确认缺陷。单独链接
[固定9ea004c5发布库](<target/r56-reviewed-libcryspglib.rlib>)，独立构造Reynolds实Hom投影：
22模型、146类、46投影的自伴/幂等/迹，584次稠密复source/target gauge系数重建，138次
错误anti-adjoint阴性控制、22次旧二维拒绝，均通过。源哈希前后相同；不冒称重跑全域/电池。
初稿编译的参数次序/闭包生命周期/测试helper及一项等价迭代lint在冻结前修正；一次前台测试
因外层时限中断，随后受管重跑通过。复核首次rlib命名不合rustc要求，用指向原字节的别名
修复。工具/编译问题不算数学反例，没有降低门槛；全部最终验收后台任务已收齐exit0。

**下一步P4尚未实施**：先认证SG3 PIR#29 LD1LE1的实际CIR、物理配对与irtranslation，再接
零偏置线；随后#45 U1UA1非零k₀，磁非Γ先SG1 Z1。5,444未注册连续族、其它一般复源、
spinor、setting/OP、别名与交付仍按[计划](<docs/completion-plan.md>)推进。不将本有限Γ闭合
冒称一般分导或项目完成。目标active/armed、revision12/round23；历史R50暂停不适用。
未删除其它项目，没有push或部署。

### 独立实三维 Γ 源认证（P2b / R55，2026-10-29；基线 f4ff526）

本批由主agent亲自实现并完成冻结验收，范围明确收敛为**源认证，不是三维目标分导**。
新增[独立入口与模型](<src/irrep/magnetic_matrix_subduction/three_dimensional_sources.rs>)
verify_three_dimensional_gamma_input，只接实、非spinor、非compound、恰三维Γ源；
复用未认证请求类型，但返回独立的三维模型、九系数算子及错误包装。旧二维类型、四系数算子、
旧目标门槛与高层路由不变，没有自动fallback、新依赖或通用矩阵框架。

[共享层](<src/irrep/magnetic_matrix_subduction.rs>)仅抽出原身份/记录几何准备，保留原顺序，
将私有存储认证的上界从2增至3；DimensionOutOfScope说明文字相应改为1/2/3。
全存储行的形状、有限性、正交、单位、raw/typed迹、全有序乘法及实commutant=1仍先证明，
再复用完整data-Hall、双向心格、全旋转覆盖和整表共同原点见证；不按磁子群的部分操作放宽。
每个原始M绑定均核对同类源行矩阵相同，η仅乘anti系数，最后验完整有色群律。
源原点和嵌入shift分别保留；Γ矩阵不随坐标原点改写。旧验证/算术原因及Error::source保留，
新源群律错误用独立三维载荷，不将算术未决伪装成缺少乘积类。范围见[§15](<docs/magnetic-matrix-gamma-subduction.md>)。

新增2项模块、[4项公开回归](<tests/magnetic_three_dimensional_sources.rs>)；原P1同迹换行负例
继续拒绝，内部三维认证转正但旧公开二维拒绝仍在。逐个核验全部87源及20个非零原点/BC对照；
SG220 GM4/GM5→N1记录17/UNI701有双η/双标签8次A₁+B₂手工Gram/投影/复重建，
另六个母群48次覆盖非零源原点、anti及非平凡嵌入。手工oracle不是生产目标求解器或额外H身份认证。
维数、spinor、compound、非Γ、身份、缺η、错误平方、群律成立但错误存储帧、溢出与不闭合
各有控制。数据表示证明不外推原始档案basis/gauge、所有raw-LaTeX别名或一般setting。

[完整源认证审计](<target/logs/r55-accepted/source-audit.json>)沿固定R47几何覆盖**87源、6,378记录、
19,190对×两η=38,380次**，输入错误0；逐原始M核对真实PIR行及复作用/全部有序乘积。
4/8线程整表及探索结果逐字相同，SHA
c1dd86681a649548fe99f7bc7dd65f7230f1ff1c6982ce3f2752d5be4ea3ff2e；九种审计破坏控制均拒绝。
64位Debug指纹不冒充完整矩阵字节或加密等同性证明。上述38,380是**源认证**，不计目标分导成功。
前置[字符清点](<target/r55-three-dimensional-predictions.tsv>)得到八种组合，含10对A₁+B₂、
1,103对A₁+C₂、133对A₁+纯幺正pair；这是预测，不是完整R27目标来源/Hom或重数证明。

[旧矩阵审计](<target/logs/r55-accepted/matrix-audit.json>)：43,492普通二维与7,556 compound调用，
所有**14字段**在4/8线程下逐字等于R54，40个B及其它家族计数均不变；七种旧审计破坏控制通过。
[实一维Γ](<target/logs/r55-accepted/gamma-audit.json>)仍16,721记录/151,068成功，错误/未决0，
4/8逐字等于R45，SHA655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd。
冻结**269输入、2父workspace清单、8driver、4测量产物及11参考文件**；[完整电池](<target/logs/r55-accepted/battery-audit.json>)
**1,028/0**（1,022+6），78测试壳、82/82池作业、16/16腿exit0；普通三TSV行数/SHA/4==8不变。
冻结debug模块43/0、公开4/0，严格debug/release Clippy、doc/Python、四项exact-rank控制、fmt/diff通过；
单斜仍13帧/262记录/105非零原点/0差异。全部冻结输入及产物在验收前后逐项不变；仅随后
更新本账本与计划，其余267输入另核对。并发墙钟不作性能结论。

[独立实现复核](<target/r55-source-review.md>)在四文件及直接证明链内未发现已确认正确性缺陷；
另以独立1/48-cell整数法实跑8模型、576原始行绑定、7,616有序复向量乘积、旧拒绝与算术原因。
复核链接的a2dad3ea探索发布库[单独保留](<target/r55-reviewed-libcryspglib.rlib>)；不冒称重跑全电池。
复核重读确认chunks_exact→as_chunks仅是等价lint拼写；随后只完善源/请求/审计说明，再冻结构建。
前置数学探针由主agent恢复、重新编译实跑；不称作一个已完成的独立数学复核。
父→子消息路由不可用、初次严格lint两项及多任务等待外层超时均如实保留，不算数学反例；
没有降低任何门槛，后台任务均最终收齐exit0。

**下一步P3b尚未实施**：收集适用A₁/A₂/A₃、B₂、C₂/纯幺正pair，统一证明三维全源Hom、
Gram/投影和复重建；不能拼接旧完整二维报告。重复scalar copy须处理非正交核基，B实核维4
不当重数4，unitary pair不假设复不可约。其它复源、连续参数、非Γ/full-star、spinor、setting/OP
及交付仍按[计划](<docs/completion-plan.md>)推进。项目整体未完成；目标active/armed、revision11/round22。
历史R50暂停已被后续明确继续请求解除；未删除其它项目、push或部署。

### 实标量 H 的显式二维 Type-B（P3a / R54，2026-10-28；基线 0419b7b）

P3a已完成冻结验收，由主agent亲自实现。[低层窄B入口](<src/irrep/magnetic_matrix_subduction/type_b_targets.rs>)
subduce_matrix_gamma_type_b 复用已认证二维模型；[高层](<src/irrep/magnetic_subduction_api.rs>)
subduce_type_b 仍用旧noncompound源认证，subduce_compound_type_b 才显式接compound。
旧四入口和新普通B入口对compound源仍拒绝；旧A/受限C/scalar/pair不自动fallback到B。
新增报告保留一个真实H来源及storage，父源的两个CIR仍分别保留，不伪造第二条H记录。
旧公开结果枚举/错误变体、其它来源与适用域不变，无新依赖、矩阵框架或setting搜索。

B|H=χ⊕χ的范数是4；共享排除门槛先检查唯一非零H来源与加倍维数，再验证完整summary字符、
身份、范数及整数重叠，只有零重叠可跳过。正重叠复用完整H行认证/data-Hall绑定；逐列确认2χ
后才排除非实H。实±1 H复用原实二维化/陪集表，令T(h)=χ(h)I、T(a₀h)=χ(h)J K，
J=[[0,−1],[1,0]]，并明确检查J²=−I；不是用iI K（平方+I），也不因全群律成立就误收两个A。
仅新B路径规范实值的±0虚部，旧pair算法只重命名共享函数。全部平方/扭曲/陪集群律、Arithmetic、
复Hom、copy归一化、全源Gram/投影及逐操作复重建保留。Hom实核维4只产生一个完整二维copy，
不是重数4。边界与来源说明见[§14](<docs/magnetic-matrix-gamma-subduction.md#L419>)。

新增4项模块与[4项公开回归](<tests/magnetic_type_b_targets.rs>)。20个目标/14 UNI、双η/CDML与
规范化BC的80次标准几何调用，覆盖SG85/86/88六个源的非零原点；另四种反射map+半格嵌入shift
配置确实改变anti源矩阵的符号，仍逐原始M索引核对真实H、χJ K、全有序群律与复向量重建。
模块覆盖全部128个商群anti代表，及正平方假B、局部符号只保留平方却破坏陪集律、D8中H群律/
负平方成立但扭曲失败、真实非实CIR的范围排除、缺失/非有限/身份/范数错误与算术溢出。
D8是合成代数控制，不冒称表格来源；运行时表示证明也不外推原始档案basis/gauge或raw-LaTeX别名。

[全域冻结审计](<target/logs/r54-accepted/matrix-audit.json>)：69源、2,000记录、3,778对×两η
=**7,556全部完整分导**，其中A5,050、pair2,466（1,896磁C+570纯幺正packet）、新增B**40**。
新增恰为R53原40缺口/20对/14 UNI/20非spinor B目标，不与任何旧完整路线重叠；不拼接部分结果。
旧177源/43,492调用新增B为0，全部原12字段逐字等于R53/R50；compound原12字段逐字等于R53。
新的14字段TSV在4/8线程间及与探索结果逐字相同；compound SHA
30f1057705aabf0a9877ff31a182886bf92a8a97e10a5d529dc2bf89dbf61e9c。
七种审计破坏控制均拒绝；64位Debug负载指纹不冒称完整矩阵字节或加密等同性证明。

冻结267输入、2父workspace清单、6driver；[完整电池](<target/logs/r54-accepted/battery-audit.json>)
**1,022/0**（1,014+8），77测试壳、81/81池作业、16/16腿exit0。普通三TSV原行数/SHA/4==8
不变；冻结debug模块41/0、公开4/0，严格debug/release Clippy、doc/Python/oracle、fmt/diff通过。
精确秩四控制通过，单斜仍13帧/262记录/105非零原点/0差异；[实一维Γ](<target/logs/r54-accepted/gamma-audit.json>)
仍16,721 fixed/151,068成功、全部错误/未决0，4/8逐字等于R45，SHA655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd。
267输入在全部验收前后相同，driver/三个测量产物/六份参考数据最终校验通过；仅随后更新本账本
与计划，其余265输入再核对。并发墙钟不作性能结论。

[最后独立实现复核](<target/r54-final-review.md>)在六文件及直接调用链内未发现已确认正确性缺陷；
另链接本轮44dd01a8发布库执行四元数基/混合gauge、200次复重建与旧来源拒绝控制，全部通过。
复核没有重跑整套电池或审计全域TSV，不能代替本方验收。[前置数学](<target/r54-math-report.md>)/
[夹具](<target/r54-fixtures-report.md>)审计使用的是旧R53库，不冒称新实现执行证据。
初稿测试的核长度、整数/借用/错误类型与检查职责错配、Clone-on-Copy lint、审计旧文件名和
复核探针panic策略均在冻结前修正；没有把编译错误当数学红灯，也未降低全群律或数据门槛。

**下一步P2b/R55尚未实施**：87个实三维Γ源、19,190对/38,380双η候选先清点完整目标组合，
再最小扩展源/目标与Hom；不能假定一个单一家族路线总能覆盖三维源，更不能把字符内积当重数证明。
三维、一般复源、连续参数、磁非Γ/full-star、spinor、一般setting/OP及公开交付继续按
[计划](<docs/completion-plan.md>)推进。项目整体未完成；目标仍active/armed、revision8/round19。
历史暂停文字不再是当前状态；没有删除其它项目、push或部署。

### 显式二维 compound Γ 源（P2a / R53，2026-10-28；基线 b42dacd）

P2a已完成冻结验收，由主agent亲自实现。新增[窄源认证](<src/irrep/magnetic_matrix_subduction/compound_sources.rs>)
verify_compound_matrix_gamma_input，及[高层](<src/irrep/magnetic_subduction_api.rs>)两个显式伴随入口
subduce_compound_scalar_targets / subduce_compound_conjugate_pair；没有自动fallback或B目标实现。
旧源认证和四个旧高层入口仍SourceIsCompound；已认证模型复用原A/受限C/scalar/pair目标引擎。
实A消费者不再把可信模型重新送回旧源拒绝器；源/目标scope按模型的显式来源分支，旧字符串不变。

物理表独立验形状、有限性、正交、单位、raw/typed迹和完整群律；窄compound包装另要求实
commutant=2，两条不同的权威非实共轭scalar CIR，分别复用抽出的旧scalar-H完整行认证。
逐条比较全部Seitz旋转与平移顺序，不仅总迹；普通源及实H矩阵的commutant=1门槛不变。
后续完整data-Hall/双向心格/共同原点、有色群律、Hom、等距/投影和复重建链全部复用。
模型source_components保留两条CIR行及component/label/irnumber；行坐标仍在原点平移前的源帧。
owner保留真实合并BC，组件不借用它。只用私有Box承载新增来源，不改公开结果枚举的变体和载荷类型。
新增SourceNotCompound、CompoundSourceInvalid需下游穷尽match处理；Arithmetic仍原样保留。
范围与坐标/来源限制见[§13](<docs/magnetic-matrix-gamma-subduction.md>)，不夸大原始矩阵basis/gauge证明。

两个前置只读审计提供[API调用链](<target/r53-api-review.md>)和[CIR证明](<target/r53-cir-report.md>)，
不是本轮最终diff的独立复核。后者独立实跑69源/138 CIR/2,516值/115,144有序标量乘积，21含心源。
新增模块三项、[公开四项](<tests/magnetic_compound_sources.rs>)：全69源、只改局部相位而总复迹不变
却两CIR群律各自失败、非有限/非单位模/缺行/off-grid/算术溢出；全10个非零源原点的双η、
CDML/规范化BC、scalar与unitary-pair共80次高层调用，独立Gram/全投影/所有群乘法/复基与混合向量
重建，另有SG75磁C、UNI663 B缺口和旧四入口/域外拒绝。全局共轭仍是表示的正控制强调具名身份
不能由总迹或群律反推；规范化BC证据不外推所有raw-LaTeX别名，解析差异列入P7实测。

[新域冻结审计](<target/logs/r53-accepted/compound-audit.json>)：69源、**2,000条记录**、3,778对×双η
=**7,556候选**，全部输入认证。scalar-A **5,050**（同样可由原实A目标引擎完成）；pair **2,466**
=1,896磁C+570纯幺正packet。联合**7,516成功**，不重复相加A路线，也不把unitary packet说成C。
4/8线程整表逐字相同且等于探索，SHA914c279286691721faff9aa57ed9faee90ffc30c809494212e69057e05ea41d2。
另**40次/20源记录对**仍为B目标算法缺口，不计成功。冻结driver独立核对每个raw-M幺正字符
等于真实H行的2χ，所有anti代表平方作用为−I；[身份join](<target/logs/r53-accepted/b-gap-provenance.json>)
恰好覆盖R52的全部20个非spinor B目标、14个UNI。SG75 GM3GM4→GM2 row0/UNI663现可认证源，
但尚未提供B目标算子。没有借成功掩盖数据错误，也没有更换固定R47几何来凑覆盖。

冻结**265输入+2个父workspace清单+10driver**；[全电池](<target/logs/r53-accepted/battery-audit.json>)
**1,014/0**（1,007+7），76壳、80/80池作业、16/16腿exit0。普通三TSV旧行数/SHA/4==8不变。
冻结debug矩阵模块37/0、新公开4/0；严格debug/release Clippy、doc/Python/oracle、fmt/diff通过，
精确秩四项控制通过；单斜仍13帧/262记录/105非零原点/0差异。
[旧矩阵](<target/logs/r53-accepted/matrix-audit.json>)43,492 TSV逐字等于R50；[旧Γ](<target/logs/r53-accepted/gamma-audit.json>)
16,721 fixed/151,068成功，4/8逐字等于R45，错误/未决0。全部输入、driver和4个测量产物验收后
哈希不变；仅随后更新账本与计划，其余263输入另核对。并发墙钟不作性能结论。

初稿公开测试的API/生命周期拼写、enum体积lint、探针误选旧rustc依赖和文档末尾空行均已在
冻结前修正，不是数学红灯。首次Γ命令遗漏--gate，被独立审计拒绝；保留无gate日志，随后用
**同一冻结二进制**重跑双线程数--gate并审计通过，没有降低门槛或用早期结果替代最终验收。

**下一步P3a/R54尚未实施**：复用H标量、目标群律和二维Hom，显式构造实±1 H行的窄B目标
T(h)=χ(h)I、T(a₀h)=χ(h)J K、J²=−I；H范数4，不能把Hom实核维当重数。先固定这40次见证，
其它源/家族仍分别保留边界。87三维、一般复源、非Γ/full-star、spinor及setting/OP等继续按
[计划](<docs/completion-plan.md>)推进，项目整体未完成。运行时已active/armed（revision8、round18），
历史R50/R52暂停文字不再是当前状态；未绕过权限、新建或擅自改目标。未删除其它项目、未push/部署。

### 完整域清点与下一最小源/目标见证（P1 / R52，2026-10-27；基线 0929424）

用户再次明确“继续”。P1完成，[报告](<docs/representation-coverage-inventory.md>)记录全部分区、
来源/算法缺口及可重复命令，[计划](<docs/completion-plan.md>)已据实细化P2a→P3a与P4两条支路。
两个独立只读审计分别清点磁Γ目标、普通参数/spinor；主实现者亲自审阅、保存清点器、交叉验证，
并编写[仅测试编译的源审计与见证](<src/irrep/magnetic_matrix_subduction/source_inventory.rs>)。
**生产逻辑、数据和适用域没有改变**；不是一次B/compound实现，也不是全项目完成。

[公共目录](<target/logs/r52-accepted/irrep-inventory.tsv>)8,388=4,105 ordinary+672 compound+3,611 spinor，
全部typed视图可取；4,777非spinor ScalarStar构造成功，不等于新分导成功。
[Γ源表](<target/logs/r52-accepted/source-inventory.tsv>)逐个核验1,313非spinor源的raw矩阵、
typed迹、完整群律、commutant及完整data-Hall/心格/共同原点；与公共目录按身份逐行join一致。
980实一维(152非零原点)、177实二维(28)、87实三维(20)、69二维compound(10)；后者均为
两条不同且共轭复一维CIR，实commutant维数2，不是复不可约二维。其余实commutant1。
三维/compound候选记录源对19,190/3,778，双η候选38,380/7,556，尚未作为生产成功计数。
三维SG195 GM4数据通过而公开拒绝；同迹矩阵换行的畸形表仍由群律拒绝。

[全部UNI目录](<target/logs/r52-accepted/magnetic-4-counts.json>)1,651组、Γ12,627个摘要，
其它固定k40,166；fatal和未决0不意味着这些分导都已支持。Γ目标=8,037旧家族形状+
320非spinor三维A+**20非spinor B**+4,250 spinor。69个Type-I双源packet另分，不能按raw A
误说单个复不可约表示，也不是磁C。H字符范数A1/C2/B4/pure-unitary-packet2；2,128唯一H
身份均有唯一owner/typed行，485个高维spinor H身份没有raw irrep矩阵。全部3,611公共
spinor记录的矩阵载荷均空，SU(2)操作lift不能冒充它；一维字符也必须另验中心符号/anti sewing。

20个非spinor B跨14个Type-III UNI，真实H均为一维实±1；独立探针86个anti代表均χ(a²)=-1。
常驻见证**SG75源GM3GM4→GM2记录0/P1→UNI663**：map=I、shift=0、exact，双η逐有色操作
验证源矩阵与独立T(h)=χ(h)I、T(a₀h)=χ(h)J K（J²=-I）的显式正交intertwiner；公开接口
仍SourceIsCompound。14个UNI共17记录，其中14条需compound源；另3条UNI701在SG220/230
涉及5个旧二维源对，旧10个η调用已经是2×GM1 A，不能预报20个新旧域成功。
下一批先显式接compound载体、保留CIR身份与全源证明，再接窄B；三维随后，不先造泛化框架。

[精确档案](<target/logs/r52-accepted/irrep-archives-summary.json>)PIR10,294=4,777固定+
3,980线+1,307面+230体；CIR另为11,202。little_full额外6个槽为空，不是缺六条表示。
5,517连续PIR族仅73条零k₀线具名注册，余5,444需认证/接入；2,049线与383面有非零k₀。
先SG3 LD1LE1，再U1UA1；磁非Γ先SG1 Z1。普通固定非Γ/full-star已有成功，不能重写成未实现。
195个普通方向串例外均为当前采集TableEmpty，紧凑原始拼写可能有输出，不能宣称不可获得。
230个grey有群/共表示但无magnetic-isotropy记录；磁官方方向串仍不可直接选择，均单列来源边界。

冻结**263输入**及**7driver**后，[全电池](<target/logs/r52-accepted/battery-audit.json>)
**1,007/0**（1,004+3），75壳、79/79池作业、16/16腿exit0；ordinary三TSV原行数/SHA/4==8不变。
冻结debug矩阵模块34/0，exact参数秩四项控制通过；严格debug/release Clippy、doc/Python/oracle、
fmt/diff通过，单斜13帧/262记录/105非零原点仍0差异。[目标审计破坏控制](<target/logs/r52-accepted/audit-controls.txt>)
正例exit0，丢行、错误B范数、错把unitary packet当C、缺H来源四类均exit1。
新目录2线程独立探针与正式4/8线程的全部原始TSV逐字相同；公共源清单也逐字相同。
[旧矩阵](<target/logs/r52-accepted/matrix-audit.json>)43,492全TSV逐字等于R50；
[旧Γ](<target/logs/r52-accepted/gamma-audit.json>)16,721 fixed/151,068成功，4/8逐字等于R45，错误/未决0。
全部输入/driver/测量二进制最终哈希不变；只在验收后更新账本与计划，其余261输入再核对。
初稿typed API拼写/私有字段编译错误、Clone-on-Copy lint与审计enum Grey拼写已在冻结前修正；
不算数学红灯。收尾read分页上限曾只读到319条SOURCE，分页读全后1,313身份join通过，
不是源表缺项。并发墙钟不作性能结论；没有改其它项目、删除、push或部署。

**下一步P2a/R53尚未实施。** 本回合已执行直接继续请求；目标仍paused/disarmed、revision7，
resume仍被运行时拒绝，未绕过或新建目标。跨回合自动执行仍需目标卡片恢复，不是再次要求用户审批方案。

### 总体完成计划与复核加固闭合（P0 / R51，2026-10-27；基线 4b9703a）

用户已要求“给出详细的完成计划，然后按照计划一步一步来”，解除上一轮工作暂停。
[总体完成计划](<docs/completion-plan.md>)按P0复核加固→P1完整域清点→P2磁Γ源→P3一般共表示→
P4非Γ/full-star→P5spinor/双群→P6setting/normalizer与OP契约→P7公开交付排序，明确每阶段
输入范围、证据、依赖与验收；这是后续执行计划，不是这些功能都已完成。原普通未冻结参数族的
实际缺口也纳入清点；运行时不调用官方iso，不新增数值OP稳定子搜索。仍由本人实施，不擅自push/部署。

P0已完成：共享存储行群律检查器原先将compose失败当作“0个乘积行”，
[实际红灯](<target/logs/r51-exploration/stored-law-before.txt>)0/1证实合成平移溢出误分类。
现在保留公开MatrixCertificationProblem::Arithmetic { left, right, reason }，源矩阵、
实H目标与scalar/CIR H行复用同一修复，原SourceMatrixUncertified/TargetMatrixUncertified
外层不变；下游穷尽match需新增分支。正数值、真实无乘积、等价重复行、冲突矩阵和群律违例
控制均保留；不声称官方静态语料曾触发此极值溢出。扩展回归初稿把i32旋转写成i128极值的
编译错误已改正，不算数学红灯。生产改动仅错误保留，没有新求解器、依赖或适用域扩大。

新增纯幺正A双源packet负例：合法norm=2、单源norm=1、错误norm、缺字符/缺列、NaN/Inf；
异常仍具名拒绝，不变成零重叠。公开配对回归从权威H行与原始M乘积独立逐项断言λχ(h)，
明确区分错误λconj(χ(h))，不只依赖群律/重建最终结果。说明见[§12](<docs/magnetic-matrix-gamma-subduction.md>)。

冻结256个输入后，[完整电池](<target/logs/r51-accepted/battery/summary.txt>) **1,004/0**（1,002+2），
73壳、77/77池作业、16/16腿exit0；[独立审计](<target/logs/r51-accepted/battery-audit.json>)通过，
普通三TSV旧行数/SHA/4==8不变。debug31模块+62公开=**93/0**，严格debug/release Clippy、
doc、Python/oracle、fmt/diff通过。单斜官方13帧/262记录/105非零原点仍0差异。
[矩阵审计](<target/logs/r51-accepted/matrix-audit.json>)完整43,492行/12字段TSV逐字等于R50，
仍为旧入口与显式scalar/pair入口的联合覆盖，pair1,722磁C+248纯幺正不变；payload仍为64位
Debug指纹，不冒称逐字保存完整矩阵负载。[Γ审计](<target/logs/r51-accepted/gamma-audit.json>)仍
16,721 fixed/151,068成功，4/8线程逐字等于R45，错误/未决0。256输入在验收前后哈希相同，
6driver及测量二进制不变；仅在全部验收后更新本账本与计划状态，其余254输入再核对。
并发墙钟不作性能结论。没有删除其它项目，没有新增本轮独立agent审查（R50复核不能冒称R51复核）。

**下一步P1/R52尚未实施**：清点69 compound/87三维及其它复源、目标家族、非Γ与spinor数据
前提，为下一最小扩展固定真实见证。不能因为P0通过就宣称项目整体完成。
运行时持久目标仍paused/disarmed：本次明确继续请求后，resume工具拒绝“the model cannot
resume a paused goal; the user must resume it”。本回合按直接请求完成P0，但不另建目标、
不改内部状态绕过；跨回合自动续行须用户在目标卡片恢复。这不是用户再次要求暂停。

### 复共轭 H 配对目标与独立复核暂停（R50，2026-10-26；基线 3420466）

用户要求“干完这个暂停一下，用 deepseek-flash 的 subagent 进行复核”。本轮实现、冻结验收、
指定模型独立复核均已完成；收尾本地提交后**暂停，不自动进入下一轮**，需用户新指令继续。
这是本轮完成，不是全项目完成；没有 push、部署或删除其它项目。

新增[共轭配对低层入口](<src/irrep/magnetic_matrix_subduction/conjugate_pairs.rs>)及
[高层 subduce_conjugate_pair](<src/irrep/magnetic_subduction_api.rs>)。源仍为实二维、非compound、
非spinor Γ。复用 R49 的唯一权威 H scalar/CIR owner 解析及完整行认证/绑定，分别保留两条
H 身份、owner/component/irnumber；不伪造独立记录、未存储的共轭行或 compound BC 名。
存在 anti 的二维非实共轭对报告 MagneticTypeC；无 anti 则报告 UnitaryPair：**两个不等价
复普通不可约表示的配对载体，不是二维复不可约表示，也不是 C**。后者的 H 字符范数为2；
旧单源 A 仍1、旧 C 仍2，旧候选家族和 API 均不扩大，不新增自动 fallback。

令 R(z)=[[Re z,−Im z],[Im z,Re z]]，T(h)=R(χ(h))，λ²=χ(a₀²)，T(a₀h)=R(λχ(h))K。
R(χ(h)) 是实矩阵，不能误套 scalar A 的 conj(χ(h))。全部有序对群律证明平方/扭曲/陪集
相容性；复用原实矩阵算子、Hom、copy归一化、全源Gram/投影与逐操作复重建，无新泛化
矩阵框架。磁 C/纯幺正见证的 Hom 实核分别2/4，完整载体重数均1，不能把核维当重数。
正重叠后先对照两条 H 行之和与所有 summary 列，再判断共轭目标范围；初稿顺序不当的
[真实红灯](<target/logs/r50-exploration/pair-order-before.txt>)已修复。
共享 target law 的 compose 溢出现在保留 Arithmetic，不再误说“乘积不是类”；另有
[旧实现实跑红灯](<target/logs/r50-exploration/arithmetic-before.txt>)及修复后的模块验收。

新增[公开回归](<tests/magnetic_conjugate_pairs.rs>)4项、模块3项。固定SG100/149/141、非平凡
嵌入、心格/源原点、原始anti操作、双η与双标签16次高层调用；独立核对真实CIR、raw M索引
与H显示帧、全群律、复基/混合向量重建和Gram/投影。三/四重全部anti代表含非实/负平方；
错误A扭曲、数据缺失/非有限、错误代表、系数篡改及域外拒绝保留。早期测试编译/Clippy和
文档末尾空行问题均在冻结前修正，不算数学红灯。边界见[§11](<docs/magnetic-matrix-gamma-subduction.md>)。

[完整矩阵审计](<target/logs/r50-accepted/matrix-audit.json>)仍用相同固定几何：177源、12,106记录、
21,746对×两η=**43,492次**。沿用旧A→受限C路由，另外显式调用scalar与pair入口；全部旧字段
逐行不变：A40,060/C296/拒绝3,136及scalar33,468成功的状态/detail和确定性64位Debug指纹
均保持（不冒称完整负载逐字保存或加密等同性证明）。新pair入口补足**1,970次**：
**1,722磁C +248纯幺正pair**，分属985对、569记录、94母群；其它41,522次仅NoMatchingTarget。
新旧合计 **43,492/43,492**，不是旧入口自动新增成功，也不是一般矩阵分导全部完成。
全部pair成功独立核验存储来源、H字符、全群律与复重建；与冻结前1970条探针逐字相同。
审计另用合成正例和五类破坏控制自测；这些合成检查不计生产覆盖。

最终[完整电池](<target/logs/r50-accepted/battery/summary.txt>) **1,002/0**（995+7），73壳、77/77池
作业、16/16腿exit0；[独立审计](<target/logs/r50-accepted/battery-audit.json>)核对每个退出码、
计数及ordinary三TSV原行数/SHA/4==8。冻结debug 29模块+62公开=**91/0**；严格debug/release
Clippy、doc tests、Python/oracle、格式与diff通过。[单斜官方oracle](<target/logs/r50-accepted/monoclinic-oracle.txt>)
仍13帧/262记录/105非零原点，0差异。完整实一维Γ[4/8线程审计](<target/logs/r50-accepted/gamma-audit.json>)
仍16,721 fixed /151,068 success，错误/未决0，逐字等于R45基线，SHA仍
655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd。
255输入、6driver与测量二进制在全部验收后哈希不变；仅随后更新本账本，其余254再次核对。
并发墙钟不作性能结论。

[deepseek-flash独立报告](<target/r50-review/report.md>)在六文件diff及直接调用链内**未发现已确认
正确性缺陷**；独立实跑37项、严格Clippy，并自行构造H行/陪集/复作用探针，验证负与非实平方
及错误共轭公式阴性控制。不是全库正确保证。其旁证误把选择性stderr的3,138行当全量进度；
[Lead收尾说明](<target/r50-review/lead-closure.md>)依据driver解释：完整数据是43,492行matrix.tsv。
保留的低风险加固建议：纯幺正packet异常norm/缺列/非有限summary专门负例、永久反幺正系数
公式断言，以及既有H存储行群律checker的compose算术错误分类；未在固定全域取得实际反例。
不为这些建议擅自开启下一轮。69 compound/87三维源、其它复源、一般B/C、spinor、非Γ/full-star、
一般setting/normalizer与OP-stabilizer仍在域外；**本轮工作停止，项目目标未标完成**。
运行时目标仍为active/disarmed：本子agent回报回合的pause状态更新被拒绝，自动续行已解除。
不绕过此权限限制，不因此恢复工作或开始下一轮；paused状态字段需直接人类回合才能更新。

### 复一维 Type-A 目标与全域兼容验收（R49，2026-10-26；基线 21e753c）

新增显式[低层 scalar-target 入口](<src/irrep/magnetic_matrix_subduction/scalar_targets.rs>)与
[高层 subduce_scalar_targets](<src/irrep/magnetic_subduction_api.rs>)。源仍限实二维、非 compound、
非 spinor Γ；目标限一维非 spinor Type A，可用实或复 H 字符。旧实矩阵、标量和受限 C API
不改目标家族，也不自动换路由。新报告的 scope 与旧模型的 real-target scope 明确分开。

复用完整 typed H 行：独立 scalar owner 或 metadata 具名的权威 CIR 组分；保留 owner 标签、
component 与 irnumber，不伪造独立记录、不借用 compound BC 名、不暴露未存储的共轭行。
一维 χ 就是矩阵；以其忠实实二维化复用完整 H 群律检查，再严格绑定整个 H data-Hall 表，
核对所有幺正类/summary 列与心格冗余。R27 raw-index 来源证明和 R48 零重叠门槛仍在前面。
规范 T(a₀)=K，故 T(a₀h)=conj(χ(h))K；检验全部半线性群律，负平方不能靠相位修成一维 A。
共享 scalar coset builder 保留旧实表的 +0 虚部；复 Hom 只增加目标虚部交叉项，原实路径不变。
复用核、copy 归一化、全源 Gram/投影恒等及逐操作复重建，不用字符内积或实核维数冒充重数。

新增[公开回归](<tests/magnetic_scalar_targets.rs>)4项、模块3项，包含 SG89/91/97/141、双η、
双标签的16次高层调用，覆盖 screw、心格与非零源原点；H CIR 标签/来源、实标量拆分、
旧接口拒绝与新域外拒绝均保留。负例验证缺失/错误 H 声明、缺值/非有限字符、frame 错误、
全部反幺正代表及负平方。初稿独立测试误用 summary 显示帧，验收前已改成通过原始操作
索引关联 M 类；显示 H data-Hall 坐标从不直接当作原始 M 坐标。

首轮全套通过后，最终审查发现新 H 映射错误遗漏目标标签；新增断言在
[修复前实际失败](<target/logs/r49-exploration/label-before.txt>)，再复用既有 label_error 修正。
[修复后模块](<target/logs/r49-exploration/label-after.txt>)3/0。下述最终证据全部重新冻结为 v2，
不把首轮通过替代最终验证。当前 Rust 1.99.1 的严格 Clippy 另要求删除两条共享桥接路径中
四处冗余 closure 借用；仅移除 &，未改变候选、算法、算术或错误语义。

[完整双入口测量](<target/logs/r49-accepted-v2/matrix-audit.json>)仍用 R48 固定 map/shift，
177源、12,106记录、21,746 record/source 对×两η=**43,492次**，输入错误0。
旧 A40,060/C296/拒绝3,136 的状态和 detail **全部不变**；旧成功的标签/维数/重数和完整
pieces 的确定性64位 Debug 指纹相同（不是加密等同性或逐字保存完整负载的证明）。
新 scalar 入口 **33,468成功**：32,302个旧实标量控制保持目标标签/维数/重数，另补足
**1,166次旧拒绝**，分属583对、348记录、115母群；其它8,054个旧二维 A/C成功仍诚实地
不在新一维目标域内。新旧入口合计支持 **41,522/43,492** 次，不是旧入口自动新增成功。
所有 scalar 成功另独立验证 H owner/组分身份、raw-index 字符关联、全部半线性乘法、
复基向量/混合向量重建、Gram 和源投影；v2 整表逐字等于首轮，新增1166均来自旧正重叠
TargetSourceUnresolved，不把一般缺数据视为零重叠。Python 审计的合成自测不是生产覆盖。

最终[完整电池](<target/logs/r49-accepted-v2/battery/summary.txt>) **995/0**（988+7），
72壳、76/76池作业、16/16腿 exit0；[独立审计](<target/logs/r49-accepted-v2/battery-audit.json>)
逐项核查，ordinary 三 TSV 的旧行数/SHA/4==8不变。冻结[模块 debug](<target/logs/r49-accepted-v2/shared-debug.txt>)
26/0、[公开 debug](<target/logs/r49-accepted-v2/public-debug.txt>)58/0，共84项；严格 debug/release
clippy、doc tests、Python/oracle、格式与diff通过。[单斜官方对照](<target/logs/r49-accepted-v2/monoclinic-oracle.txt>)
13帧/262记录/105非零原点，0差异。完整实一维Γ[4/8线程审计](<target/logs/r49-accepted-v2/gamma-audit.json>)
仍16,721 fixed /151,068 success，错误和未决0，整表逐字等于R45–R48，SHA仍
655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd。
253个输入与7个driver在最终全部验收前后哈希相同；账本只在验收后更新，其余252再核对。
并发墙钟不作性能结论。Rustup 清理权限障碍已由用户授权解除；没有删除其它项目、没有push/部署。

**仍未完成**：[剩余域审计](<target/logs/r49-accepted/residual-audit.json>)为1,970次：
1,722次受限 C 的 HSource 缺行（例如 SG100 GM5 / A5 row0、UNI688 的 H79 GM3），
248次所在磁群没有反幺正陪集（例如 SG149 GM3 / K1 row2、UNI1231），不能一概按 C 处理。
下一步复用 typed CIR 绑定及已有二维 Hom 分析复 H 配对，先做实证，不先建泛化矩阵框架。
69 compound/87三维源、其它复源、一般B/C、非Γ/full-star、spinor、一般setting/normalizer
与OP-stabilizer契约仍在域外；长期目标保持active。详见[边界文档 §10](<docs/magnetic-matrix-gamma-subduction.md>)。

### 正交目标排除与二维固定嵌入全域测量（R48，2026-10-26；基线 `08dcbdc`）

先用[只读矩阵 census](<target/r48-matrix-census.rs>)从 R47 已接受的16,721个记录见证
取固定 map/shift；不按源或分导结果重新选择。177个实二维非 compound、非 spinor Γ源，
在其中 **12,106 个有合格源的记录**形成 **21,746 record/source 对×两η=43,492 次**。
[原版完整测量](<target/logs/r48-exploration/matrix-baseline.tsv>)为 A成功39,944、受限C成功296、
目标拒绝3,252，输入失败0。所有成功都独立检查复基向量1/i上的逐类重建及全源等距；
不是仅每 SG 取一个记录的 R47 抽查，也不是全部高维/复源已支持。

发现并[实际复现](<target/logs/r48-exploration/overlap-before.txt>)：SG207 GM3/GM4 的 UNI750
限制本来是 H75 GM1⊕GM2，但旧循环构造了与源正交的复 H GM3/GM4，并因无独立数据库行
报 TargetSourceUnresolved，阻断已有域内的分导。修改仅在[矩阵模块](<src/irrep/magnetic_matrix_subduction.rs>)
加共用 has_unitary_overlap：原 R27 全列/类 provenance 后，对完整幺正限制求字符内积，
**仅零重叠可跳过**。Type A 和受限 C 复用；每个平移类计一次，重复原始列对同一代表验证，
不逐相邻值放任容差漂移，不使用反幺正 trace，不用此内积替代重数或矩阵证明。
有限/缺失字符、H身份、identity维数、范数(A=1/C=2)、非整数/负重叠错误仍具名保留。
正重叠仍经过旧 H矩阵、coset、复Hom、等距和重建链；源/目标域、公开类型、嵌入策略不变。
同一 UNI750 的 SG89 GM5 确实需要复 H目标，仍拒绝，绝未把无记录一律转成跳过。

新增[公开低层回归](<tests/magnetic_matrix_subduction.rs>)覆盖两η的真实修复和仍需复目标的
正重叠拒绝；[高层](<tests/magnetic_subduction_api.rs>)覆盖 SG207/210/214、两η、CDML/BC
的12次调用，含 F心格非整数map、四分之一/八分之一嵌入原点与复重建。
两模块测试覆盖缺值、NaN/Inf、错误identity/H、非整数/负内积、重复/冲突/空列及容差漂移，
并验证反幺正字符不参与计算。[文档](<docs/magnetic-matrix-gamma-subduction.md>) §9 说明排除门槛。

最终[完整矩阵审计](<target/logs/r48-accepted/matrix-audit.json>)：**A成功40,060、C成功296、
目标拒绝3,136**；新增 **116 次**成功，分属38记录、SG207–230共24母群。旧40,240成功
状态、目标标签/维数/重数均不变；完整 target/operators/intertwiner 的确定性64位 Debug
指纹均相同（不是保存了逐字完整负载，也不是加密等同性证明）。所有成功的群作用重建和
全源等距仍独立验证。另724行只改变拒绝诊断，不计新增覆盖。
[剩余错误分类](<target/logs/r48-accepted/failure-kinds.json>)为 A/C：NoMatchingTarget/HSource
1,722、TargetSourceUnresolved/NoMatchingTarget 1,166、NoMatchingTarget/NoMatchingTarget 248；
没有新 gate 数据错误或输入错误。旧成功 C 路由的 A 前驱均为 NoMatchingTarget，未以 C成功
掩盖其它 A错误。最终矩阵 TSV 逐字等于探索接受结果；前后链接同一报告器，旧库/脚本/Γ输入
哈希见[baseline](<target/logs/r48-exploration/matrix-baseline-inputs.sha256>)。

冻结251个输入后，[完整电池](<target/logs/r48-accepted/battery/summary.txt>) **988/0**（984+4），
71壳、75/75池作业、16/16腿 exit0；[独立退出码/计数审计](<target/logs/r48-accepted/battery-audit.json>)
通过，普通三 TSV 的行数/SHA/4==8不变。[debug](<target/logs/r48-accepted/debug.txt>)12+10+6=28，
[overlap模块](<target/logs/r48-accepted/overlap-units.txt>)2/0，合计30项；严格debug/release clippy、
doc tests、Python/oracle、格式与diff全部通过。完整实一维Γ [4/8线程审计](<target/logs/r48-accepted/gamma-audit.json>)
仍16,721 fixed/151,068 success、错误和未决0，整表逐字等于R45–R47，SHA仍
`655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd`。
251输入在全部验收前后不变，五个冻结driver哈希不变；账本仅验收后更新，其余250再核对。
并发墙钟不作性能结论；没有删除项目，没有push/部署。

**下一步有具体但未接生产的复目标见证**：[SG89 GM5→UNI750实验](<target/r49-complex-a-witness.rs>)
复用 H75 compound_selected_arm_view 的 GM3/GM4 两个具名一维复组分，独立对照完整 Seitz
和 summary 字符。令目标反幺正代表系数为1，由陪集生成其余复系数；验证全部半线性群律，
用H字符投影与一个相位修正构造复 intertwiner。[双η均重建并正交完备](<target/logs/r48-exploration/next-complex-a.txt>)。
这只是一个无平移见证，当前公开入口仍拒绝它，**不计生产新增成功或一般B/C实现**。
下一步应复用现有 typed constituent/H-frame 绑定和 Hom 组件，让目标算子承载复系数，
不能将复组分标签伪装成独立 IrrepRecord 或丢掉数据来源。剩余3,136矩阵拒绝、69 compound/
87三维源、非Γ/full-star、spinor、一般setting/normalizer与OP-stabilizer仍未完成；目标保持active。

### 二维 Γ 矩阵源共同原点对齐（R47，2026-10-26；基线 `96c7ed5`）

已把 R46 诊断接入[矩阵输入](<src/irrep/magnetic_matrix_subduction.rs>)，未扩猜测 map 或写
新求解器。[标量输入](<src/irrep/magnetic_input.rs>)只抽出原有“完整 source_origin 证明后
逐行平移”的薄封装 align_source_operations；两条路径都复用原 data-Hall 锚定、完整心格
双向一致、旋转覆盖与联立共同原点解。矩阵的正交性、迹、全部乘法律、commutant 和
对 typed row 的认证在原点对齐之前照常执行；不允许用 M 的部分操作或逐操作的不同 δ
绕过完整源群证明。坐标平移不重排源行，不改任何 Γ 矩阵；raw PIR basis/gauge 的旧限制保留。

模型新增只读 source_origin_shift()，与磁嵌入 shift() 分开；高层 matrix_model() 可直接
取得见证。新增 SourceOriginAlignment { sg, label, reason }，reason 保留 boxed
MagneticInputError 并支持 Error::source，算术未决不冒充 setting 不相容；下游穷尽 match
需加入新分支。旧输入域、标量行为、Type-A 与受限 Type-C 的目标家族不变。
[接口文档](<docs/magnetic-matrix-gamma-subduction.md>) §8 明确这些边界。

[公开回归](<tests/magnetic_matrix_subduction.rs>)原先在 SG125 GM5+ 实际得到
SourceOperationUnmatched，见[红色证据](<target/logs/r47-exploration/origin-before.txt>)；
修复后固定 **14 SG×两源=28** 个记录/源组合均完成分导。独立 1/48-cell 整数运算核验
共同 δ、完整心矢、整个母群双向覆盖与每个磁类绑定到的原始源矩阵，再验证复向量重建。
[高层回归](<tests/magnetic_subduction_api.rs>)另有 SG125/141/224/227 ×两源×两 η×CDML/BC
的 **32 次**调用，保留身份、反幺正作用和重建；零源原点控制仍是零。
模块全表验证 **177 个现有域内二维源 =149 零原点+28 非零原点**，不是磁记录 census。
新增一个整表偏移 1/7 的合成负例：群律与全部矩阵/迹仍成立，但数据 Hall 来源错误仍拒绝。
旧“逐操作可放置却无共同原点”、漏旋转、错心格、篡改来源负例直接经过共用封装。
早期高层测试误用普通 direction_label 字段及固定 chunk lint 已修正；不当作数学红色证据。

冻结 **251** 个输入后，[完整电池](<target/logs/r47-accepted/battery/summary.txt>)
**984 passed /0 failed**（980+4），71 壳、75/75 池作业、16/16 条腿 exit0；
[独立计数/退出码审计](<target/logs/r47-accepted/battery-audit.json>)通过，普通三 TSV 的
旧行数/SHA/4==8 全不变。冻结[origin 模块](<target/logs/r47-accepted/origin-units.txt>)12/0、
[coherent-source 负例](<target/logs/r47-accepted/source-provenance.txt>)1/0，
[debug 五套公开测试](<target/logs/r47-accepted/debug.txt>) **16+11+5+9+6=47** 通过，
合计 60 项；严格 debug/release clippy、doc tests、格式、diff 全通过。
[单斜官方 oracle](<target/logs/r47-accepted/oracle.txt>)仍13 帧/262 记录/105 非零原点零差异。

同一个[矩阵报告器](<target/r47-matrix-ab.rs>)先链接尚未重建的 R46 release 库，保留
[旧库哈希](<target/logs/r47-exploration/old-release.sha256>)与[旧结果](<target/logs/r47-exploration/matrix-before.tsv>)，
再链接接受版新库。仅每 SG 一个最大 operator 数的已固定记录、η=+ 的有界检查中，
**149 成功/28 拒绝 →177 成功/0 拒绝**；[逐身份 A/B](<target/logs/r47-accepted/matrix-audit.json>)
证明旧149行的 map/shift、完整磁类、源操作与 target/intertwiner 负载逐字相同，新增恰为旧28拒绝。
这不是全部 record×matrix-source 的成功率，也不把新模型的原点字段当旧版已有字段比较。

完整实一维 Γ [8 线程](<target/logs/r47-accepted/gamma-8.txt>)/[4 线程](<target/logs/r47-accepted/gamma-4.txt>)
仍 **16,721 fixed /151,068 success**，错误/未决均零，整表逐字节等于 R45/R46；
[审计](<target/logs/r47-accepted/gamma-audit.json>) SHA 仍
`655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd`。
251 输入在验收前后逐项不变，五个 driver 哈希也不变；本账本只在验收后更新，
其余250文件再次核对。并行测试/电池/Γ 的墙钟不作性能 A/B。没有删除项目，没有 push/部署。

**下一步不能盲扩 Type-B**：[只读目标诊断](<target/r48-type-b-inventory.rs>)重查 R31 的
SG89/156/191 域，共320记录/110 UNI/Γ未决0；[两个 Type-B](<target/logs/r47-exploration/next-type-b.txt>)
分别为 UNI3 /H1 GM2、UNI1233 /H143 GM4，**都为 spinor**，本非 spinor 实一维 H 子域候选0。
不据此宣称其它母群没有 Type-B。应继续测量全部二维磁记录/目标族覆盖，分清一般 B/C、
复 H、69 compound/87 三维源的真实缺口，再选择最小可认证扩展；非 Γ/full-star、spinor、
一般 setting/normalizer 与 OP-stabilizer 契约仍未完成，长期目标保持 active。

### 审查缺陷闭合与矩阵源下一步诊断（R46，2026-10-26；基线 `b88e6c5`）

用户此前明确要求 push 后开一个子 agent；已正常推送 origin/main 从 cf0a4ba 到
b88e6c5（15 提交），远端哈希独立核对相同，未强推。
[独立只读审查](<target/r45-review/report.md>)完整阅读 R45 的 17 文件 diff，并定向抽查
其它高风险链，实跑 124 项通过、1 个原有 ignored，未发现范围内新引入阻断问题。
这不是全库正确保证，也不是 R46 的独立审查。本轮继续由本人实施，无新增委派或 push。

审查发现的 `map.inverse()` 溢出误报奇异来自旧 0d39ea4b；本人沿所有调用者追踪，
另复现 [conventional_lattice_index](<src/irrep/magnetic_embedding.rs>) 的 determinant 错分，
以及[标量输入](<src/irrep/magnetic_input.rs>)、[矩阵输入](<src/irrep/magnetic_matrix_subduction.rs>)
预检查丢弃真实求逆原因。新增[公开回归](<tests/magnetic_arithmetic.rs>)在旧实现实际
**13 pass /3 fail**，见[红色证据](<target/logs/r46-exploration/arithmetic-before.txt>)：
A=diag(i128::MAX,i128::MAX,1) 非奇异但 determinant 溢出，不能报告 singular；
同样的 synthetic record covolume 溢出不能否证格。现在仅 SingularMatrix 映射为奇异，
其余求逆/行列式计算失败映射 Arithmetic；两个高层预检查及共享 mapped_classes 保留实际
底层错误文本。现有公开 enum/返回类型不变，错误字符串现在准确区分溢出与奇异。
真实奇异 map 仍拒绝，determinant API 的零值仍为零，±MAX 的可表示控制仍通过；
不引入任意精度依赖、不扩大输入域、不改变同余解或正常候选选择。

另完成审查的两项加固：[普通转换文档](<src/irrep/isotropy.rs>)明确 canonical-only，
[磁 origin 字段](<src/irrep/types.rs>)指向正确磁入口，[synthetic geometry](<src/irrep/magnetic_embedding.rs>)
明确 canonical (x,y,z) 应逆编码 raw (z,x,y)，不是 conventional 坐标循环。
[源 primitive 回归](<tests/magnetic_primitive_bridge.rs>)新增 SG3(P)/SG5(C) Type-I 控制，
直接断言非空、包含零 shift 且每个 map=I，再验全格与原始操作；不是只验生成格不变。
该 C 顺序原来就正确，这条是防回归，不是新增几何修复。

冻结 **251** 个输入后，[完整电池](<target/logs/r46-accepted/battery/summary.txt>)
**980 passed /0 failed**（976+4），71 壳、75/75 池作业、16/16 条腿 exit 0；
[独立退出码/计数审计](<target/logs/r46-accepted/battery-audit.json>)通过，普通三 TSV 原行数/
SHA/4==8 全不变。冻结[debug](<target/logs/r46-accepted/debug.txt>) **16+11+10+4+10=51**
通过；严格 debug/release clippy、doc tests、格式、diff 检查通过。
[单斜官方 oracle](<target/logs/r46-accepted/oracle.txt>) 13 帧/262 记录/105 非零原点零差异。
完整 Γ [8 线程](<target/logs/r46-accepted/gamma-8.txt>)/[4 线程](<target/logs/r46-accepted/gamma-4.txt>)
均 **16,721 fixed /151,068 success**、全部错误/未决 0，整表逐字节等于 R45，
[比较审计](<target/logs/r46-accepted/gamma-audit.json>)的 SHA 仍
`655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd`。
251 文件在全部验收前后逐项哈希相同，driver 哈希也不变；本账本在验收后才更新，
其余 250 文件再次核对。并行电池/Γ/诊断的耗时不作性能 A/B。

**下一步已有具体复现，尚未接生产**：[有界矩阵探针](<target/r47-matrix-input-probe.rs>)
从 R45 已接受 TSV 为每个 SG 取 operator 数最大的一个记录（并列取首先遇到的），
仅 η=+，不是全部 record/source census。333 个高维非 spinor Γ 源 =246 个二维+87 个三维；
排除 69 个 compound 与87 个三维后，177 个现有二维域源里 **149 输入/分导成功，28 个
SourceOperationUnmatched**，见[输出](<target/logs/r46-exploration/next-matrix-input.txt>)。
这些拒绝来自 SG125/126/129/130/133/134/137/138/141/142/222/224/227/228，各两源。
[额外原点诊断](<target/r47-matrix-origin-probe.rs>)复用相同记录的 scalar source_origin_shift，
把所有 raw PIR Seitz 操作作一次共同原点变换，独立核验完整母群双向覆盖及每个已映射 M 类；
[28/28 都可对齐](<target/logs/r46-exploration/next-matrix-origin.txt>)，含 SG141/142 八分之一
原点与 SG227/228 F 心格。**这不是已经增加 28 个生产成功**，矩阵路径目前仍原样拒绝。
下一轮应复用 ParentFrame::source_origin 的完整 data-Hall/双向格/共同原点证明，
在矩阵模型中保留来源见证，避免只按旋转或对每个类单独择原点；不新增 setting solver。
一般 B/C、69 compound/87 三维及其它复源、非 Γ/full-star、spinor、一般 setting/normalizer
与 OP-stabilizer 契约仍未完成，长期目标保持 active。没有删除项目，没有自动 push/部署。

### 单斜原始 primitive 帧修正与受限 Γ 几何闭合（R45，2026-10-26；基线 `22cf076`）

用户继续授权本人推进。R44 的 103 条缺口全在 SG3–15；独立调用 bundled ISOTROPY
9.6.1 发现原始记录使用的 primitive 顺序为 **(p3,p1,p2)**，而旧磁转换误用 canonical
(p1,p2,p3)。例如 SG3 Y1 的 raw 第二轴加倍，在默认 b 唯一轴 conventional 帧实际是
第一轴加倍；切到 c 唯一轴才与旧字面读法吻合。[官方手册](https://iso.byu.edu/isotropy_doc.php)
给出选轴与 DISPLAY PARENT/SHOW BASIS 约定；不是由 UNI 标签猜测变换。

[共享系数顺序](<src/irrep/isotropy.rs>)将 (x,y,z)→(y,z,x)，随后才乘 canonical primitive
行基；对 C 心胞这**不等于 conventional 轴直接循环置换**。
[exact 基/原点转换](<src/irrep/magnetic_embedding.rs>)和磁记录展示共用这一约定，
[类型文档](<src/irrep/types.rs>)明确 raw provenance。原始表、geometry_of 的逐项读取、
格指数、普通校准算法均不变；验证后的源参考胞 C 仍用 canonical 基，不再借 raw-record
转换间接取 C。没有新增候选族、求解器、依赖、容差或模四证书。

[永久独立 oracle 检查](<scripts/verify_magnetic_monoclinic_frames.py>)以 Fraction 比较
**13 个母群帧、全部 262 条单斜磁记录的完整格及原点**，其中 **105 非零原点**，0 差异。
[新公开回归](<tests/magnetic_monoclinic_frames.rs>)的三个几何断言在
[旧实现](<target/r45-frames-before.txt>)实际失败（先修正测试自身的 Rat 负号编译错误，
不把编译错误当几何红色证据）；最终四项通过，包括 **64 个 source/η/双标签高层调用**
逐类对照非平凡字符、反幺正作用与复 intertwiner 重建。
原先 56 条字面格证书以显式逆重编码的**合成负例**全部保留；实际 16,721 条原始记录
在正确帧下均无该障碍。完整 GL(3,F₂)、重选基、provenance/算术错误和证书冲突 gate
均未删除；不能再把这些合成格说成实际单斜记录格。

完整 Γ：**16,721/16,721 fixed，151,068/151,068 探针成功**，原 103 条 /668 次未执行
全部恢复；输入、分导、重建、anchor、格审计、候选未决均 0。路由优先级未改：
R24 fixed **7,984**，H **7,119**，primitive **587**，反平移 **837**，点扩张 **167**，
有限 primitive 取向 **27**。R24 的自身空族仍为 8,116（不是最终缺口），自身无 exact 见证的
行 8,737；新 family entries/pairs/maps 为 **2,493,328 /1,366,968 /351,868**，
联合同余排除仍 528，anchor 排除 376,952；[独立完整 gate](<target/logs/r45-accepted/battery/magnetic-census.txt>)
重验所有返回见证并钉住这些变化。

[逐身份键比较](<target/logs/r45-accepted/gamma-audit.txt>)：R44 的 150,400 个旧成功全保留，
**149,768 行每字段不变**，另 **96 条单斜记录的 632 行仅 map 改变**，shift/目标/重数/
operators/intertwiner 均不变；SG3–15 外行全不变。不是旧整表逐字相同。
[额外逐记录核验](<target/r45-changed-map-audit.out>)对这 96 条的新旧 map 分别重验其
自身完整格及全部原始带色操作；旧 map 仍全部满足母群包含，其中 **19** 个还 exact
于修正格、**77** 个不再 exact。因此旧明确 map 不能未经格检查自动沿用 RequireExact。
[独立桥接帧 A/B](<target/r45-route-frame-audit.out>)遍历 262 条，旧误读/正确帧的四路线
非空数分别为 **[50,90,121,25] / [158,70,217,18]**；全表对应 H/单 primitive/首-H 反平移/
首-H 点扩张为 **13,014 /11,746 /11,664 /2,865**。单 primitive 与点扩张路线的减少不是最终
覆盖减少，所有输出都经双向格与原始操作重验；不能把单路线空结果当一般无解。

首次[探索电池](<target/logs/r45-exploration/battery/summary.txt>)为 **958/17**，另旧 magnetic
census 钉值失败，driver 仍 exit 0；这不是验收。逐项保留旧字面负例、解释并更新实测计数后，
冻结 **251** 个输入，最终[完整电池](<target/logs/r45-accepted/battery/summary.txt>)为
**976 passed /0 failed**（972+4），71 个壳、75/75 池作业、16/16 条腿 exit 0；
[独立审计](<target/logs/r45-accepted/battery-audit.json>)确认退出码及 ordinary 三 TSV 的
旧行数/SHA/4==8 全不变。严格 debug/release clippy、格式与 diff 检查通过。
冻结[debug](<target/logs/r45-accepted/frame-debug.txt>) **9+4+4+21=38 项**通过，
[独立官方 oracle](<target/logs/r45-accepted/oracle.txt>)通过。
最终 Γ [8 线程](<target/logs/r45-accepted/gamma-8.txt>) /[4 线程](<target/logs/r45-accepted/gamma-4.txt>)
的 151,068 数据行逐字节相同，也等于首次探索；SHA
`655b2fcbe95d4e56a48d3703d15ef8f017c89c2196ed6bdc556925a0d74a18cd`。
251 输入在全部验收前后逐项相同，验收脚本哈希也不变；本账本仅在验收**之后**更新，
其余 250 输入再独立核对。电池与 Γ 并行的墙钟时间不作性能 A/B。

**仍未完成**：现有有限语料的几何见证与实一维非 spinor Γ 域闭合，不等于项目整体完成。
一般 B/C、复源/高维、non-Γ/full-star、spinor、一般 setting/normalizer 和 OP-stabilizer
契约仍需推进；下一步应复用 typed 矩阵数据与已有有限二维路线，先补高维/复 Γ 输入契约，
而不是继续扩大猜测 map 库。原始矩阵/操作 provenance 与错误边界不能放宽。
没有删除其它项目、没有 push/部署。以下 R44/R38 的“剩余 103/56 障碍”是旧错误帧下的
历史统计，已由本轮纠正，不能当当前结论。

### 完整源格的有限取向桥接（R44，2026-10-24；基线 `f893747`）

用户在 R43 检查点后明确要求“继续”。本人只对剩余 130 条记录做 target 诊断，
先复用 R37 的完整磁源格 C 和原始记录格 B，按 **A=B U C⁻¹** 逐一尝试
**现有 48 个带符号置换 U**；没有用一般小矩阵表或宽松容差猜 map。
[独立逐条输出](<target/r44-lattice-permutation.out>)在旧 release 库上验证所有新返回 map 的
双向完整格、原始带色操作及全部原点，找到 **27** 条新 exact 记录。
另试独立的模 3/5/7 单旋转秩与完整模 2 联立共轭，
[实测](<target/r44-modular-probe.out>)对剩余记录未增一条新障碍；它们未接入生产。

新增[公开有限路线](<src/irrep/magnetic_embedding.rs>) `embed_via_oriented_primitive_lattices`：
沿用数据库 provenance、群公理、经**双向完整源格**核验的 C、R24 的 48 取向枚举器与
已有的 exact 原点解/逐操作验收函数，源参考胞含心不被漏掉。新增
`EmbeddingKind::PrimitiveOrientation` 独立标记，旧 R24 家族及 R37 单个 B C⁻¹ 均未改。
[普查](<examples/magnetic_gamma_subduction_census.rs>)仅在 R24→H→primitive→其它 H→反平移→
点扩张**全部无见证之后**才使用，优先级确保旧成功选择原样保留；独立计数错误不作空集。
[公开回归](<tests/magnetic_primitive_orientations.rs>)四项覆盖 SG85/185/211 的确切见证、
SG85 非零四分之一原点、SG3 A1 字面格障碍、源数据篡改；SG85 四个实一维 Γ 源 × 两 η ×
两种标签的 16 个高层调用逐磁类验证普通字符、反幺正作用及复 intertwiner。
新 census 断言固定路线及独立合并计数。
新函数未实现无限 GL(3,Z)、一般 setting/normalizer 或 OP stabilizer；空结果不是不存在性证书。
详细边界见[桥接文档](<docs/magnetic-unitary-bridge.md>)。

冻结前首次 R44 [完整 Γ gate](<target/logs/r44-exploration/gamma-first.txt>)实测：
**16,591→16,618** 条 fixed，余 **103**（剩余统计 89 个 R24 族内 certified、14 个
no_realising；56 条字面格障碍不变）；R24 家族原有的 116 个 absence 证书本身仍成立，
其中 27 个被**族外** exact 见证补足，不能把 89 误写为该候选族新证书总数。
新增 **300 条**受限 Γ 成功行，累计 **150,400/150,400**；
[与 R43 原整表逐行比较](<target/logs/r44-exploration/compare-r43.txt>)：旧 150,100 个成功
**每字段不变**，新成功分属 27 条记录，151,068 行总体仍含 668 个未执行行。
新 SHA `7eab6f27cd3e74f7b1767d3aa807d99a67dafe0bc2839cb7006a3a76eb3b4d6b`。

验收前冻结 **249** 个输入文件哈希（含新增公开测试），在所有验收后均逐项不变；
验收脚本 SHA 另钉。[完整电池](<target/logs/r44-accepted/battery/summary.txt>) **972/0**，
70 个测试壳、74/74 个池作业、16/16 条腿 exit 0；独立
[审计](<target/logs/r44-accepted/battery-audit.json>)确认各退出码，以及三个 ordinary TSV
42,074/80,294/11,010 行的 R43 SHA 和 4==8 都不变。严格 clippy 与格式检查通过。
debug [三套公开测试](<target/logs/r44-accepted/bridge-debug.txt>) **9/0+9/0+4/0**；
原先缺少新函数的公开测试确实在[红色编译](<target/r44-orientation-before.txt>)失败。
冻结[完整 Γ 8 线程](<target/logs/r44-accepted/gamma-8.txt>) /
[4 线程](<target/logs/r44-accepted/gamma-4.txt>)全部 gate exit 0，
完整 TSV 与首次探索及彼此逐字节一致，
[独立审计](<target/logs/r44-accepted/gamma-audit.txt>)重算无旧成功改变、新增 27/300、
全量 partition 和错误 0。运行与电池重叠，耗时不可当作性能 A/B。
本账本在冻结验收**后**写入；此文件随后单独核对，其余 248 输入仍保持验收哈希。

**仍未完成**：103 条记录尚无 fixed 见证（其中 56 条对原字面格已有不可 exact 的
必要障碍），一般 B/C、复源和高维、非 Γ/full-star、spinor、一般 setting、
OP stabilizer 尚未解决；任何 bounded family 空结果都不是一般无解。
没有删除 TB_rs 以外项目，未 push 或部署。下面 R43 的“暂停”只是上一个
检查点的历史状态，用户已在其后明确要求继续。

### 最新共享操作约化与检查暂停点（R43，2026-10-23；基线 `a1618b5`）

已修复 [显式操作识别](<src/spacegroup.rs>) 的两个相连问题：给定操作不再在容差重试中
被删成更小的群（单位格坐标查询的合法 D2 曾误报 SG3，而不是 SG16）；原始完整列表
一次 Hall 匹配失败后，复用已有不变度量与 Delaunay reducer 约化，再匹配全部操作。
[平均度量](<src/mathfunc.rs>) 从 [辅助群模块](<src/irrep/magnetic_embedding/antitranslation.rs>)
移至共享层，数值计算逐字核对未改；不扩 73 轴目录、不加依赖、猜测 map 或新求解器，
结构/原子搜索的容差重试不变。SG91 R1 原失败辅助群现识别为 UNI23，FSG 为 SG5。

约化基 U 须整且 det=±1（此处用 i128 验行列式），旋转/平移都换基。
**Q=U L_reduced⁻¹ L_std=L_aux⁻¹ L_std**；返回 Cartesian 晶格 L_input Q，标准帧原点不乘 U。
保留输入手性，不能把反手性坐标重选基误当成晶体换手性。新增控制曾暴露初稿
[SG76→78](<target/logs/r43-exploration/handedness-before.txt>)，修复后全部通过。
[详细推导与边界](<docs/magnetic-unitary-bridge.md>)保留这一更正。

新增 **4 项模块回归**，[旧实现](<target/logs/r43-exploration/lookup-before.txt>)实跑四项均失败；
最终 [debug](<target/logs/r43-exploration/native-final.txt>) 为 **31/0、1 ignored**（原 ignored 未改）。
覆盖全部 **530 Hall×两种手性=1,060** 个重选基、非零原点、含心/螺旋/滑移、真实 Cartesian
与单位坐标两类入口、完整有色群及错误输入。逐向核验全部 Seitz 操作和整格生成元，不只看标签；
[独立运行记录](<target/logs/r43-exploration/all-hall.txt>)有 1,052 个非零原点。

同一 [报告器](<target/r41-extension-inventory.rs>) 分别链接保留的 R42 库和新库，逐个返回见证
重验原始 M 和全格；旧库输出也与 R42 冻结前报告逐字节相同。
[A/B](<target/logs/r43-exploration/extension-ab.txt>)：**11,539 个旧首-H 成功记录全部保留，新增29**，
64 条报告变化；统计为 **[16,721,12,5,141,11,568,0,0]**，候选未决 **114→0**。
不是新增29条总覆盖：它们早已被其它候选/路线覆盖。初次公开回归的 **7/2** 仅为已修复
SG91 和旧钉值的断言过时；真实 A/B 后才升级断言，最终 [debug](<target/logs/r43-accepted/extensions-debug.txt>)
**9/0 +8/0**，census debug **20/0**，严格 clippy 通过。

未删掉失败语义：[公开回归](<tests/magnetic_antitranslation_bridge.rs>) 将 SG91 R1 记录4的
primitive 基右乘 U=[[1,0,256],[-1,0,-257],[2,1,511]]，原 exact 见证仍成立；隔离子进程
固定既有默认 1,000 次预算，新搜索有成功见证且 α=(½,½,0) 仍报 MagneticReferenceGroupFailed。
[实际混合结果](<target/logs/r43-exploration/mixed-bound.txt>)为8个条目与1个未决。
最初把全进程预算设为1的诊断在 H 准备阶段失败，不能当作有效候选证据；没有采用它。
普查测试另断言恢复的 SG20/203 不产生新未决、已有诊断不被成功清空。约化仍是有界浮点搜索，
不是任意病态基的完备算法；未决不证明无解，原始 M 的 exact 验收未放宽。

冻结 [完整电池](<target/logs/r43-accepted/battery/summary.txt>) **967 passed /0 failed**（963+4），
69 测试壳、73/73 池作业、16/16 条腿 exit0；[独立审计](<target/logs/r43-accepted/battery-audit.json>)
核验每个退出码及三份 ordinary TSV 的旧行数/SHA/4==8，全部不变。
**248 个输入哈希在全部验收前后相同**，验收脚本也单独钉住；本账本随后才更新。
电池 **570s**（构建234s、example发现46s），与低优先级 Γ/debug 重叠，不作性能 A/B。

最终 Γ [8线程](<target/logs/r43-accepted/gamma-8.txt>) **514.5s** /
[4线程](<target/logs/r43-accepted/gamma-4.txt>) **108.1s**：**150,100/150,100** 探针成功，
输入/分导/重建/anchor/格审计错误均0。两份 **151,068 行 TSV** 逐字节相同，也等于探索及
R42 接受版，SHA仍 `3470bec578c886fed2e270dcfd687b36565f2370d5ec4ba3d8c31a9568d06bc2`。
[逐行比较](<target/logs/r43-accepted/compare-r42.txt>)确认所有旧成功每字段不变，无新增成功行。
fixed仍 **16,591**，缺口仍 **130**（116族内无成员+14非exact），字面格障碍56；
H/primitive/反平移/点扩张计数仍为7,030/587/837/167，反平移未决 **6→0**，点扩张仍0。

**按用户要求在本轮验收和本地提交后暂停，等待检查，不自动启动下一轮。**
项目整体仍未完成：一般 B/C、复源/高维、非 Γ/full-star、spinor、130条几何缺口与
setting/OP-stabilizer 契约仍在。长期目标应标记暂停而不是完成；未删除其它项目、未 push。
以下为各轮历史。

### 最新共享选轴修复（R42，2026-10-23；基线 `a28dece`）

已修复 [pointgroup](<src/pointgroup.rs>) 的单斜 norm²<8 隐性截断，以及各选轴分支失败
被丢弃后仍返回 Some 的问题。完整搜索**原有 73 轴目录**，确认主轴存在、多轴分支收齐
三个轴，传播层平面检查失败，拒绝奇异基；不扩目录、不新增猜测 map、依赖或求解器。
SG20 T1 的 R=[[3,−1,1],[4,−2,1],[−4,1,−2]] 需要目录中 norm²=11 的轴，
现在普通识别为 **SG5**，带半格反平移的磁辅助群为 **UNI23**。

新增 **5 项模块回归**：原失败前实跑 1 passed /4 failed，修复后 5/0；覆盖主轴/横轴
缺失、C2/D2/C3/C4/立方及层平面控制、530 Hall 的整非奇异点群帧。
该 SG20 见证的 168 个 binary unimodular 重选基，以独立整数特征空间对照得到
**138 个有效帧、30 个目录不足的 None**，不是 168 个都可重新识别，也不承诺任意重选基完备。
[前](<target/logs/r42-exploration/axis-before.txt>)/[后](<target/logs/r42-exploration/axis-final.txt>)保留。

[公开反平移回归](<tests/magnetic_antitranslation_bridge.rs>)升级原 SG20 失败为 exact 正例，
另以 SG91 R1 零基记录 4 保留“有见证仍有其它候选未决”的控制。
同一[逐记录程序](<target/r41-extension-inventory.rs>)与 R41 输出的[对照](<target/logs/r42-exploration/compare-r41.txt>)：
全部 **11,525 条旧成功记录保留**，新增 14 条首个 H 行见证；统计变为
**[16,721,12,5,170,11,539,0,114]**。14 条报告变化；ReferenceGroupFailed **126→114**，
UniMatchFailed **4→0**。114 是候选数，分布在 64 条记录（35 有见证、29 空），不是无解数。
最终反平移 debug **9/0**，点扩张 debug **8/0** 且其全表统计未变；严格 debug clippy 通过。

Γ fixed **16,581→16,591，新增 10**（SG36 两条、SG63/64 各四条），均由反平移路线找回；
该路线计数 **827→837**，H/primitive/点扩张仍为 7,030/587/167。
剩余 **130** =116 条 R24 族内无成员 +14 条非 exact，字面格障碍仍 56；候选未决 **22→6**。
**150,100/150,100** 受限 Γ 探针成功（新增 144），输入/分导/重建/anchor/格审计错误均 0。
[逐行比较](<target/logs/r42-accepted-v2/compare-r41.txt>)确认 149,956 个旧成功全部保留，
其中 **149,948 行每字段不变**；SG20 T1 /UNI23 的 8 行因新增候选选中了另一 map/origin，
4 行 GM3/GM4 源的目标 GM1/GM2 交换。这**不是同一嵌入的 gauge 改名**：两种嵌入可以把
H 放在母群不同位置。新旧明确 map 均重验全格/原始 M，并在 **48 个源/η/双标签/嵌入调用**
中逐操作验证非平凡字符和复向量重建。旧 map 仍可显式调用；自动几何选择不保证 OP stabilizer。
初版扩展该回归误纳入 SG3/4 的 spinor 标签而得到 NotApplicable，已明确按其非 spinor 域筛选，
不是声称支持 spinor。解释见[桥接](<docs/magnetic-unitary-bridge.md>)与[普查](<docs/magnetic-gamma-census.md>)。

**首轮冻结不合格**：[电池](<target/logs/r42-accepted/battery/summary.txt>)为 **962/1**，
唯一失败是 census 单测仍期待已修复的 SG20 未决；driver 仍 exit 0，独立审计正确拒绝它。
[该回归](<examples/magnetic_gamma_subduction_census.rs>)现同时断言 SG20 已恢复、SG203 W1
记录 6 的真实未决仍与成功并存，debug census **20/0**。没有删除诊断或降低 gate。
最终重新冻结的 [v2 电池](<target/logs/r42-accepted-v2/battery/summary.txt>) **963 passed /0 failed**
（958+5），69 测试壳、73/73 池作业、16/16 条腿 exit 0；[独立审计](<target/logs/r42-accepted-v2/battery-audit.json>)
逐项核验退出码及三份 ordinary TSV 的旧行数/SHA/4==8，均不变。
**248 个输入哈希在最终全部验收前后相同**，本账本随后才更新；格式与 diff 检查通过。
电池 **404 s**（热构建，example 发现 34 s），与 Γ 重叠，不作性能 A/B。

最终 Γ [8 线程](<target/logs/r42-accepted-v2/gamma-8.txt>) **311.2 s** /
[4 线程](<target/logs/r42-accepted-v2/gamma-4.txt>) **169.2 s**，低优先级且与电池重叠。
**151,068 数据行、968 未执行行**；两份 TSV 逐字节相同，也等于首次探索及首轮冻结输出，
SHA `3470bec578c886fed2e270dcfd687b36565f2370d5ec4ba3d8c31a9568d06bc2`。
不是与 R41 整表相同；上述 152 行实际变化全部有独立比较与重建控制。

**下一步只诊断，未接生产**：[SG91 R1](<target/r43-reference-probe.rs>)的剩余候选
α=(0,½,½) 中 XSG 已成功，FSG primitive 旋转为 [[−1,0,0],[0,−3,−8],[0,1,3]]。
[目录检查](<target/logs/r42-exploration/next-axis-audit.json>)证实只有一个负特征轴；
第二个可取 (0,−4,1)，不在目录，当前诚实返回 None。已有 **Delaunay reducer** 的
[独立控制](<target/logs/r42-exploration/next-reduction-control.txt>)无需新求解器便让该 FSG
识别为 SG5/Hall9；等价 binary U86 的完整磁识别也为 UNI23/Hall9。
下一轮优先追踪已有约化和坐标还原，而非扩轴表或直接写新 eigenspace solver；
Cartesian bravais lattice 必须转换回坐标基（Q=U L_reduced⁻¹ L_conventional），不能混用。
这还不是原候选经生产桥接的新增见证，SG91 本来也有其它见证，不预报覆盖收益。
一般 B/C、复源/高维、非 Γ/full-star、spinor、130 条几何缺口及 setting/OP 契约仍未完成。
未删除项目、未 push；以下均为各轮历史。

### 最新共享定心修复（R41，2026-10-23；基线 `932b1b7`）

已修复 [`get_base_center`](<src/spacegroup.rs#L753>) 的坐标行启发式。
对 primitive→conventional 列矩阵 T，det=±2 时完整格商 T⁻¹Z³/Z³ 的唯一非零类为 v/2，
精确解 **T v=0 mod 2** 得到 A/B/C/I；左乘整数 unimodular 变换不改变该核。
单轴半平移不再静默报告 Primitive，而是 Error；既有 A/B/I→C 校正与指数 1/3/4 分支不变。
只改这个共享生产函数，无新 API、依赖、候选 map 族或 setting 搜索。
逐元素先取奇偶，内层不会因 i32 MAX/MIN 的 abs/求和溢出；不是整个 native 算术无界安全的承诺。

[前](<target/logs/r41-exploration/centering-before.txt>)/[后](<target/logs/r41-exploration/centering-after.txt>)
对照确认：R40 的普通 SG3 误判与磁未决，在同一合法 invariant 度量下变为 **SG5 /UNI22**，
与显式 unimodular 等价输入一致。新增 **3 项模块回归**：全部 3,792 个小整数 det±2
矩阵的有理逆格商独立对照；四种心型 ×168 个二进制 unimodular 重选基及校正、极值、
非 primitive 轴拒绝；普通/磁公开识别的两帧控制。最终 debug 模块过滤 **27/0、1 ignored**
（原有 ignored 未改）。[点扩张回归](<tests/magnetic_point_extension_bridge.rs>)从 132/36
升级为 **168/0**，全部同时重验旧 map 与新提议；不再接受这 36 个已修复的失败。

保留 R40 冻结电池生成的旧 release 库（[哈希](<target/logs/r41-exploration/baseline-library.sha256>)），
同一[逐记录程序](<target/r41-extension-inventory.rs>)分别链接新旧库，完整回验每个返回见证。
[A/B](<target/logs/r41-exploration/extension-ab.txt>)证明 **11,524 条旧反平移成功记录全保留**；
新增首个 H 行见证仅 **SG229 N1+ 零基记录 10 /UNI70**，有 8 个 map/origin 条目。
全表首个 H 行统计变为 **[16,721,12,5,184,11,525,0,130]**；18 条报告变化。
候选未决 **150→130**，细分为 ReferenceGroupFailed **122→126**、UniMatchFailed **28→4**；
不能把类别变化或净减少 20 说成全部失败已解决。首次公开套件的[失败](<target/logs/r41-exploration/extensions-debug-first.txt>)
仅为旧统计钉值不符，先完成真实新旧 A/B 再更新；最终[两套 debug](<target/logs/r41-exploration/extensions-debug-final.txt>)
**9/0 +8/0**，严格 debug clippy 通过。详细证明/边界见[桥接说明](<docs/magnetic-unitary-bridge.md>)。

冻结[电池](<target/logs/r41-accepted/battery/summary.txt>) **958 passed /0 failed**（955+3），
69 个测试壳、73/73 池作业、16/16 条腿 exit 0；[独立审计](<target/logs/r41-accepted/battery-audit.json>)
逐项复算并核验三份 ordinary TSV 的行数、旧 SHA 与 4==8，全部不变。
**248 个输入哈希验收前后相同**，本账本在核验后才更新。格式/diff 检查通过。
电池 **791 s**（构建 316 + example 发现 84 s），与 Γ 和只写 target 的下一缺陷诊断重叠，
不作性能 A/B。

冻结 Γ [8 线程](<target/logs/r41-accepted/gamma-8.txt>) **457.0 s** /
[4 线程](<target/logs/r41-accepted/gamma-4.txt>) **308.6 s**（低优先级且与电池重叠），
**149,956/149,956** 成功，输入/分导/重建/anchor/格审计错误均 0。
完整 **151,068 行**不仅 4==8，也逐字节等于 R40 和首次探索输出，SHA 仍
`d69e01caee2d5e1ee7cba27f5ce1974c2de8a0d5e07bbe9c27449eb35fa2c8ca`。
fixed **16,581**、缺口 **140**（126 族内无成员 +14 非 exact）、字面障碍 **56** 与所有
路线选择/计数不变；本轮**不增加 census fixed 数**。反平移候选未决 **39→22**，点扩张仍 0。

**下一步已定位，但未计生产修复**：[SG20 T1 诊断](<target/r42-reference-probe.rs>)的合法
辅助群仍报 ReferenceGroupFailed；普通 XSG 在单位/真实度量下均失败，显式 unimodular
U=[[1,0,1],[0,1,0],[1,0,0]] 后却识别为 **UNI23 /Hall9**。
[输出](<target/logs/r41-exploration/next-reference.txt>)指出 R=[[3,−1,1],[4,−2,1],[−4,1,−2]]
得到不合法 conventional 轴；[已有轴目录的独立检查](<target/logs/r41-exploration/next-axis-audit.json>)
只有一个负特征轴 norm²<8，另两个**已经在目录中**的独立轴 norm²=11。
[`laue2m`](<src/pointgroup.rs#L561>) 的硬编码 min_norm=8 把它们排除；
[`get_axes`](<src/pointgroup.rs#L514>) 又丢弃各分支的 bool，公开接口仍以未初始化完的轴返回 Some。
额外合法 R=[[-1,8,0],[0,1,0],[0,0,−1]] 的正特征轴超出目录时甚至返回 **Some(奇异 frame)**。
下一轮应修共享选轴上限/失败传播，并检查 unique axis 确实找到，不能只传播最后一个 bool。
不要扩充猜测矩阵表或改冻结输入。当前 SG20 记录已由其它路线成功，不预报新增覆盖。
一般 B/C、复源/高维、非 Γ/full-star、spinor、140 条几何缺口和 setting/OP 契约仍未完成。
未删除项目、未 push；以下数字保留为各轮历史。

### 最新分级点扩张（R40，2026-10-23；基线 `62d167d`）

已交付 [`embed_via_point_extensions`](<src/irrep/magnetic_embedding/point_extension.rs>)：
在记录 primitive 坐标内枚举**全部保格母群旋转** a，以 a∉H、a²∈H、aH=Ha 精确筛出
Type-III 分级点扩张 H∪aH，按陪集去重；不是猜测小矩阵。源/目标都置零平移但保留
分级，度量使用**整个**分级点群。复用 R39 的辅助群验证、度量与有理帧，再用原始 M
重验 **A=B D_t⁻¹ D_s C⁻¹** 的全格、全部共同原点分支和所有原始平移。
`PointExtensionSearch` 分开保存 exact 见证与含原始错误的 `unresolved`；准备错误
`PointExtensionUnavailable` 和新 kind `PointExtension` 需更新下游穷尽 match。
[接口边界](<docs/magnetic-unitary-bridge.md>)不承诺完整 normalizer/setting 或 OP stabilizer。

普查仅在全部旧路线（含 R39）失败后使用。**fixed 16,414 → 16,581，新增 167**，
按旧原因是 84 条 R24 族内无成员 +83 条非 exact；新增 **1,178** 个成功源/η 行。
剩余 **140**（126 族内无成员 +14 非 exact），为 117 Type IV +23 Type III；
56 条字面格障碍不变，另 84 条无该证书。原 H/primitive/反平移计数仍为
7,030 /587 /827。新路线候选未决 0，但 R39 的 **39 次候选未决仍完整保留**。

新增[公开回归](<tests/magnetic_point_extension_bridge.rs>) **8 项**、模块 **1 项**、census
**1 项**：SG79/87/88 含心正例、SG88 非零原点、SG4 原始 anti screw 不可被辅助群替代、
身份/元数据/算术/不适用域、16 个 source/η/标签的逐操作复向量重建，以及完整有色乘法表
对照陪集条件（含四阶 anti 生成元）。单独全表各取**首个 H 号匹配普通行**得到
[16,721,12,13,837,2,872,0,0]，依次为总数/无 H/空/有见证/准备失败/候选未决；
**2,872 不是新增数**。两条公开 extension debug 套件 **9/0 +8/0**、新模块 1/0、census
20/0 与严格 debug clippy 均通过。

**更正初稿测试假设**：高层方向应从记录读取，不能硬编码 P1。SG79 的 168 种 binary
unimodular 重选基并非全部能重新识别；实测 **132 成功 +36 个具名未决**，静默空结果 0。
同一个原始 exact map 在**全部 168 种**下都重新通过全格和原始操作检查，所以这些未决
不是无解。常驻回归保存 `MagneticUniMatchFailed` 和陪集旋转；不是删除失败样本。
[首次失败日志](<target/logs/r40-exploration/bridge-debug.txt>)与[独立重选基走查](<target/logs/r40-exploration/rebase-diagnostic.txt>)保留，
不作为全绿证据；最终 debug 证据为 [extensions-debug-final](<target/logs/r40-exploration/extensions-debug-final.txt>)。

冻结[电池](<target/logs/r40-accepted/battery/summary.txt>) **955 passed /0 failed**（945+10），
69 个测试壳、73/73 池作业、16/16 条腿 exit 0；[独立审计](<target/logs/r40-accepted/battery-audit.json>)
逐项核验退出码、测试数、三份 ordinary TSV 的行数/钉住 SHA/4==8，全部不变。
**248 个输入哈希在全部验收前后相同**；本账本在核验后才更新。格式与 diff 检查通过。
电池 786 s（构建 324 + example 发现 72 s）；与 Γ 及只写 target 的定心诊断并发，
**不是性能 A/B**。

同一冻结树 Γ [8 线程](<target/logs/r40-accepted/gamma-8.txt>) **360.5 s**、
[4 线程](<target/logs/r40-accepted/gamma-4.txt>) **390.3 s**（低优先级，与电池重叠）：
**149,956/149,956** 探针成功，输入/分导/重建/anchor/格审计错误均 0。
151,068 数据行逐字节相同，1,112 行未执行，SHA
`d69e01caee2d5e1ee7cba27f5ce1974c2de8a0d5e07bbe9c27449eb35fa2c8ca`；
[旧版逐行比较](<target/logs/r40-accepted/compare-r39.txt>)证明 **148,778 个旧成功行每字段不变**，
仅 1,178 行从未固定变为成功；首次探索输出也与冻结输出完全相同。

**下一步已定位真实定心缺陷，尚未修复**：[最小复现](<target/r41-centering-probe.rs>)
在合法的 invariant 度量下，普通识别把 C2 错认成 SG3，磁识别返回上述未决；经显式
unimodular 变换 V=[[1,0,0],[0,1,0],[1,1,1]] 后同一群却得到 **SG5 /UNI22**。
[输出](<target/logs/r40-exploration/next-centering.txt>)的 primitive→conventional 矩阵
T=[[0,−1,1],[0,−1,−1],[1,2,0]]，det=2；T(0,½,½) 为整矢，所以应为 A 心。
共享 [`get_base_center`](<src/spacegroup.rs#L753>) 仅找单位坐标行的旧启发式漏掉它，
并退回 Primitive；普通和磁 fallback 都受影响。可用 det=2 时唯一非零模二核确定心矢，
无需新求解器。[独立有理逆走查](<target/logs/r40-exploration/next-centering-parity.txt>)核对
全部 3,792 个条目在 {−1,0,1}、det=±2 的矩阵：模二法全部等于真实格商，旧启发式漏掉
1,728 个。**这些只是 target 诊断，不计生产修复**；下一轮从共享根因修复并全量复验。
一般 B/C、复源/高维、非 Γ/full-star、spinor、140 条几何缺口与 setting/OP 契约仍未完成。
未删除任何项目、未 push。以下 R39 等数字保留为历史。

### 最新反幺正平移桥接（R39，2026-10-23；基线 `a67c26e`）

已交付 [`embed_via_antitranslations`](<src/irrep/magnetic_embedding/antitranslation.rs>)。
以普通 H 嵌入的**旋转子群**而非其周期，在源/记录 primitive 胞中构造去掉 H 平移的
辅助群，保留反幺正平移；目标枚举 (½L)/L 的七个非零类，只保留母格内、H 模 L 固定的类。
成对无 Hall 限制的识别提议 **A=B D_t⁻¹ D_s C⁻¹**，随后用**原始 M**重验完整格、全部
共同原点分支与所有操作。非 symmorphic H 也可使用，螺旋/滑移条件没有从验收中删掉。
没有新求解器、依赖、数据表或猜测小矩阵族；旧 R24/R36/R37 选择顺序完整保留。

结果 `AntitranslationSearch` 分开返回 exact `embeddings` 与逐候选 `unresolved`；
后者保存半格平移和 `SymError`，即使其它 H 点子群成功也保留。准备/精确算术失败仍是错误，
空结果不否证其它 map；不适用的 Type I/II/III 不冒充已搜索。新增 `EmbeddingKind::Antitranslation`
与 `AntitranslationBridgeUnavailable`，下游穷尽 match 需更新。见[接口与边界](<docs/magnetic-unitary-bridge.md>)。

**fixed 15,587 → 16,414，新增 827**，全部为原先缺口的 Type IV；按旧原因是 754 条 R24
族内无成员 +73 条非 exact。新增 7,844 个成功源/η 行。剩余 **307**（210 族内无成员 +97
非 exact），其中 56 条字面格障碍、251 条无此证书；按类型为 117 Type IV +190 Type III。
原 H 桥接 7,030 与 primitive 587 不变。普查额外记录 **39 次候选识别未决**，其中 29 次
发生在已经由其它候选找回的记录上；这是候选次数，不是记录数，也不计作不存在性证明。

新增[公开回归](<tests/magnetic_antitranslation_bridge.rs>) **9 项**、模块 **2 项**、census
**2 项**：primitive/含心/非 symmorphic 正例、168 个 unimodular 重选基、原始 screw
不能替换成辅助群、完整原点分支、身份/算术/范围负例、保留识别失败、16 个高层 source/η/标签
逐操作复向量重建。单独全表对每条取**首个 H 号匹配普通行**得到
[16,721, 12, 5,185, 11,524, 0, 150]，依次为总数/无 H 行/空结果/有见证/准备失败/候选未决；
**11,524 不是新增数**，也不是其它 H 方向的穷尽结果。

冻结[电池](<target/logs/r39-accepted/battery/summary.txt>) **945 passed / 0 failed**（932+13），
68 个测试壳、72/72 池作业、16/16 条腿全部 exit 0；[独立审计](<target/logs/r39-accepted/battery-audit.json>)
逐项复算退出码、测试数、三份 ordinary TSV 的行数/钉住 SHA/4==8，全部不变。
**246 个输入哈希在电池和 Γ 验收前后相同**；本账本仅在核验后更新。
定向 debug 9+2+19 项、严格 debug/release clippy、格式与 diff 也通过。
电池 675 s（构建 230 + example 发现 62 s），与后半段 Γ 及只写 target 的小诊断有重叠，
不作性能 A/B。

同一冻结树的 Γ [8 线程](<target/logs/r39-accepted/gamma-8.txt>) **208.1 s**（与电池重叠）、
[4 线程](<target/logs/r39-accepted/gamma-4.txt>) **106.6 s**：**148,778/148,778** 成功，
输入/分导/重建/anchor/格审计错误均 0；另列的候选识别未决不是 0。
151,068 数据行逐字节相同，2,290 行保持未执行，SHA
`4a1ed5d84a2ac8bdb5c4a128eb8bcf903ce862d65681db836b23448aec3d93c9`；
[逐行旧版比较](<target/logs/r39-accepted/compare-r38.txt>)证明 **140,934 个旧成功行每字段不变**，
仅新增 7,844 成功行；首次探索输出也与冻结输出完全相同。

**仍未完成 / 下一步**：307 条缺口与一般 B/C、复源/高维、非 Γ/full-star、spinor、
setting/OP-stabilizer 契约仍未完成。下一条[仅 target 的实验](<target/r40-point-extension-probe.rs>)
已枚举保格母群点扩张 H∪aH，使用成对零平移辅助群并重验原始 M，在 190 条 Type III 中
找到 **167 条** exact 见证（H=SG1 的 123 条、H=SG2 的 44 条）；两个 η 的
[334 次高层调用](<target/logs/r39-exploration/next-point-extensions-high-level.txt>)均通过。
**尚未接入生产，不计新增覆盖**；应先复用现有辅助群组件并完善域、失败保留与回归，再验收。
无删除、无 push。以下 R38 等数字保留为历史。

### 最新字面记录格障碍（R38，2026-10-23；基线 `f604cca`）

已交付 [`record_lattice_obstruction`](src/irrep/magnetic_embedding.rs)，不再把所有缺口都
当成“还没猜到 map”。复用 R37 的数据库、群公理和完整源格 C 校验；若 exact A 存在，
则 U=B⁻¹AC∈GL(3,Z)，源与母群的格内旋转必须整数共轭，故 trace、determinant 与
rank(R−I mod 2) 一致。枚举**全部母群旋转**后若缺少某个源秩，就排除对此字面记录格的
**所有 exact map**，不是仅 R24 族。返回 None 不证明存在；来源、算术或容量失败仍是错误。
没有新增 map 候选族、依赖或数据表；R37 仅抽取其原有源格校验以共用。

全 **16,721** 条有 **56 条**字面格障碍，母群在 SG3–15。例如 SG3 A1/P1 UNI11 的
源/可用母群模二秩为 0/1，D1/P1 UNI24 为 1/0。A1 的普通 H 校准后格也不等于磁记录
按当前规则解释的原始格：上一轮“有同格 H 行”的元数据统计不能代替实际周期校验。
这些证书**不否证其它 cell/axis convention，也不否证不同周期的包含**；A1 在 A=2I、
零 shift 下的两 Γ 源 × 两 η 高层 ContainmentOnly 分导仍全部成功，RequireExact 拒绝。
详细证明与边界见[接口说明](docs/magnetic-unitary-bridge.md)。

新增[公开回归](tests/magnetic_lattice_obstruction.rs) **9 项**、模块 **2 项**、census
**3 项**：完整 GL(3,F₂) 的 168 个矩阵直接检验共轭方程；168 个整数 unimodular 重选基；
512 个二进制矩阵的独立行空间计数；MAX/MIN、非保格旋转、缺谱、错来源和奇异格控制。
普查的独立审计在固定见证之后运行；任何证书/正见证冲突或计算错误都会使 gate 失败，
既不反过来改选择，也不改 TSV 状态。新计数为 `records_literal_lattice_obstructed`，
审计错误为 `lattice_obstruction_errors`。

冻结[电池](target/logs/r38-accepted/battery/summary.txt)：**932 passed / 0 failed**
（918+14），67 个测试壳、71/71 池作业、16/16 条腿全部 exit 0；另用
[独立汇总](target/logs/r38-accepted/battery-audit.json)复算退出码与测试总数。
三份 ordinary TSV 的行数、钉住 SHA 和 4==8 不变。**244 个工作区输入哈希前后相同**；
本账本在验收后才更新。定向 debug 9+2+17 项、严格 debug/release clippy、格式与 diff
均通过。电池 **631 s**（构建 244 + example 发现 68 s）；期间运行了只写 target 的小诊断，
不作性能 A/B。

同一冻结树的完整 Γ gate：[8 线程](target/logs/r38-accepted/gamma-8.txt) **87.6 s**、
[4 线程](target/logs/r38-accepted/gamma-4.txt) **104.7 s**。fixed 仍 **15,587**，
**140,934/140,934** 探针成功，输入/分导/重建/anchor 失败与新格审计错误全部 0。
**151,068 条 TSV 数据行整体逐字节等于 R37**，不只是保留旧成功行；4/8 线程也相同，
SHA 仍 `45aaacfc04621b5138e90c409c374fde6a785edd7c4e8b4857856992b903e92c`。
未固定仍 1,134（R24 原因 964 族内无成员 +170 非 exact），其中 56 条由新证书解释，
另 **1,078** 条没有本轮证书；新证书并未修改 R24 的认证范围。

**仍未完成 / 下一步**：56 条需核对官方格约定；其它缺口需实际的点格/反幺正扩张，
而不是重用一个提前返回 identity 的 H→H setting 查找器。UNI3/7 在剩余记录中均为 0，
所以“仅平移/反演的 Type-IV 专用路线”不会增加当前覆盖，未实现。
[单点实验](target/r39-symmorphic-extension-probe.rs)已将 SG3 B1 的保格母群旋转放入记录
primitive 胞，添入允许的二阶反幺正平移，再由现有磁群识别器提议变换；得到
A=diag(−2,−1,1)，零 shift 的 exact 见证及全部四个原点分支，两个 Γ 源 × 两 η
[高层调用也通过](target/logs/r38-extension/sg3-b1-virtual-extension.txt)。**这只是一个未接入
生产的实验，不计新增 fixed 或全表覆盖**；应先测量其适用性，特别是非 symmorphic H，
并保留浮点只提议、全源格与磁操作 exact 回验的边界。一般 B/C、复源/高维、非 Γ/full-star、
spinor 和 OP stabilizer 契约仍未完成。未删除项目、未 push；以下 R37 等统计保留为历史。

### 最新完整源格归一化（R37，2026-10-23；基线 `114fc90`）

已交付 [`embed_via_primitive_lattices`](src/irrep/magnetic_embedding.rs)：以记录 primitive
基矢的列矩阵 B 和磁参考胞 primitive 列矩阵 C 构造 **A = B C⁻¹**，修正不能把磁群
conventional 坐标直接当成 primitive 坐标的问题。先重验数据库/群公理与 **L_M = C Z³**
双向相等，再复用与 R36 共用的 exact 格、完整联立原点与全磁操作回验路径。源参考格约定
对 **1,651/1,651 UNI** 全部成立；不把这个数冒充嵌入覆盖。新增 `PrimitiveLattice` 和
`PrimitiveBridgeUnavailable` 两个 enum variant，需更新穷尽 match；错误不转为空集。
不改 R24 候选族、求解器或数据，不枚举新的小矩阵族，不接入旧 WIP。

[普查](examples/magnetic_gamma_subduction_census.rs)完整保留 R24 与 R36 已选见证；
其后先尝试 primitive 归一化，再尝试同母群/凝聚 irrep 的其它普通方向，只接纳 H 号相同、
记录 primitive 格双向相等的候选并完整回验。选择不读取源、η 或分导结果；方向标签不同
不代表 OP 向量等价。[接口边界](docs/magnetic-unitary-bridge.md)仍只保证 grey 母群包含
与记录格相等，不保证 OP stabilizer、唯一 setting 或一般嵌入分类。

**fixed 记录 14,650 → 15,587，新增 937**：587 条选 primitive 路线，350 条选其它 H
方向；原 H 路线合计计数 6,680 → 7,030。按旧失败原因分为 **852 条族内无成员 + 85 条
非 exact**。primitive 路线单独全表有 **11,766/16,721** 条见证，不是新增数；R36 同名
H 路线的 [16,721, 1,482, 16, 2,317, 12,906] 钉值未变。新增
[公开回归](tests/magnetic_primitive_bridge.rs) **9 项**与 census 回归 **3 项**：含心源格、
必要非零原点、空结果不否证其它 map、身份/数据/元数据、缩放、算术上限；16 个高层
Γ 源/η/标签调用逐类检验非平凡作用和复向量重建。其它方向的同格判断另有同体积但异格、
单向包含、奇异矩阵控制；两条旧路线与新路线的优先级及计数合并均有回归。

最终冻结 [summary](target/logs/r37-accepted/battery/summary.txt)：**918 passed / 0 failed**
（906 + 9 + 3）、66 个测试壳、70/70 池作业、16/16 条腿全部 exit 0；三份 ordinary TSV 的
42,074 / 80,294 / 11,010 行、既有 SHA 与 4==8 均不变。**243 个工作区输入哈希前后相同**；
账本在核验后更新。定向 debug 的 9+9+14 项、严格 debug/release clippy、格式与 diff 均通过。
电池 690 s（构建 249 + example 发现 75 s），不作性能 A/B。

同一冻结树的完整 230 SG Γ census：[8 线程](target/logs/r37-accepted/gamma-8.txt)
**103.5 s** / [4 线程](target/logs/r37-accepted/gamma-4.txt) **115.2 s**，gate 均 exit 0；
**70,467 个合格 fixed pair × 两 η = 140,934 次全部成功**，输入/分导/重建失败与 anchor
violation 全 0。151,068 数据行逐字节相同，SHA
`45aaacfc04621b5138e90c409c374fde6a785edd7c4e8b4857856992b903e92c`。
[与 R36 比较](target/logs/r37-accepted/compare-r36.txt)：**134,264 个旧成功行每字段完全
相同，新增成功 6,670 行**；首次探索输出也与冻结输出一致。

**仍未完成**：1,134 条记录无 fixed exact 见证（964 族内无成员 + 170 非 exact），保留
10,134 个未执行 TSV 行；未决/记录错误 0，不是一般无解证明。源域外仍有 333 高维与
746 spinor Γ 源；一般 B/C、复源/高维、非 Γ/full-star/spinor 与 OP stabilizer 契约未完成。
[后续元数据对照](target/logs/r37-gap/remaining-metadata.txt)：剩余记录为 944 Type IV、190
Type III，H 点群阶 1/2/4 分别为 123/687/324；全部有同 irrep 的 H 号匹配普通行，1,110
条有同格候选，余 24 条在母群旋转下有同格候选。**这只是候选元数据，不是新增嵌入见证**；
下一步检查实际 H 周期、反幺正扩张与可复用的识别/坐标变换。未删除项目、未 push。
以下 R36/R35 的覆盖数字保留为历史。

### 最新精确磁嵌入桥接（R36，2026-10-23；基线 `7a735d5`）

已将现成的普通 H 嵌入与 M→H data-Hall 线性变换组合为候选 **A = T Q**，交付公开
[`embed_via_unitary_subgroup`](src/irrep/magnetic_embedding.rs)。浮点 Q 只提供候选，不作证明：
检查 UNI/母群/H 身份、磁数据库 provenance 与群公理，再精确检查完整格双向相等，复用
R24 联立同余求解器重算全部磁类的共同原点，逐个原点分支重验完整包含。
不复用普通/浮点原点，不改 R24 求解器或五种候选 map 族，不增加数据表、依赖或新求解器。
新增 `EmbeddingKind::UnitarySubgroup` 与 `GeometryError::UnitaryBridgeUnavailable`，
下游穷尽 match 需补分支；空列表只拒绝此派生 map，计算失败仍为错误，不证伪其它设置。
[接口、证据与边界](docs/magnetic-unitary-bridge.md)明确：不证明特定 OP 向量的 stabilizer、
不保证唯一 setting，不增加任何表示/相位输运的适用域。

[受限 Γ census](examples/magnetic_gamma_subduction_census.rs)完整保留先前选出的每个 R24
exact 见证，只在缺口上尝试同凝聚 irrep/方向的普通 H 桥接；选择不读取源、η 或分导结果。
**16,721 条记录的 fixed exact 见证从 7,970 增至 14,650，新增 6,680**：其中 6,300 原为
R24 族内无成员，380 原只有非 exact 包含。R24 族内认证本身没有被推翻，更不扩大为一般无解。
桥接单独的常驻全表回归为：12,906 条有见证，2,317 条派生 map 未通过，1,482 条无同名普通
方向，16 条 H 身份不同；**12,906 不是新增记录数**。有些旧见证不能由此桥接得到，故不替换旧路线。

新增 [公开回归](tests/magnetic_unitary_bridge.rs) **9 项**，census 回归 **2 项**：SG3 E1/P1
UNI24 的族外见证；SG17 的非交换组合顺序；SG48/227 的非零原点与含心格；错身份、原始操作换序、
错格、算术超限；SG1 X1 中 H 与格均成立但反幺正平移无法放置的反例；空桥接仍有其它合法 map
的控制。SG3 两个 Γ 源 × 两 η × 两种标签的 8 个高层调用，逐类检验非平凡字符及复向量重建。

最终冻结 [summary](target/logs/r36-accepted/battery/summary.txt)：**906 passed / 0 failed**
（895 + 9 + 2），65 个测试壳、69/69 池作业、16/16 条腿 exit 0；三个普通 TSV 的
42,074 / 80,294 / 11,010 行与既有钉住 SHA 不变，4==8。**242 个输入哈希前后完全相同**；
账本只在核验之后更新。定向 debug 9/0、census example 11/0、严格 debug/release clippy、
格式与 diff 检查均通过。电池 713 s（构建 276 + example 发现 70 s），不作性能 A/B。

同一冻结树的完整 230 SG Γ census：
[8 线程](target/logs/r36-accepted/gamma-8.txt) 84.8 s /
[4 线程](target/logs/r36-accepted/gamma-4.txt) 110.5 s，均 gate exit 0；
**67,132 个合格 fixed pair × 两 η = 134,264 探针全部成功**，输入/分导/重建失败与 anchor
violation 均 0。两份 TSV 的 151,068 数据行逐字节相同，SHA
`4292caa9186f509d006f2f51a13c1938f0d35b86c0f625f41bb04b494b7367c2`。
与 R35 冻结 TSV 的[逐行比较](target/logs/r36-accepted/compare-r35.txt)：**70,374 个旧成功行
每一字段完全相同**，仅将 63,890 个旧未执行行变为成功。不是拿两次新结果冒充旧版 A/B。

**仍未完成**：2,071 条记录没有 fixed exact 见证（1,816 为 R24 族内无成员，255 为该族有
包含但不 exact；另一路也未给见证），对应 16,804 个保留的未执行 TSV 行；未决/记录错误 0。
这不是一般嵌入不存在的证明。Γ 源域外仍有 333 个高维与 746 个 spinor 源行；一般 B/C、
复源/高维、非 Γ/full-star/spinor、一般 setting 与完整 OP stabilizer 契约仍未完成。
下一步继续从现成几何/primitive-lattice/普通 H 记录的 provenance 分析剩余缺口，不靠猜矩阵扩族。
未删除任何项目、未 push；旧 WIP 未接入。以下 R35/R28 的覆盖数字是各自历史版本。

### 最新实一维 Γ 源帧对齐（R35，2026-10-23；基线 `14e9594`）

已亲自复现 SG 48 / `GM1+` / UNI 355 的 `CharacterRowSettingMismatch`，并解决其
**共同原点**问题：源帧到母群帧的见证为 `(1/4,1/4,1/4)`，磁嵌入仍为 `I / 0`。
不是丢掉平移后只配旋转，也不是每个操作各选一个原点。先将 typed row 锚定到生成元数据
指定的 data Hall，检验双方完整平移格（含心矢）双向相等与旋转覆盖，再复用 R24 的
完整联立同余求解器解全部 `(I-R)δ = τ_parent-τ_source mod L_parent`，逐操作重验。
没有新求解器、依赖、数据变更或猜测基变换；算术/容量超限仍返回未决错误。

[输入模型](src/irrep/magnetic_input.rs) 新增只读 `source_origin_shift()`，高层报告的
`scalar_model()` 可直接取得它。它与记录磁嵌入的 `shift()` 是两件事；源/凝聚身份、
两种标签约定、格策略与 η 不变。Γ 下原点变换不添 Bloch 相位，多个合法原点给出相同字符，
所以保存一个经验证的见证，不声称 setting 唯一。详见[输入契约](docs/magnetic-gamma-input.md)。

源帧全表 **980/980 实一维非 spinor Γ 源行**通过：828 个零原点、152 个非零原点，
后者涉及 24 个 SG。这不是 isotropy 记录数，也不是全磁分导覆盖率。新增 **10 项**
常驻测试（5 模块 + 5 [公开回归](tests/magnetic_source_origin.rs)），另将旧 SG48 拒绝
回归升级为对齐成功见证。负例包含每个操作**分别可放置但不存在共同原点**、篡改 typed-row
Seitz provenance、漏源旋转、错心格；正例含独立八分之一网格的 SG48 八个原点、
64 个高层 source/record/η/标签用例的非平凡字符与复向量重建，以及 SG227 含心控制。

最终冻结 [summary](target/logs/r35-accepted/battery/summary.txt)：**895 passed / 0 failed**
（885 + 10），64 个测试壳、68/68 池作业、16/16 条腿 exit 0；三份普通 TSV 的钉住
SHA 与 42,074 / 80,294 / 11,010 行不变，4==8。**240 个输入哈希前后相同**；
本账本在验收后更新。debug 的 5 项 origin 模块、11+5 项公开输入/对齐测试和严格
clippy 也通过；电池 714 s（构建 277 + example 发现 75 s），不作性能 A/B。

另在同一冻结树重跑 **230 SG 的完整受限 Γ census**：
[8 线程](target/logs/r35-accepted/gamma-8.txt) 57.6 s /
[4 线程](target/logs/r35-accepted/gamma-4.txt) 73.3 s，两者 gate exit 0，
**35,187 个已固定嵌入的合格 pair × 两 η = 70,374 探针全部成功**；输入拒绝、
分导失败、重建检查失败、anchor violation 均 0。相较 R28 文档的历史统计，成功数
57,110 → 70,374，输入拒绝 13,264 → 0；旧 R28 TSV 在当前工作区未找到，不声称做过
与旧 TSV 的逐行 A/B。新两份 TSV 自身逐字节相同：151,068 数据行（+1 表头）、
SHA `ce44caf153a577316b3b64b0eea645ed17c5263bfa1b27d9c9d76e466ff72004`。

**仍未完成**：16,721 条记录中只有 7,970 条取得此 census 要求的固定 exact 嵌入；
其余 **8,751** = 8,116 既有候选族内无成员 + 635 有包含候选但不 realising，均未作
输入探针（TSV 中保留 80,694 个未执行行），不是“子群不存在”。源域外另有 333 个
非 spinor 高维 Γ 源与 746 个 spinor Γ 源；矩阵源契约、本轮以外的一般 B/C、
非 Γ/full-star、spinor 分导和一般嵌入/setting 仍未完成。下一步优先核对精确嵌入缺口的
现成几何/provenance 途径，而非再猜一个小矩阵族。未删除项目、未 push；旧 WIP 未接入。

### 最新磁算术修复（R34，2026-10-23；基线 `314e378`）

本人复现并修复了旧格归约的极端 i128 风险：全坐标共分母与未约化分子的乘法在 debug
会 panic，在 release 会回绕。SG 1 的非整格映射被错误接受为 `Ok(())`，`MAX/3` 的
归约曾得到 `1/5` 而非 `1/3`；类平移计算超限又被误报为 `NotInParent`。
最终负例包括 UNI 2 中平方不是格平移的反幺正操作。初稿把 UNI 4 的任意平移反演当作
非法群对照不成立（它仍平方为恒等），现明确作为**合法大数正例**；不引用初稿的错误推论。
前后证据保留在 [release 负例](target/logs/r34-arithmetic/before-release-v2.txt)、
[debug 旧边界](target/logs/r34-arithmetic/before-debug.txt) 与本轮最终验收目录。

[magnetic_embedding](src/irrep/magnetic_embedding.rs) 新增 `canonical_translation_checked`：
逐坐标 checked LCM，先去整数部分再缩放，不溢出的模加减，完整陪集遍历至 65,536 状态。
超限返回具名 `MagneticContractError::ReductionCapacity`；加这个 variant 后，下游穷尽
`match` 需补分支。群分类/公理、磁嵌入、checked 格相等、两条诊断路径与
[完整 shift 求解器](src/irrep/magnetic_embedding/complete_shift.rs) 传播计算失败，
不将其计作非包含证明。几何层的 `Arithmetic` 也表示有界格归约未决；搜索回验失败且
没有见证的候选保持 unsettled。没有改 Rust 数据、依赖、普通算法或接入旧 WIP。

[公开算术回归](tests/magnetic_arithmetic.rs) **13 项**：原负例、合法大数、MAX/MIN
归约、宽模加法、单坐标 LCM 超限、65,536/65,537 状态边界、群验证容量错误、两条诊断
与 scalar 输入错误传播；另以 216 个点逐一对照两个已知有限阶生成元的完整系数积枚举。
最终冻结 [summary](target/logs/r34-accepted/battery/summary.txt)：**885 passed / 0 failed**
（原 872 + 新 13），63 个测试壳、67/67 池作业、16/16 条腿 exit 0；三个普通 TSV 的
42,074 / 80,294 / 11,010 行与既有 SHA 不变，4==8 线程；**239 个输入哈希前后相同**。
[debug 回归](target/logs/r34-accepted/arithmetic-debug.txt) 13/0，附加 Python 格式化 7/0，
格式、diff、严格 debug/release clippy 均通过。电池 701 s（构建 271 + example 发现 69 s），
不是与上一轮热档的性能 A/B；本账本在冻结验收完成后更新。

**边界仍明确**：旧无 Result 的 `canonical_translation` 兼容入口在算术/容量超限时仍会
按文档 panic，应对外部大数输入使用 checked 入口。`Rat::checked_sub` 的 `MIN - MIN`
仍可能因中间取负超限而返回错误，本轮只确保它不再被误判为不包含；不是无限精度承诺。
本轮不增加数学分导覆盖；一般 Γ 的 B/C、复源/高维、非 Γ/full-star/spinor 与一般 setting
仍未完成，ordinary `VERDICT complete` 仍不是项目完成。无删除、无 push。

### 最新工程检查点：用户要求的快照与格式化（2026-10-23）

已按用户顺序完成两个**本地**提交：`d9c29e5` 保存当时全部 10 个未提交文件（含 R31 probe、
R32 Type-C 增量与旧 WIP），随后执行 `cargo fmt` 并提交为 `e8a4ec5`（48 个 Rust 文件）。
没有 push，没有删除文件；磁盘仍余约 65 GiB。旧
[joint_congruence.rs](src/irrep/magnetic_embedding/joint_congruence.rs) 现在已跟踪，但仍未接入生产。
以下历史条目的“未提交/未跟踪”只表示当时状态，不能作为当前 git 状态。

格式化后首轮冻结验收有两条失败：Python setting 表解析器假设一行一个 tuple；官方方向表
生成器未经过 rustfmt。另行检查发现 w 字符表的 Python 校验同样依赖紧凑排版。
本轮修复共享 setting 解析器（标准库 `ast.literal_eval` + 全行结构/整数/分母校验），
三个调用者共用它；三个生产生成器调用当前 Rust 工具链的 `rustfmt --edition 2024`，
w 表校验接受两种排版。不改任何 Rust 表值、表示算法、公开 API 或依赖；不跳过多行条目，
不降低逐字节生成校验。新增 [格式化回归](scripts/test_rustfmt_tables.py) 7 项，覆盖多行行数、
重复/畸形行拒绝、全 15,239 条 setting 往返、三个生成器稳定性与方向数据篡改拒绝。

最终冻结 [summary](target/logs/continuation-format-fixed/battery/summary.txt)：
**872 passed / 0 failed**，62 个测试壳、66/66 池作业、16/16 条腿 exit 0；三 TSV 的
42,074 / 80,294 / 11,010 行及既有 SHA 不变，4==8 线程；238 个输入哈希前后相同。
附加格式化 7 项与 w 数据 4 项通过，`cargo fmt -- --check` 和 `git diff --check` 通过。
电池 349 s，与另一条 Python 验收并发，不作性能 A/B。旧 `chainFast.sh` 的最终 exit 0
**不能**代表全绿；本轮另逐条核对了所有腿及池作业退出码。

扩展 Python 验收：直接 `discover -s scripts` 执行 288 项（271 通过、13 跳过、4 个
包相对导入错误）；改用 `PYTHONPATH=scripts python3 -m unittest scripts.test_derive_iso_irrep_data_hall scripts.test_freeze_iso_irrep_data_hall scripts.test_iso_irrep_data_hall scripts.test_iso_irrep_exact`
补跑 66 项全部通过。合计 **337 通过 / 13 跳过**，不声称最初那条 discovery 命令全绿。
以 `scripts.test_*` 模块身份加载全部 23 个模块另实测得到 350 个测试、导入错误 0。
日志见 [首次 discovery](target/logs/continuation-format-e8a4ec5/python-all-after.txt) 与
[包上下文补跑](target/logs/continuation-format-e8a4ec5/python-package-tests.txt)。本账本在冻结验收后更新。

**仍未完成**：一般 Γ 的 B/C、高维/复源、非 Γ/full-star 磁分导与一般 setting solver；
旧 i128 格归约极端输入边界仍未修复。本轮没有新增数学覆盖，不把 ordinary gate 的
`VERDICT complete` 当成整个项目完成。后续继续从已复现的输入/算术边界与受限 Γ 域推进。

### 最新磁嵌入增量（2026-10-10，第 24 轮；已提交 `9ef75f7`）

第 23 轮 F1 的有限 shift 走查已替换为**联立全部类的精确同余解集**：
`embedding_shift_components` 返回每个离散连通分支的一个代表元及共同连续核的基，不采样连续方向。
全 16,721 行实测找回 **178** 行：无嵌入返回行 **8,294 → 8,116**，其中 **8,116 全部族内认证**，
未决行/残余候选 **0/0**。认证仅针对既有 `{S·B}` 候选 map 族，不是“记录不属于任何子群”的证明。
`entries = 2,490,592` 现在计 **(kind, map, 离散分支)**，`distinct_pairs = 1,364,728`；
不可把它与旧走查的 2,668,100 个采样条目作同口径比较。三个旧筛计数不变，新联立排除 **528**。
两个公开 API 反例（SG 56 UNI 119、SG 89 UNI 111）常驻回归；算术失败保持错误/未决，不作无解认证。
新求解器组件上限 65,536，超限不证伪；旧 `canonical_translation`/`in_lattice` 极端 i128 输入仍可能 panic，
本轮没有声称解决该旧原语边界。旧未跟踪 `joint_congruence.rs` **原样保留且未接入生产**，未移动/忽略。
实现日志见 `target/logs/r24-f1/`；导师冻结源码电池 `target/logs/r24-accepted/summary.txt`
**763 passed / 0 failed**、53/53 池作业与全部尾段 exit 0、三 TSV 哈希不变、248 s，源码及旧 WIP 哈希前后相同。
第 24 轮已按用户要求提交并推送到 `origin/main`：`9ef75f727ffd88d2caf9117333ee61ecd117fa80`。

### 最新 Γ 磁输入契约（2026-10-12，第 25 轮卡 1；基线 `9ef75f7` 上的未提交改动）

已交付 `irrep::magnetic_input::verify_scalar_gamma_input`，**仅输入契约，不是磁分导算法**。
源表示与凝聚记录分别用自己的 CDML/BC 约定解析；输出身份统一为可重新解析的 CDML 标签。
从所选记录派生 geometry/操作集，再验证数据库、群结构与调用者明确提供的 `(map, shift)`。
`ContainmentOnly` 要求已验证的 grey 母群包含；`RequireExact` 另外要求 `A·L_M = L_record`。
新 `realises_record_lattice_checked -> Result<bool, GeometryError>` 重算格判定，不信任外部 flag。
固定实一维、非 spinor、Γ、字符 `±1` 的域：普通母群 `P` 的 grey 扩张为 `P×{1,Θ}`，
调用者选择 `η=±1`，定义 `ρ(p,Θ^t)=χ(p)η^tK^t`，模型记录其在已验证 `φ(M)` 上的限制。
`M` 可 Type I/III/IV，**不要求含纯 Θ**；两种 η 均合法，翻 η 只翻反幺正类。
全对检验 `A(g)[conj(A(h)) if t(g) else A(h)] = A(gh)`；`time_reversal_square()` 是
**母群纯 Θ**的平方：给出 η 时为 `Some(+1)`（Type I 也如此），未给出时为 `None`。
模型字段私有、无外部 action/square 构造入口；保留实际 map/shift、两种身份、格策略及重算判定。

导师独立回归钉住 BC 输出身份往返，以及 **SG 1 的 X1 凝聚记录 / UNI 3 + GM1 源**、
`map=2I` 的 Type IV 见证：两 η 都成功，ContainmentOnly 的 exact flag 为 false，RequireExact 拒绝。
定向回归 11+2 项；最终冻结电池 `target/logs/r25-accepted-v2/summary.txt`：
**776 passed / 0 failed**、51 个测试壳、55/55 池作业、16 条腿全部 exit 0，241 s；
三个普通 TSV 的钉住 SHA 不变且 4==8 线程，219 个冻结输入哈希前后相同。
导师检查 `a9dfe1e6` 与最终报告 `e5b2f5da`，A/B/C 已接受（`02ee7079`）。
`v1` 虽 776/0，但运行中改过注释，不当作最终冻结证据；本账本更新在 v2 哈希检查之后。
旧未跟踪 `joint_congruence.rs` 原样、未接入；SHA 仍
`d61d4eb78a8630b8157fbe032905183745ca54fae6f2b336764515552dcd3c16`。

**边界**：SG 48 GM1+ 的字符行/母群操作表设置未对齐，具名 `CharacterRowSettingMismatch` 拒绝，
没有搜索或否证对齐变换；历史 828/980 仅操作表匹配测量，**不是本接口成功覆盖率**。
不支持 complex scalar、non-Γ、spinor、高维源；没有 full-star、磁分导重数或 setting 自动选择。
旧极端 i128 格原语 panic 边界仍在，不声称新契约修复全部原语。
本轮未提交或推送。R25 模型仍仅输入契约；后续首个受限 Γ 分导已由下面的 R26 增量交付。

### 最新受限 Γ 磁分导（2026-10-12，第 26 轮卡 1；基线 `9ef75f7` 上的未提交改动）

已交付 `irrep::magnetic_subduction::subduce_scalar_gamma(&ScalarGammaModel)`，限定实 `±1`、
非 spinor、一维 Γ 源；目标为 Type I 普通表示或一维 Wigner Type A 共表示。
目标身份独立取自磁子群 `H` 的 Γ PIR/corep 数据，不回显源标签；例如 SG 3 `GM2` → UNI 10
得到 `H=P1` 的 `GM1`。逐操作以 rotation/timerev/translation 模 **M 自己的格**对应模型类；
不把目标直接拿去比母群帧、不猜 setting。由独立 unitary 字符与 M 的实际乘法构造 `cK`，
检验平方、共轭相容和全部有序对 law，再求非零复 intertwiner，逐类重建 unitary/anti 作用。
不读取 Type A 摘要的 anti trace，不把 `None` 当无目标；重数由一维等价证明及维数比推出。
结果私有并借用原模型，保留其 source/record/embedding/格策略 provenance，η 两号不重复目标。

定向公开回归 **8** 项，模块单测 **6** 项；导师独立公开回归 **3** 项：
SG 10 `GM1+` 源 / `GM2+` 记录 UNI 53 的两 anti 重复约束（M 四类，H 两 unitary 类）；
SG 2 `GM1-` 源 / `GM1+` 记录 UNI 4 与普通 `subduce_irrep` 的非平凡结果一致；
SG 10 UNI 53 合法复 gauge 的全部 operator products/复杂向量重建与固定错误 U 负例。
SG 1 UNI 3/map `2I` 的 Type IV 两 η、SG 2 UNI 6 的 Type III 两 η、SG 3 UNI 10 的独立目标身份、
SG 12 UNI 56 四 anti 类且 H 字符非平凡也常驻。合法复 gauge/a0 变化保持等价，非自洽单类篡改拒绝。

**修正历史**：初稿 nullspace 一致性判据误用 determinant（平行）而非 dot（正交），
重复约束被误作矛盾；调用者又 `None → U=1`，独立检查 `596d0e27` 钉住 UNI 53 重建失败。
现已去掉 fallback、修正判据并在成功出口逐类重验；初稿变异“5/5”正确性推论撤回。
单类篡改测试是 square/conjugation/law/solver 拒绝的**析取**，不声称每具名 variant 已执行；
`UnresolvedTargetData` 尚无动态见证。移除某个冗余安全检查等变异未被当前真实数据鉴别，勿当全覆盖。

最终冻结电池 [summary](target/logs/r26-accepted-v2/summary.txt)：**793 passed / 0 failed**，
53 个测试壳、57/57 池作业、16 条腿全部 exit 0、三个普通 TSV 钉值不变且 4==8 线程、190 s。
223 冻结输入哈希前后相同；导师核验 `92bf2a0e`，最终报告 `904efe43`，A/B/C 接受 `2aa06ee2`。
首轮虽 793/0，但期间修过文档 M/H 一句，只作历史；本账本更新在 v2 哈希核验及接受之后。
模块 SHA `b95584c041b327a90088f8b706008fe829a3ac0ee743e342c03f0f9a177a29ff`；
R25 输入仍 `c1801edf…`，旧未跟踪 WIP 仍 `d61d4eb7…`、未接入，普通 API/依赖/types 未改。

**范围边界**：UNI 22/59 的 M 对应未建立，具名拒绝；SG 1–12 的 29 UNI 走查只是选见证，
不是成功覆盖率或设置对齐不存在的证明。没有一般 setting solver、B/C、高维、complex 源、
non-Γ/full-star/spinor 分导；grey 记录不在此输入来源范围，但不能推导成仓库没有 grey 数据。
旧极端 i128 格原语 panic 边界仍在。本轮未 commit/push。接口与详细见证见
[受限 Γ 磁分导说明](docs/magnetic-gamma-subduction.md)。

### 最新受限 Γ 磁分导的 raw provenance（2026-10-12，第 27 轮卡 1；基线 `ec1a530` 上的未提交改动）

已交付 [magnetic_subduction](src/irrep/magnetic_subduction.rs) 的 raw provenance：
`MagneticLittleGroupOperation.magnetic_operation_index` 索引**两 firstHall 源 API 的原始列表**。
`SymmetryOps::from_magnetic_database(uni)` 与 [magnetic_embedding](src/irrep/magnetic_embedding.rs)
的 `magnetic_operations(uni).operations` 的长度/顺序/rotation/timerev/网格契约
`Rat` translation **逐元素完全一致**（[tests/magnetic_subduction.rs](tests/magnetic_subduction.rs) 逐 UNI 钉住 1651/1651，0 例外）。
Γ 操作**全保序**，`column == index == position`，具名拒绝 wrong length / reorder / relabel / repeated index /
out of range / rewritten rotation-translation / same-flag index swap / repeated or out-of-range column /
column swap，不 fallback。index → raw M op → Mclass 的对应**不比较** H data-Hall 的展示帧
rotation/translation，无回退路径。

见证：UNI 22（SG 5，`GM1` 源 / `GM2` 记录）与 UNI 59（SG 11，`GM1+` 源 / `GM2-` 记录）两 η 成功，
独立取得 `H=SG1`/`SG6` 的目标 `GM1`，完整 operator law 与非零复 `U` 重建（`U` 取 `1`/`i`）。
[导师独立 contract](tests/magnetic_subduction_provenance_contract.rs) 另含 SG 11 `GM1-` **非平凡源**、
raw index 而非 data-Hall 坐标、两 η 各自重建；R26 的 [contract](tests/magnetic_subduction_contract.rs) 与
η/gauge/solver 见证保持。

定向回归：模块 **17** 项（R26 的 6 + 本轮 11），
[tests/magnetic_subduction.rs](tests/magnetic_subduction.rs) **10** 项（旧 8 + 新增 raw list 保序与两 raw
操作面逐 UNI 对照）；导师 contract 3 项。raw/filter 对照对 **1651** 个 UNI 全部通过，**不**是全分导覆盖率。

最终冻结电池 [summary](target/logs/r27-accepted-v2/summary.txt)：**809 passed / 0 failed**、
54 个测试壳、58/58 池作业、16 条腿全部 exit 0、三个普通 TSV 钉值不变且 4==8 线程（42,074/80,294/11,010 行）、
224 个冻结输入哈希前后相同、189 s；导师核验 `fb280464`。首轮 v1 同为 809/0，但运行中改过文档措辞，只作历史。
rev-parse `ec1a530`、dirty-files 5；模块 `3ffcde55f3607d9d506ea10d3345d3269de4b24d2853b4c73d97af690a86f215`、
[tests/magnetic_subduction.rs](tests/magnetic_subduction.rs) `9ac1b634…`、
[docs/magnetic-gamma-subduction.md](docs/magnetic-gamma-subduction.md) `ef72df74…`
（以 [inputs.json](target/logs/r27-accepted-v2/inputs.json) 为准；[接口与详细见证](docs/magnetic-gamma-subduction.md)）。
R25 输入/corep/summary/wigner/API/deps 与旧 WIP `d61` 不变，WIP 未跟踪、未接入。
增加 error variant 后下游穷尽 `match` 需更新。本账本在 v2 哈希核验与 implementation 接受 `65e8f440`
**之后**记录；R25/R26 已推送至 `ec1a530`，R27 未 commit/push。

**范围边界**：不扩到 real `±1` nonspinor 1D Γ 的 Type I ordinary / 1D Type A 之外；UNI 41/46/69
本轮未重测；`RawOpsDiffer`/`Unavailable`/`ClassUncovered`/`OffGrid`、字符与 `Unresolved` 各错误分支
**未动态见证**，R26 的析取见证不证特定 reach。无 R27 mutation/cost、无 setting 逆/搜索/高维、无 B/C、
无 non-Γ/full-star。旧 i128 边界仍在。r27 未 commit/push（R25/R26 已由用户授权提交推送）。

### 1. 参数化 k 族的完成度（四层，全部可复现）

| 层 | 状态 | 证据 / 复现 |
|---|---|---|
| 官方锚点 `t = 1/4` | ✅ 闭合 | 5,756/5,756 恒等频率 == pinned（**外部** oracle：官方 `SHOW FREQUENCY`；`scripts/verify_w_subduction_oracle.py` live 双向比对）；完整分解过维数/整重数/重建三不变式 |
| 沿线倒格平移 | ✅ 闭合 | 73/73 源的 `d=gcd(coords_{G*}(v))=1`，所以最小沿线倒格步长就是 v；完整分解逐块逐目标 5,756/5,756（`tests/line_monodromy.rs::the_engine_transports_every_primitive_line_reciprocal_step`），原审计另独立钉住 `t=5/4` 的 5,756 行 |
| 共轭 coset `-1/4, 3/4, 7/4` | ✅ 本轮闭合 | 推导链 = 逐臂共轭恒等 + 整数步位移 + pinned 的 monodromy 不变性（816 条非平凡像逐条断言）；实测实表/复表 content oracle **0 不一致 0 错误**（旧数字 187/58/223 已证明是 R6.1 规范波矢的产物） |
| 网格外非退化 `t ∉ (1/4)Z` | ✅ 证明级 | 支持集恰为 `(1/4)Z`（5,756 行精确枚举）；103,608 个网格外组合折到子群 Γ 的臂数全 0 ⇒ `content = 0` |

**已有官方锚点且经输运验证的域**：逐源 `t = 1/4 + n`；本轮检查 `v/d` 后发现 73/73
源均 `d=1`，即 v 已是母群倒格上的沿线最小步长。成功结果通过
`LineSubduction::parameter_kind()` 区分实际线表示与退化点形式诱导：若不同冻结臂在该
参数下的波矢 `t·a` 与中心波矢 `t·v` 相差母群倒格矢，返回 `ParameterKind::Formal`；
例如 SG 196 `DT1` 的 `t=0,1/2`。这只标记成功计算的语义，不替代缺失目标数据时的显式
错误，也不提供域外 oracle。当前 73 个冻结源的母群全为立方群；若扩展非立方源，冻结
表生成器也必须使用与 Rust 一致的倒空间逆转置作用，不能沿用仅在当前正交矩阵上等价的
直接矩阵作用。

**R6.2 审计更正**：`monodromy(parent, K)` 计算一般倒格字符扭曲；只有 `K` 平行于某源
方向时才表示该源的参数位移。SG 203 的 `K=(2,0,0)` 是跨线扭曲见证，不是参数步进。
沿源方向的非恒等映射只出现在 SG 203/210（DT1↔DT2、DT3↔DT4）和 SG 227/228
（DT1↔DT3、DT2↔DT4）；SG 209 沿线恒等，SM 源沿自身方向不移动。测试现在逐源钉住
73 个沿线标签像、816 条 pinned 非恒等频率对，并分别标明通用跨线扭曲测试的范围。

### 2. 离"彻底"还差什么

* **A. ✅ 参数语义已有 API 标记**：`LineSubduction::parameter_kind()` 通过精确母群倒格
  等价检查区分 `ParameterKind::LineIrrep` 与 `ParameterKind::Formal`。若两个不同的冻结
  方向臂 `a` 满足 `t·(a-v) ∈ L*_parent`，后者表示从冻结线小群得到的形式诱导，不能当作增强小群的
  实际线 irrep 分导。永久测试钉住 SG 196 `DT1` 的 `t=0,1/2` 为 Formal、官方 `1/4`
  与 `1/6,1/3` 为 LineIrrep。**更正（R8 审核 F6，2026-09-30）**：本条先前写"部分记录在 `t=1/2`
  仍因缺少子群目标字符而显式失败"，**该说法不可复现**——审核方对整份 pinned 语料 × 8 个参数
  （含 `0` 与 `1/2`）跑了 **46,048 次引擎调用，失败 0**（本方自己的 census 另有 42,073 个探针、
  `errors=0` 的独立证据）；原句保留为已撤销。无 oracle 的边界本身不变。当前完整表 gate 尚未汇总所有行的 `ParameterKind` 分布；永久类型断言
  是上述 SG 196 见证。
* **B（2026-09-26 R6.5 更新；域内覆盖的结论见 2026-09-29 卡 6/7）参数域已有精确划分，域内覆盖**在"固定语料的分区与规定验收"意义上已闭合（冻结语料：46,048 边界点逐点 + 92,096 内点全部跑生产分解、
  0 失败；"闭合"的口径见 §3b 卡 7——重数恒定是连续性 + 整值性定理，两点控制与"无 stored／约化墙
  内容变化"是**测量**，代表元/χ₀ 差异另计；**它不蕴含"任意参数的求值器都不会失败"**——
  相位精度缺口就是反例，见下面的审核条目）****：R6.5 的普查
  （`cryspglib::irrep::subduction::star::line_domain` + `examples/line_domain_census.rs`）
  用精确有理算术枚举"某个操作进入 `k(t)` 稳定子"的参数：解集是 `Q` 的子群，由**一个
  精确有理步长**生成，`[0,1)` 内的例外参数是其有限残类（无浮点、无随分母增长的网格）。
  实测：73/73 源的例外参数**恰为 `{0, 1/2}`**（`t=0` 全点群、`t=1/2` 指数 3 子群；
  六种形状 `(12,1,4)/(12,2,4)/(24,2,8)/(24,4,8)/(48,4,16)/(48,8,16)`），冻结表操作数 ==
  该源 generic 稳定子阶（73/73，且旋转集合逐一相等）；子群侧折叠后
  `q(t)=t·T^T v` 的候选参数并集**恰为八分之一网格**
  `{0,1/8,1/4,3/8,1/2,5/8,3/4,7/8}`（门禁断言，不是打印）。按该划分逐点跑生产分解：
  **42,073 个 (记录, 参数) 探针、`unsupported=0`、`errors=0`**（`stored=33,985`、
  控制与证据（措辞按第二轮审查收紧，勿把网格对照说成独立算法）：**母群网格 371,520
  谓词 / 0 不符**、**子群网格 4,134,672 谓词 / 0 不符**——这两条是「谓词 vs 残类枚举」的
  对照，**共用步长代数**，只验证条件的几何；网格分母不整除步长时会漏掉该例外参数
  （decoy：方向 `(7,0,0)`、步长 `1/7`，1/24 与 1/120 上只剩 `t = 0`）。网格检查**也
  看不见错的帧**：第三轮审查把子群帧整体换成父群帧后门禁仍 exit 0，所以现在由**显式帧
  断言**把关——记录的子群号 == 嵌入的 subgroup、重建的子群倒格与嵌入的互为包含、子群
  旋转集合逐一相等、且每个旋转保持子群格不变；同一变异现在给出 4,054 条 violation、
  exit 1。真正算术独立的是**两种步长算法**（中心化扫描 vs `Lattice::coordinates` 映射）：
  母群 **2,580 次比较 / 0 分歧**（11 个 F 心立方母群），子群侧 **28,713 次比较 / 0 分歧**
  ——28,713 = Σ over 5,756 个 (记录,标号) 折叠方向 of |rotation_set(child_sg)|，覆盖
  **116 个子群 SG：P 89 / A 4 / C 16 / R 7**（倒格指数 1/2/3；**没有 I 心**，此前写错）。
  另有冻结表与 generic 稳定子的**旋转集合逐一相等**（73/73；模块测试与 example 门禁
  现在都断言集合，第一条只断言阶的版本已被第三轮审查判为声明不实）。`--sequential`
  与并行 TSV **逐字节相同**（42,074 行，SHA-256
  `c7b8606e999a570e954690102eff82f803d1d9ccba2217006f9f3aad79eeed30`；`84172f6` 的旧值
  `8a90a685…` 只对应加断言前的输出）。域划分是
  **E2**（推导 + 独立重算）；**域内射影类已证明恒为平凡（M2，2026-09-26）**：设
  `P = {R : R^{-T}q1 = q1}`（精确固定折叠方向的旋转，`w_R = 0`），域内 `q(t)` 的小余群
  恰为 `P`；`ω_s(R,S) = χ_{s q1}(λ_RS)` 的 cocycle 恒等式只用到 `(R^T − I)q1 = 0`，故对
  **每个实数** `s` 成立，于是 `s ↦ [ω_s]` 是可除群 `(R,+)` 到有限群 `H²(P,U(1))` 的同态
  ⇒ 平凡 ⇒ `[ω_t] = 1`。剩下的 `t` 依赖只有 gauge（系数连续），重数是整值连续函数 ⇒
  每域恒定；**但"每域一个代表点足以覆盖整个域"已撤回（2026-09-26 外部审查，见 §3b）**：
  分区只由参考折叠方向生成，报告的分解还依赖每条臂自己的小余群与臂对合并（见证 ordinal
  10030 与 10038 均在 `t=1/8`）。**完整 full-star 分区现已交付（R6.7 卡 3）**：
  `line_domain::full_star_partition` 对全部臂与臂对枚举精确条件，语料上分区恰为八分之一网格、
  2,273/5,756 对严格大于参考分区；卡 4 已交付逐块统计与 full-star recount 通过程（11,009 个
  新增参数），卡 5 已交付"区间内两点 + 几何/字符匹配"的跨参数比较（46,048 区间、0 失败，见 §3b），
  census 的**主探针集**仍是旧的参考分区（`probes=42073` 逐字未变）；**卡 6 的实际交付不是换主探针集，
  而是把域覆盖做成"边界点逐点 + 区间内两点"**：46,048 个边界点各跑一次生产分解、谓词与残类由
  `CensusRelation` 重算（**独立于求解器与残类机械；臂表/旋转集合/子群倒格仍取自分区对象**，
  其独立锚点是钉住的 73/73 维数恒等式）、守恒等式接入门禁（卡 7 实测 **46,048 边界 + 92,096 内点 = 138,144 次
  生产分解**，失败 0、未覆盖 0；"跳过"没有单独打印的计数器，它归零
  靠卡 6 ③ 把静默跳过改成计数失败）。非 coboundary 族只可能在**小余群**例外参数出现这一条仍成立。
  定理的前提是**子群侧**（门禁逐 (记录,标号) 数 `w_R = 0` 并与 generic 采样阶比较）；母群侧
  341 个冻结操作精确固定方向是**另一条对照**（钉住"冻结母群表 == 精确稳定子"），不是本定理
  的前提。**被撤销的中间版本**：第一版把前提写成 `w_R ∈ L*`（成员资格）——在语料上它是
  **空条件**而非"更弱但成立"（作用域围栏 + 旋转保持倒格 ⇒ 每个旋转都满足：母群
  2,580/2,580、子群 28,713/28,713）；它既不蕴含"因子系对每个实数 `s` 成立"（在成员资格
  集合上 cocycle 恒等式于 51,804 个 (对, `s`) 探针中失败 4,877 个，而精确固定集合上
  51,804/51,804 成立），也不蕴含"`t·w_R ∈ L*` 对每个参数成立"（只在 `t ∈ sZ` 上成立）。
  此前引用的"24,430 条 violation"按描述不可复现（按描述是 5,117 对），一并撤销；见证
  `w = (0,4,0)`、步长 `1/4` 仍可复现。M2.2 已交付阶无关的精确类判定（见下 M2.2 条目）。
  **这三项现已全部交付（本条早期版本把这三条列为待办，2026-09-29 收口）**：① 逐块统计 = 卡 4；
  ② 跨参数比较（统一群身份 + gauge）= 卡 5；③ 域内重数恒定的引擎侧控制 = 卡 6（取代原 M2.3，
  由**边界点逐点分解 + 区间内两点比较 + 独立谓词重算**承担，见 §3b 卡 6/7）。覆盖全部折叠臂的
  完整分区由卡 3 交付并常驻回归，见下条与 §3b。作用域围栏：方向必须是所在群的倒格矢
  （否则 `t` 与 `t+1` 是不同 k 点），否则返回 `ParameterDomainOutOfScope`；73/73 源与
  1,006/1,006 折叠方向都在域内。旧的"分母 3–12 采样"结论（下条）保留为历史。
* **B′. 分母 3–12 的全部非临界小分母样本已闭合（历史，R6.4）**：阶 8、coboundary
  D4/C4v 的二维标准表示已构造；`line_family_coverage --projective-sample-sweep` 对
  约分后分母 `3..12` 且 `t ∉ (1/4)Z` 的 42 个参数各计算 5,756/5,756 完整分解，
  `missing=0, other_errors=0, content_mismatches=0`；此前 54/30 条缺口全属这一族。
  旧的 `MAX_GRID` 分母悬崖已移除（一维投影字符按生成元阶枚举有限根，不随 cocycle
  分母增长；ordinal 10030 `DT1` 在 `t=1/1000000` 有端到端回归）。当时的边界是 solver
  `MAX_ORDER=8`、高维表只覆盖已证明的 C2×C2 / D3 / D4+coboundary 族；非 coboundary D4
  与更高阶小群仍显式失败（R6.5 的普查把这些边界换成了精确的域清单；域内 cocycle 类
  恒定仍未证明）。
* **C. 没有外部 oracle 的部分**：一般 `t` 下的**非恒等目标**（官方不打印分导载荷，
  pinned 只有恒等频率），证据是维数守恒 + 逐代表元重构 + 一条独立几何计数，级别 **E3**；
  另有 **4 行**的 isotropy 记录未列共轭伙伴源，共轭 coset 上无 oracle（覆盖 5,752/5,756）。
* **D. 范围之外（2026-09-30 按外部审核更正措辞）**：spinor/双群 3,611 条记录在**分导**里显式拒绝，
  但**不是"数据不可得"**：外部审核直接调用当前 API 清点得到 **230/230 个 grey 群可取磁操作、
  3,611/3,611 条 spinor 记录可取带 SU(2) 操作的字符视图**（本方未独立复跑该清点）；缺的是
  **完整分导流程里的嵌入验证、反幺正作用契约、双群相位与接口接入**。磁 isotropy 表缺
  230 个 Type-II/grey UNI 的记录是**来源边界**（`docs/subduction-next-milestones.md`），
  不能推导成"仓库缺全部 grey 数据"。只覆盖 73 个冻结直线源（= pinned w 表的全部，但不等于
  "230 个空间群所有线上的所有参数化 k"）；非恒等成分的验证可用独立算法加强（例如离线对照
  spgrep 的表示构造接口，前提是统一帧、相位与表示身份），不必只等官方完整分导表。
  **`irrep::subduction` 与 `irrep::line_monodromy` 自 R8 起已转正**（`#[doc(hidden)]` 去掉），
  受支持的普通分导入口是新增的 `irrep::subduction_api`（见下面的 R8 条目）；`w_little_characters_data`
  仍隐藏。原始目标（`docs/subduction-next-milestones.md` 的"目标与完成口径"）还包含普通/磁完整分导、
  官方方向 descriptor、显式 CDML/BC 输入与双标签输出，**R6/R7/R8/R9–R11 与 spinor 都不在**
  那个 366,260 分母里——该文件本身也写着"当前不应给整个目标编造一个总百分比"。

⇒ 现在的 "100%" 等于**固定 ordinary-scalar 语料 + 已验证域 `t ≡ 1/4 (mod 1)` 的完整
分解**，不等于项目完成度。

### 3. 已知风险 / 待办清单（按优先级，做完请删条并记账）

1. **✅ ledger 字符副本与引擎重构对齐已钉住**：`examples/line_transport_ledger.rs`
   每次 `subduce_line_at_parameter` 成功后，都会将本地 `character()` 在引擎公开的每个
   representative 上与 `reconstruction().0` 和 `.1` 比较，误差必须 ≤1e-12；任何分歧
   立即带 ordinal、label、参数、操作和代表元编号失败。常驻测试覆盖 11 个 witness；
   本轮 `line_transport_ledger --batch 1/4` 实跑 pinned 全表 5,756 行，0 个引擎错误且
   逐代表元对齐断言全部通过。
2. **monodromy 的精确适用域**：`K` 必须属于精确的母群倒格；对单条线源还须逐对检查
   `((I-R_g^T)K)·t_h ∈ Z`，这是 `exp(2πi K·t_g)` 成为小群一维特征标的精确条件；
   `R^{-T}K=K` 仅是充分条件。API 对非倒格矢返回 `NonReciprocalShift`，对不满足相位
   条件的源返回 `LabelImage::UnsupportedShift`。三个 reciprocal 基矢上实测支持 159/219
   个“源×基矢”对；这是一般字符扭曲的适用性清点，不是沿线位移覆盖。只有 `K=delta*v`
   才能据此称为该源的参数步进。73/73 冻结线的沿线像唯一、完整分解逐目标输运通过。
   任意三维倒格移仍须通过精确相位检验并在冻结表中找到唯一像，不能只因属于倒格就声称有标签输运。
3. **✅ 性能（2026-09-29 本轮：profile + 精确有理快路径 + 验收电池重排）**：`perf` 在本机
   不可用（WSL2 内核 `5.15.146.1-microsoft-standard-WSL2` 与 linux-tools 包不匹配，
   `perf stat` 直接报缺包），改用 **gdb 采样**（`target/profile-gdb.sh`：**一个** gdb 会话里
   attach/bt/detach 循环；每次新起 gdb 会让 3 分钟的运行变成 11 分钟——符号加载才是开销）。
   单线程 4,008 个线程帧里 **1,582 / 2,004 个非空闲叶帧（78.9%）** 落在
   `Rat::checked_mul`/`checked_add` 与 128 位除法例程（`__umodti3`/`__divti3`/
   `specialized_div_rem`）——这个数由外部审核方独立复算。**逐函数占比依赖归属口径**：
   本轮脚本按"采样栈里第一个非 rayon/std 帧"给 reconstruct 14.5% / build_block 12% /
   verify_against_grid 10% / minimal_parameter_step 9% / arm_images 8.4% / arm_character 7.4%，
   审核方按"非空闲样本包含该帧"得 21.6% / 26.4% / 10.3% / 9.2% / 8.7% / 7.9% ——
   两者都不是钉住的数字，各口径都支持的只有"**每个归属者的叶帧组合相同**"（都指向同一批
   有理算术例程），所以结论（热点在原语、不在某个算法）不随口径变化。
   **改动（唯一改动文件 `src/irrep/subduction.rs` 的 `Rat`）**：① `gcd_positive` 加 `u64`
   快路径（语料的分子/分母都小，`u128` 的 `%` 会展开成编译器例程）；② 新增 `div_exact`
   （除数整除被除数时走 64 位除法；两条分支返回同一个精确 `i128`）；③ `Rat::new` 的
   `den == 1` 直通（整数本就规范）；④ `checked_add` 的等分母直通（**同值同错误**）；
   ⑤ `checked_mul` 的整数直通，并**去掉末尾的规范化 gcd**——交叉约分后乘积已互素
   （推导写在函数文档里），零分子单独返回 `ZERO`。
   **实测（机器空闲，load < 2；改后 = 提交源码 `subduction.rs e4a55688…`，
   `target/logs/final-round2/summary.txt`）**：census 门禁（无 sweep）8/4/2/1 线程
   **14.87 / 22.08 / 36.57 / 66.29 s**，改前同机同法（`target/logs/scale-clean/summary.txt`）
   42.27 / 60.96 / 99.91 / 179.71 s ⇒ **2.84× / 2.76× / 2.73× / 2.71×**；带 `--domain-sweep`
   的 8 线程 **112 s → 38 s**。外部审核方用**各自私有 target 的独立 A/B** 复测另一组：
   41.98→14.97 s、180.57→66.40 s、98.89→37.04 s（2.80× / 2.72× / 2.67×）⇒ 综合
   **≈2.7–2.9×**。先前写的"2.9–3.0×"只由 42.27/14.7 与 112/36.8 相除得到、且用的是
   未提交草稿上的数字，已按提交源码上的实测区间改写（外部审查 P2-4/P2-5）。
   **三个 TSV 与改前逐字节相同**（SHA 仍 `c7b8606e…`/`07dedd42…`/`a14598c1…`，且 4 线程 ==
   8 线程），门禁报告逐行相同（diff 只剩 cargo 前导），全部钉值未变——这是"只改速度、
   不改任何精确值"的语料级证据。新增模块回归
   `the_rational_fast_paths_agree_with_the_schoolbook_fractions`（**13×6×13×6 = 6,084 个网格点**
   × 加/减/乘 = **18,252 次检查**：值 == 教科书分数且**表示规范**；另加 2^70 的宽分支见证）。
   **并行度没有变，但瓶颈的形状已经
   按阶段量出来**（临时给 `run()` 装四个计时器，8 / 1 线程各跑一次）：8 线程无 sweep 的
   14.73 s = prologue **0.02 s** + 并行区 **8.76 s** + `check_invariants` **1.52 s** +
   `report()`+计数 **1.53 s** + `if gate {}` **4.44 s**；1 线程是 66.40 s = 0.02 + 60.46 + 1.51 + 1.51 + 4.41
   ⇒ **后三项 ≈7.5 s 是纯串行**（两种线程数下逐项相同），占 8 线程墙钟的一半；带 `--domain-sweep`
   时并行区 30.36 s、串行尾仍是 ≈5.95 s（**这两个数是临时计时补丁的交互读数，未落盘**；同族的
   A/B 数有日志 `target/logs/tailpar2/ab-sweep.txt`，不要把这一对当钉值——`acfc3f1` 审核轮 F4）。
   （**后续更正**：把计时点摆正后，那 1.53 s 属于
   `check_invariants`，"`report()` 1.53 s" 是计时区间错位；`report()` 本身只有 **0.008 s**。）`target/logs/profile/t8b/` 的 gdb 采样与之一致：
   前 52/90 个时间样本是 **8 个 worker 全忙、主线程阻塞**，后 37/90 个样本**只剩主线程**在跑
   `check_invariants` 与 gate 代码（叶帧 `child_cocycle_is_a_coboundary`、`little_co_group`、
   `SubgroupEmbedding::from_isotropy_subgroup`、`verify_against_grid`），8 个 worker 全在
   `wait_until_cold`；`records_of`/`source_domains` 一帧都没采到（prologue 实测 0.02 s）。
   **先前的"负载不均、尾部只剩 2–3 个 worker"是误读**（那是 3 个样本窗口里共 3 个线程块在跑，
   即每样本 1 个），外部复核方指出后已按实测改写 ⇒ 下一个热点是**并行化这三段串行尾部**
   （`check_invariants`、`report()`、`if gate {}`），不是调度或算术。
   **串行尾部并行化（2026-09-29 第二轮；唯一改动文件 `examples/line_domain_census.rs`）**：
   上面量出的三段串行尾里 `report()` 其实只有 0.008 s，真正的两段是：
   ① **gate 段的逐记录表**（`if gate {}` 内的 withdrawn/corrected 两表：**1,006** 条 `Record` ×
   `SubgroupEmbedding::from_isotropy_subgroup` + 逐候选参数的 `child_cocycle_is_a_coboundary` /
   `little_co_group`）→ 改成 `records.par_iter()` 每记录局部累积、再**按记录序**合并：两张表是
   按各自元组键排序的 `BTreeMap`、violation 向量按记录序拼接，所以打印与报文逐字节不变；
   ② **`check_blocks` 的逐块点类重算**（80,293 块 × `PointClassCache::classify`）→ 先并行按
   probe/block 序算出 `recomputed_classes`，串行循环只做比较（比较逻辑与报文一字未动）。
   **实测（A/B 交替跑，同一台机器空闲；A = 仅 ①，B = ①+②）**：无 sweep 8 线程
   **14.87 s（改前）→ 11.30 s（A，三次中位）→ 10.51 s（B，三次中位）**；4 线程
   **22.08 → 18.80（A）→ 18.28 s（B）**；带 `--domain-sweep` 8 线程的交替 A/B 见
   `target/logs/tailpar2/ab-sweep.txt`：**36.75/37.38 s（改前）→ 32.94/33.06 s（改后）**
   （两边都带 `--output*`，两个版本的三个 TSV 都与钉住值逐字节相同）；
   1 线程 **66.29 → 66.49 s（不变**，尾部本就串行，rayon 单线程无额外代价）。阶段计时（B 之前，
   8 线程无 sweep）：prologue 0.017 + 并行区 8.75 + `report()`+计数 0.008 + `check_invariants` 1.53
   + gate 0.66 ≈ 10.96 s；并行区自身在 8 核上是 60.5 s 的单线程工作量（6.9×），余下的串行部分
   ≈1.3 s。**输出逐字节不变**：门禁报告与钉住的 `finalZAA` 逐行相同（只差 cargo 前导）、三个 TSV
   SHA 未变、**8 线程与 1 线程输出逐字节相同**、example 23 项测试与严格 clippy 通过（本轮加固后为 **24** 项，见下条复核条目）。
   验收电池（`target/logs/tailpar/summary.txt`，源码 `census.rs fc2c7681…`/`subduction.rs e4a55688…`）
   **193 s**：构建 0 s（只改了 example，增量）+ 发现 1 s + census-8 **32 s** + 并发档 71 s +
   池 56 s + 尾 33 s，680 passed / 0 failed、三门禁与 python/oracle 全 exit 0。
   **当前基线（`786e026`，`target/logs/tailpar12/summary.txt`，`revision 786e026 dirty-files 2`——
   那两个文件是当时正在编辑的两份文档，三个源文件 sha256 与提交一致）**：**219 s** =
   构建 14 s + 发现测试壳 0 s + 发现 example 测试壳 **17 s** + census-8 **33 s** +
   〔census-4 ‖ audit-4〕**65 s** + 池 **58 s**（44 个作业）+ 尾 **32 s**
   （14+0+17+33+65+58+32 = 219 ✓；**先前写成"发现测试壳 16 s"是错的**——16 s 是 `tailpar11`
   的 `discover-examples`，`tailpar12` 的是 17 s 且 `discover` 为 0 s，`786e026` 审核轮 N-f 更正），
   41 个测试壳
   **684 passed / 0 failed**；上一档 `311d06d`（`tailpar11`）**226 s** = 14+16+35+72+57+32
   （审核方指出先前那句漏了发现测试壳的 16 s，已补）；上一档 `bdb43e3`（`tailpar10`）
   **206 s**、`7f8b016`（`tailpar8`/`tailpar9`）220 s（多出的是 example 改动后 13 s 构建 +
   17 s 测试壳重建——审核方实测 `tailpar9` **不是**热档，两次运行之间跑了变异电池）；完全增量档 **190 s**
   （`tailpar7`@`53c6a3e`，构建/发现 1 s）；冷构建档（`touch` 全部源文件后同一脚本）
   **316 s**（`target/logs/cold2`，旧脚本同条件下 329 s = `cold-old`）。**与 `acfc3f1` 的 189 s 没有
   显著差别**：逐项量出的原因是电池**已经吃满 CPU**（phase 0–2 的 99 s 里 census-8 ≈33 s、
   `census-4 ‖ audit-4` ≈66 s 都接近满载），池 57 s 由 family 扫描（单跑 39.9 s = **313 core·s**、
   8 线程效率 7.85×）与各测试壳的 core·s 决定，尾 32 s 由单核 oracle（32 s）决定；再压调度只能
   挪几秒，详账（含被实测否决的"构建与普查重叠"变体：冷档 375 s）见下面的 `53c6a3e` 条目。
   **680 → 681 → 683 → 684 的增量**依次是：`the_boundary_gate_merge_keeps_order_and_sums`
   （`f2e7d09` 新增）、`the_verdict_covers_every_requested_pass` + `the_gamma_assertions_run_only_
   when_their_pass_ran`（`53c6a3e`）、`the_evidence_must_carry_the_pass_that_was_requested`
   （`7f8b016`）——**没有一项**是 card-6 正对照（它在 `final-round2` 的 680 里就已经算过）。
   **验收电池重排（`target/chainFast.sh`，零源码改动）**：把彼此独立的流压到 8 个核上——
   一次 `cargo build` → 8 线程 census（三个 TSV）→ 并发〔4 线程 determinism census
   （`taskset -c 0-3`）‖ 4 线程全局审计（`taskset 4-7`）〕→ 〔**41 个测试壳**（23 个 `--tests`
   二进制 + 18 个 example 测试壳；`cargo test --tests` **不含** example 的单测，第一版电池因此
   漏掉 63 项，已修）+ ledger + family 的 8 路 `nice -n 10` 池〕→ 〔doctest ‖ clippy ‖
   5 个 python 门禁〕。**唯一一次全量记录**
   （`target/logs/final-round2/battery/summary.txt`；日志头现在同时钉 `git rev-parse`、
   脏文件数与 `subduction.rs`/`census.rs` 的 sha256——外部审查 **P1-1** 指出旧的 fastA/fastB
   只记 commit，而它们跑的是**未提交**的改动树，所以那两个日志不再作为引用；`final-round2`
   那一行的 `dirty-files 2` 是当时正在编辑的两份文档，两个源文件的 sha256 与提交版本一致）：
   构建 90 s + 发现测试壳 24 s + census 38 s + 并发档 68 s + 池 56 s + 尾 37 s = **313 s**，
   `--tests` 617/0 加 example 壳 63 项 = **680 passed / 0 failed**，三个 TSV 逐字节相同
   （4 线程 == 8 线程，SHA 未变），family/ledger/global 三门禁、doctest、clippy `-D warnings`、
   4 个 python 单测 + oracle 全部 exit 0。
   **基线口径更正（外部审查 P1-3）**：先前写的"旧 `chainFinal2.sh` ≈16 min"不成立——
   ≈16 min 是 **`chainFinal.sh`** 的一次完整运行（`finalZAA`：并行 census 112 s **+ 串行
   census 569 s** + 其余），`chainFinal2.sh` 换掉串行档后**从未写过日志**。所以"16 min →
   290 s"里有一部分不是调度收益，而是**少跑了一次串行 census**；新电池同样没有串行档，
   "1 线程 == 8 线程 逐字节相同"这条自 `chainFinal2` 起就不再逐次验收（现在验的是
   **4 线程 == 8 线程**，唯一一次 1 线程全量比较留在 `finalZAA`）。
   同日实测：22 个测试二进制的串行墙钟合计只有 **24.1 s**（最慢 10.9 s），所以瓶颈从来不是
   测试，而是**构建**（库改动时 85–90 s，fat LTO + `codegen-units = 1`）与两次 census。
   **未做（如实）**：`Mat3R::inverse`（每个 3×3 逆 9 次 `checked_div`）与 `Lattice::reduce`
   仍是剩余算术热点；串行尾部已从 ≈5.9 s 压到 **≈1.3 s**（`check_invariants` 的非重算部分 +
   gate 的串行壳），并行区本身 8.75 s vs 理想的 7.56 s（6.9× / 8×）还有 ~14% 的调度与内存开销；
   构建参数未动（会动到已钉证据的编译配置）。
   **验收尾段的单核 oracle 并行化（2026-09-29 第四轮；改动文件 `scripts/verify_isotropy_oracle.py`）**：
   尾段的 32 s 全部是 `verify_isotropy_oracle.py`——23 个 case × 2 次 `iso` 会话**串行**跑，
   单次实测 0.72 s **纯 CPU**（user 0.72 / sys 0.00、RSS 18.7 MB），46 次约 33 core·s，
   8 个核里 7 个闲着。改动：① 23 个 case 的两次会话用线程池**并发预取**（`ORACLE_JOBS`，
   默认 `min(8, 核数)`），**按 case 顺序**取 future 并累加，所以失败列表、计数与打印逐字节不变；
   ② 每次会话给一个**私有 cwd**——`strace` 实测 `iso` 在 cwd 写 `./iso.log`（串行版写进
   `isotropy_subgroup/`，并发版会互相踩）。实测（`target/logs/oracle-ab/summary.txt`，各两轮）：
   1 job **31.80/31.80 s**（串行等价；改前电池腿记 `wall=34s`）、4 jobs **9.08/9.11 s**、
   8 jobs（默认）**5.13/5.07 s** ⇒ **6.2×**；四种 job 数的 stdout 与串行**逐字节相同**
   （参考输出 sha256 `960f4fac…`）、`scripts/test_verify_isotropy_oracle.py` 9 项通过。
   电池（`target/logs/perf-oracle-mat3r/`）里该腿 **34 s → 8 s**，长杆因此换人：`legs.txt`
   实测 oracle **8 s** / doctest **10 s** / clippy **26 s**（库改动后的一次冷 clippy）⇒
   尾段现在由 **clippy** 决定（26 s），不再是单核 oracle。（`oracle-ab.sh` 结尾那句
   `OUTPUT DIFFERS: summary.txt` 是脚本把自己的汇总文件也拿去比了，与产物无关，已改掉。）
   **`Mat3R` 的 2×2 余子式改写（同轮；改动文件 `src/irrep/subduction.rs`）**：`determinant` /
   `inverse` 用 `(0..3).filter(..).collect::<Vec<usize>>()` 造索引，每次 `inverse` **24 次堆
   分配**，gdb 采样里它是 crate 内最热的浅帧（151/3,926，`target/logs/profile/t8b/`）。改为
   常量索引表 + 私有 `minor()`，**运算顺序与错误路径逐字不变**（同样的 `checked_mul/sub/neg/div`
   序列）。交替 A/B（`target/logs/mat3r/ab.txt`，8 线程、验收参数、各 3 轮，两份二进制都是
   同一份 example 源）：**32.90/33.46/33.60 s → 29.65/29.96/30.04 s**（三轮**均值** 33.32 → 29.88 s，
   **中位** 33.46 → 29.96 s，**约 10%**；审核方独立交替 A/B 39.15/38.74/40.47 →
   34.24/34.64/31.96 s，约 12.6%，三个 TSV 同样逐字节相同——`634fd85` 的复核 P2-4
   指出先前把均值写成了中位数，已更正），三个 TSV 与门禁报告逐字节未变；电池里 census-8 **33 s → 29 s**。
   **改后重新采样**（`target/logs/profile/matpost/`）：`Mat3R::inverse` 从最热浅帧退到第 5
   （129），叶帧前三是 `Rat::checked_mul` 236、`Rat::checked_add` 112、`Rat::new` 66 ⇒ 下一个
   候选是 `Rat` 原语本身（i64 快路径 / 免除法 gcd），**未做、未测量**：`Mat3R::inverse` 的
   `det = ±1` 整数邻接矩阵快路径、`Lattice::reduce` 的整数缩放（浅帧 207 / 叶帧 18）。
   新增库回归 `the_minor_rewrite_agrees_with_the_schoolbook_inverse`：3^9 = 19,683 个带符号与
   分母的 3×3 矩阵，逐个断言 `determinant` == **六项 Leibniz 展开**（与实现所用的余子式展开
   形状不同）、`A·A^{-1}` 与 `A^{-1}·A` 恰为单位阵，奇异矩阵必须报 `SingularMatrix`；
   **三个单点变异**（`minor` 的符号、伴随的转置下标、`determinant` 首项）都让该测试 FAILED /
   exit 101（`target/logs/mat3r-teeth/summary.txt`，honest EXIT=0）。**最终源码**（含该测试）
   的电池 `target/logs/perf-final/summary.txt`（`revision a9a5bb5 dirty-files 4`，
   `subduction.rs aaf03ce4…`）：**278 s** = 构建 86 + 发现 0 + example 发现 25 + census-8 **30**
   +〔census-4 ‖ audit-4〕**59** + 池 **51** + 尾 **27**，**689 passed / 0 failed**
   （688 + 1 项新回归）、三个 TSV 4==8 且 SHA 未变、三门禁/doctest/clippy/oracle 全 exit 0。
   （A/B 用的两份二进制早于这条**只在 `#[cfg(test)]` 里**的新增，交付物本身不变。）
   **`Rat` 的单整数快路径与单位行列式的逆（2026-09-29 第六轮性能；唯一改动文件
   `src/irrep/subduction.rs`）**：**先量后改**——临时给原语装计数器与逐候选开关
   （`perf_probe` 模块，测完删除；脚本 `target/perf-ab-rat.sh` / `target/perf-ab-rat2.sh`，
   日志 `target/logs/perf-rat/`），单线程数一轮，让命中数决定做哪条。一次实测
   （`ab2/summary.txt` 的 `PERF` 行）：整数乘 **2,322,517,133**；到达一般乘法路径的
   **385,076,851** = 等分母（≠1）6,623,978 + **恰好一边是整数 358,616,612** + 两边不同分式
   19,836,261；整数加 **2,045,764,759**；到达一般加法路径的 **268,552,491** 里
   **恰好一边是整数 258,591,212**；`Rat::new` 的非整数规范化 **529,267,715**；
   `Mat3R::inverse` **28,748,476** 次、其中 **27,323,380（95%）行列式为 ±1**，对应
   **245,910,420** 次"除以 ±1"；`gcd_positive` **1,554,725,952** 次。
   **据此只做三条**：① `checked_mul` 的单整数边（`a/1·c/d = (a/gcd(a,d))·c / (d/gcd(a,d))`）；
   ② `checked_add` 的单整数边（`a/1 + c/d = (a·d + c)/d`，共用因数恒为 1）；③ `inverse` 在
   行列式为 ±1 时不做除法（`x/1 = x`、`x/-1 = -x`；余子式为 `i128::MIN` 时仍走慢路径，错误名
   仍是 `normalize`）。三条都**只删恒等的 gcd 与除法**，乘法/加法的操作数顺序、`Rat::new`
   规范化与错误类型逐字不变，推导写在各自的文档注释里。
   **放弃的候选（如实）**：等分母乘法只占 6,623,978（**0.28%**）；免除法的二进制 gcd 虽然面对
   1.55 G 次调用，A/B 却是 **28.28/28.23 s vs 28.58/28.45 s（−0.9%，噪声内）**——语料里的
   Euclid 本来只有一两轮，除法不是瓶颈。
   **带开关的 A/B（同一份二进制内逐候选，交替两轮，验收命令）**：全关 **30.96/31.63 s** →
   乘法+逆 **28.58/28.45 s** → **乘法+逆+加法 26.17/26.32 s（−16.1%）**；四个 arm 的三个 TSV
   都逐字节等于钉住值、门禁报告与 `finalZAA` 从 `sources=` 起逐行相同。
   **交付源码上的干净 A/B（父提交二进制 `cb870c5d…` vs 本提交二进制 `c6af1238…`，交替三轮，
   验收命令，`target/logs/perf-rat/final-ab/summary.txt`）**：**29.27/29.59/29.87 s →
   23.38/23.68/23.86 s**（均值 29.58 → 23.64 s，**−20.1%，1.25×**），六次全部 exit 0、
   三个 TSV 都在钉住 SHA 上、报告逐行相同。新增回归
   `the_one_integer_shortcuts_agree_and_keep_their_errors`（字面值 + 零分子 + 溢出错误名）与
   `the_unit_determinant_inverse_is_exact_in_both_signs`（±1 两种符号的字面逆、非单位整数
   行列式、分数行列式、奇异矩阵）；**六个变异**（删掉单边约分、加号改减号、det=±1 取负与否）
   全部让 `--lib` 失败，且**每条都命中它对应的那条新回归**
   （`target/logs/teeth6/summary.txt` 与 `teeth6b/summary.txt`）。
   **仍未做**：`new_other` 那 529 M 次规范化的进一步压缩、`Lattice::reduce` 的整数缩放；
   下一次的收益该按**算法**找，原语侧只剩必要的 gcd 与规范化。
   **历史（上一轮，保留）**：`audit_irrep_subduction` 已按母群空间群并行（8 线程 121.6 s /
   1 线程 554.7 s，389,151 行 TSV 逐字节相同，SHA `3df39d03…`）；`line_family_coverage`
   已按行并行、单线程按序写 TSV（1 线程 123.08 s / 8 线程 19.29 s，SHA `9683ddef…`）；
   `line_monodromy` 集成测试 8 线程 11/11、4.67 s（旧 26.3 s）。
4. **✅ `t=0/1/2` 形式值的 API 语义**（= §2 A）：`LineSubduction::parameter_kind()`
   以 `t·(a-v) ∈ L*_parent` 的精确判定标记增强小群点的形式诱导；永久测试覆盖 `t=0,1/2`
   与非退化对照值。**R8 起它对外的读数是 `SubductionReport::parameter_kind()`**
   （`irrep::subduction_api`，参数化请求）。完整表 gate 仍未累计整表的类型标签分布；
   类型标记不填补目标字符缺失，也不声称有外部 oracle。

### 3d. R9 磁输入契约（第 1 增量已交付，先读这一条）

**交付**：新模块 `irrep::magnetic_embedding`（R9 stage 1），把"一个磁空间群（UNI）"变成
**精确**操作集并**证明**它是群：`MagneticOperation`（`Rat` 平移 + `timerev`）、
`MagneticOperationSet`（`operations` 按数据库原序 + `classes` 模平移格每类一个代表元）、
`compose`、`translation_lattice`、`canonical_translation`、`verify_group`
（先用生成元做 BFS 闭包覆盖全部类 ⇒ 恒等/闭合/逆元都成立；再证明单位类构成子群、
反幺正类构成它的**单个**陪集）、以及 **`verify_against_database`**（重新读一次数据库逐项比对）。
**实测（全部 230 个 SG 的磁 isotropy 表）**：**16,721** 行 → **1,421** 个 UNI；
数据库列出 **29,457** 个操作 → 模平移格 **19,815** 个类；**402** 个 UNI 因带心而冗余列出
（类数 < 操作数）；最大 384 操作 / 96 类；单位子群指数 `{1: 230, 2: 1,191}`；
平移分母直方图（按分量）`{1: 47084, 2: 32525, 3: 1556, 4: 6936, 6: 270}`（最大分母 6，
精确契约从不四舍五入）；`verify_group` 与 `verify_against_database` 对 **1,421/1,421** 全部通过。
**这一轮钉住的契约事实**（都写进模块文档）：① 数据库的操作是**模自身平移格**给出的——
UNI 3 的 `(E|1/2, T)` 平方得 `(E|1)`，而 `1` 是该群的格矢，所以它**就是**恒等类；
② 带心群会把同一类的两个代表元都列出来（UNI 20 的 `(E|0)` 与 `(E|1/2,1/2,0)`），
所以"操作数"与"类数"必须分开暴露，群结构断言只对**类**成立。
**第 15h 轮审核（r9a，独立审核方）**：全部数字与语料级结论复现（它自己做**全对** O(n²) 闭包，
19,815 类 / 29,457 操作 **0 violation**；范围无关的独立 coset 枚举与模块 canonical **0 分歧**；
六种数据库变异 1,421/1,421 或 1,420/1,420 被抓）；两条**潜在**缺陷与两条措辞过头已修：
① **证明写法**：BFS 生成论证在语料上成立（有限子幺半群即群），但隐含假设"抽出的纯平移构成
真正旋转不变的格"而未检查——`verify_group` 现在改为**直接的全对闭包 + 恒等类存在 +
逐类幂回到恒等（顺便给出逆）**，并新增显式 **平移格旋转不变性**检查（`LatticeNotRotationInvariant`），
合成见证：`{(E|1/3,1/3,0), (R_3cycle|0)}` 的列出乘积会闭合、但格不被 R 保持 ⇒ 必须拒绝；
② **归约范围**：旧 `canonical_translation` 用固定系数范围 `-2..=2`，理论上不够（`1/2` 模 `1/6`
需要系数 3，审核方给出反例），现改为**范围无关**的精确 BFS（在公分母的有限环面里走完整个
coset 取字典序最小），并把该反例钉进回归；③ **限界措辞更正**：不是"群公理查不出改平移"——
**非自洽**的平移改写会被 `MetadataMismatch` 抓住（实测 UNI 20 op1、UNI 24 op2/op3），
只有**自洽的**格重标定才隐形；整体翻转也不是对任意二阶群都隐形（17 个被引用的二阶 UNI 里
16 个被 `NotAGroup` 拒绝，唯一的字面 `{E,T·E}` 集合 UNI 2 **不在**被引用集合里；审核方实测
**517/1,421** 个被引用 UNI 在刷新元数据后能通过整体翻转——隐形面比原先写的**更宽**，不是更窄）。
凡公理隐形的情形都只能靠 `verify_against_database` 抓住，这正是 R9 验收要求"操作集逐项与磁
oracle/独立数据库来源对齐"的原因。**未做（stage 2）**：经 `basis`/`origin`
构造**母群帧**嵌入、磁闭包/逆元/单位子群/反幺正陪集在母群里的**包含**校验、setting 校验，
以及 Type-I/III/IV 固定例与全 16,721 记录的覆盖统计。
**测试**：`tests/magnetic_embedding.rs` **6** 项（全语料普查 + 数据库锚定、纯幺正与带反幺正见证、
四类变异（单点翻转 / 整体翻转 / 平移改写 / 顺序交换）、磁乘法与 `T²` 类身份、**归约范围无关**
（含 `1/2` 模 `1/6` 反例与 ±4 平移不变性）、**格旋转不变性**合成见证）。 **干净树电池**：`target/logs/r9b/summary.txt`
（`revision 9987263 dirty-files 0`）**727 passed / 0 failed**、44 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。 **干净树电池**：`target/logs/r9a/summary.txt`
（`revision 34352e3 dirty-files 0`）**725 passed / 0 failed**、**44** 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。

**R9 stage 2a（记录几何 + 跨表锚点 + 母群包含度"测量"）**：新增 `MagneticGeometry`（精确
`basis`/`origin` 与格指数 `|det|`）、`geometry_of`、`compare_with_ordinary_geometry`
（Agree / BasisDiffers / OriginDiffers / BothDiffer / NoOrdinaryRow / NoOrdinaryIrrep）、
`MagneticGeometry::spans_same_lattice_as`（**setting 无关**的"同一格"判定：双向换基皆整）、
`measure_parent_containment`、`embedded_translation_lattice` 与 `GeometryError`。
**实测（16,721 行）**：格指数分布 `{1:2064, 2:4859, 3:667, 4:5483, 6:496, 8:2146, 16:413, 32:593}`
（最大 **32**）；origin 分母 `{1:7849, 2:4691, 3:297, 4:2969, 6:133, 8:687, 12:95}`；
与**普通 isotropy 表**按方向标号比对：有标号普通行 **15,239** 行，其中 **15,239 行（= 全部
有标号行）两表描述同一格**（setting 无关口径；**第 15i 轮审核修正**：原报 12,893 是
`spans_same_lattice_as` 把换基乘在了**列**上得到的数，见下面的 P1；修正后 0 假阳性），
逐项比较则是 agree 8,287 / basis_differs 3,852 / origin_differs 600 / both_differ 2,500 /
无普通行 1,482（差值是**合法 setting 选择**，见证 SG 1 `GM1` `P1` UNI 1：普通行取恒等基，
磁行取单模旋转基，指数同为 1）。
**这一轮最重要的实测结论（决定了 stage 2b 的形态）**：两个数据库的操作**都在常规（含心）
设置**里（实测纯平移列含心矢：SG 88/142 有 `(1/2,1/2,1/2)`、SG 227 有三个面心矢；审核方
对 230 个母群与全部 1,651 个 UNI（含 230 个未被引用的 grey）复跑，**0 例外**），而记录的
`basis`/`origin` 是母群**初基**帧。于是朴素的 `M = basis^T` 映射**不能**普遍落回母群：
初基母群 9,726 行里 **33,894/48,618** 个单位类在母群内，含心母群 6,995 行里 **13,918/35,471**，
**224 个母群**至少有一个单位类不在母群里（首个见证 SG 3：**18/31**）。
**第 15i 轮审核更正归因（重要）**：这 224 个里 **143 个是初基母群**、81 个是含心母群，所以
"初基帧 vs 常规设置"**不是**唯一原因——SG 3 本身是初基群，其每行映射后旋转全部为整、**只有
平移**落不回去，即真正原因是"磁群表格设置/代表元与记录的 basis/origin 之间的**一般 setting
不匹配**"（含心只是其中一类）。stage 2b 的计划不变：按**候选 setting** 搜索（有符号置换 +
磁群晶格正规化子，带分母）把两者对齐，用"映射后旋转为整 + 单位类落在母群里 + 反幺正旋转在
母群旋转集内 + 类结构保持"筛出唯一约定，多解报歧义、无解报不包含（普通分导的
`SubgroupEmbedding` 已在做同样的事）。**只有**这种包含才是正式断言；stage 2a 只把包含度当
**测量**暴露（`ParentContainment` 的四个计数），不做断言。
**第 15i 轮 P1（已修）**：`spans_same_lattice_as` 原先算的是 `self⁻¹·other` / `other⁻¹·self`
（**列**格相等），而 `basis` 的**行**才是格矢（`map_matrix = basis^T`），正确判据是
`other·self⁻¹` / `self·other⁻¹`，两者在每个 `|det| > 1` 的行上不同。后果：12,893 是列格口径，
有 **2,346 个假阴性、0 假阳性**；见证 SG 1 `X1` `P1`（UNI 3）磁基 `[[0,0,1],[0,1,0],[-2,0,0]]`
与普通基 `[[2,0,0],[0,1,0],[0,0,1]]` 同是 `2Z×Z×Z` 而旧函数返回 false（单行取负也在 1,351 行
被误判）。修法即上面的换序，并补两条常驻测试：该见证 + 负对照（`diag(1,1,2)` 必须拒绝），
以及**独立口径**的交叉验证——对全部 15,239 个有标号对，用 `canonical_translation` 的
"逐行落在对方格里"（与矩阵求逆完全不同的代码路径）重算，必须逐行一致。审核方另外实测：
单行取负只改变**逐项**判定的结论（逐项比较本就是字面比较，符合设计），而 setting 无关判定
修正后接受它；真正的整数 origin 平移 `[x+d,y,z,d]` 下包含度不变（172/172），字面的
`[x+1,y,z,d]` 是 `+1/d` 平移（只在 `d=1` 时是整数）；`[x,y,z,2d]` 对 5,344 个非零 origin 行
被抓、2,943 个零 origin 行正确地不受影响。**测试**：`tests/magnetic_geometry.rs` **6** 项（几何普查 +
两表锚点、格判定解释逐项差异的见证 + 第 15i 轮的反例与负对照、四类篡改被抓（改 origin /
改 basis / 奇异基 / 坏分母 / 坏父群）、包含度测量钉值、嵌入格恰为像格、**setting 无关判定
与独立 membership 口径在全部 15,239 个有标号对上逐行一致**）。 **干净树电池**：`target/logs/r9d/summary.txt`
（`revision 5272ff0 dirty-files 0`，即 15i 的 P1 修复后）**733 passed / 0 failed**、45 个测试壳、
三 TSV 仍钉住（4 == 8）、`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty`
全 exit 0；修复前那一档是 `target/logs/r9c/summary.txt`
（`revision 7b3e555 dirty-files 0`）**732 passed / 0 failed**、**45** 个测试壳（新增
`magnetic_geometry`）、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。

**R9 stage 2b 尝试（未收敛，如实记录，先读这条再动手）**：新 API `search_parent_setting` +
`SettingSearchReport`（候选族 = **48 个有符号置换 × 磁群自身的带心矩阵 C**，C 从该 UNI 自己的
纯平移读出，不猜 Bravais 型；判据 = 映射后旋转为整 + 单位类落在母群内（mod 母群格）+ 反幺正
旋转在母群旋转集内）。**实测（16,721 行）**：存活直方图
`{0: 10308, 2: 96, 3: 2, 4: 221, 6: 5, 8: 1433, 16: 1898, 24: 33, 32: 62, 48: 2663}`
——**没有任何一条记录唯一存活**（众数 48 = 全存活），另有 **10,308 条 0 存活**。⇒ 这个候选族
**不能**当判定程序，**stage 2b 未完成**，账本与代码文档都写明"不得据此声称父子包含已验证"；
该 API 只作为**诊断仪器**并钉住直方图（`tests/magnetic_geometry.rs` 第 7 项）；**第 22 轮更新**：判定改由 `parent_embedding_verdict` 给出，见本节末尾的第 22 轮条目。两个失败模式各有
常驻见证：**SG 3 UNI 24**（0 存活，且朴素映射已经缺类）与 **SG 1**（48 全存活——P1 母群没有任何
鉴别力）。**下一步（不许再猜候选族）**：改用**独立的 setting 表**——`scripts/data/spglib_magnetic_provenance_v1.json`
已含 spglib 的 `msg.alternative_transformations[uni][18][7]`（1652×18×7；Rust 侧**尚未**使用，
`scripts/extract_spglib_magnetic_provenance.py` 只冻结了它）。**布局已在同仓库的 loader 里钉住**
（本轮实测，更正"布局未知"的旧说法）：`scripts/spglib_magnetic_provenance.py` 的
`_validate_alternatives` 要求每个槽的 7 个整数是**以 0 终止的操作编码**（非零项须满足
`0 < code < SPACE_OPERATION_SCALE`，尾部必须为 0），`MsgProvenance.std_transformations(uni, hall)`
把它们解码成 `(identity,) + tuple(_decode_operation(code))`，即**Seitz 操作序列**（`ExactSeitzOperation`
带 `rotation` 与 `translation_numerator/12`）；实测 1652 个 UNI 里 **122 个**有非零替代变换、
共 **43** 种不同的非零槽值（例如 UNI 3 的 `[30, 90, 111, 810, 2301, 6831, 0]` 是 6 个操作编码）。
所以 stage 2b 的候选族应当**来自这份数据**（逐 (uni, hall) 的替代设置操作 + 必要的残余
orientation），用包含关系筛选，而不是靠猜；若该数据仍不足以唯一确定，则退回用"普通 isotropy 表
同方向记录 + 磁群单位部"做交叉锚定，仍不许猜。

**第 15j 轮（第二批判定，未收敛，先读）**：① **数据源的替代设置对失败见证为空**——实测
`std_transformations(uni, hall)` 在 UNI 24/741/1221/1630/1 的全部 hall 上**只有恒等**（10 行输出
全是 index 0），即这批失败见证在该数据里没有可用的替代设置；② **把候选族扩到"记录晶格的全部
小幺模基"仍不收敛**——候选 = `A=(W·C·U)^T`，U 跑遍元素 ∈ {-1,0,1} 且 det=±1 的**6,960 个**幺模
矩阵，再乘上 10 种变体（映射取 A 或 A⁻¹ × origin 取 `o / −A o / −o / A o / 0`，比较改为 mod
**母群格**而非 mod Z³），实测 12 个见证里 **SG 3 UNI 24、SG 88 UNI 741、SG 142 UNI 1221、
SG 227 UNI 1630、SG 167 UNI 1333 仍是 0 存活**（而宽容的母群如 SG 1/SG 2 是 6,960 全存活、
SG 14/194 是 24、SG 221 是 48）。**自我更正（同一轮内，先读）**：上面那句"障碍是结构性的"**只对 1/5 个见证成立，已撤销一半**。
按 (a) 做了**构造式**求解（不再从 5 个候选里挑）：对候选 A，取单位类的**锚点**方程
`(I − R_p) δ = τ_p − A τ` 做精确高斯消元（含自由方向枚举），解出 δ 后再**逐类验证**。结果：
**把那个"带心因子"C 去掉（即 A = (W·U)ᵀ，C = I）后**，UNI 1333（parent 167）得 **12** 组 (A, δ) 解、
UNI 741（88）**16** 组、UNI 1221（142）**16** 组、UNI 1630（227）**48** 组——其中 1333/741/1630
的首个解 δ 是整数向量（≡ 记录 origin，无需额外平移），1221 的首个解带非整数分量
`(−2, 1/2, 3/4)`（记录 origin 为 0，**确实需要额外平移**）。⇒ 先前宽搜索里"0 存活"的
**主因是我乘了一个错误的带心矩阵**（实测 UNI 1333 是**反向菱形**心 `(1/3,2/3,2/3)`/`(2/3,1/3,1/3)`，
而我硬编码的 R 矩阵对应另一取向；UNI 24 是 C 心、741/1221 是 I 心、1630 是 F 心），
而不是"这些磁群根本无法嵌入"。**只剩 SG 3 UNI 24 一个见证**在 6,960 个幺模基 × 自由 δ 下仍
**0 解**——它才是当前真正的单点障碍，下一步就查它（C 心磁群的带心约定是否应写成另一种矩阵/
转置，或 SG 3 的母群操作来源帧与 ISO 设置不一致）。因此 stage 2b 的正确形态已经浮现：
`A=(W·U)ᵀ`（U 小幺模）**＋构造式解出的 δ**（或验证记录 origin），再谈唯一性与覆盖统计；
**不要再乘未经钉住的带心矩阵**。

**第 15k/15l 轮（独立审核，已接受，代码与账本都已按它改正）**：审核方用**不依赖矩阵求逆**的
SNF/HNF 方法确认 r9b 修复（15,239/15,239 一致、0 分歧、42 个负对照 0 假阳性），并**否证了
35d9e2d 的"结构性障碍"结论**：① **SG 167 UNI 1333 与 SG 142 UNI 1221 的恒等映射
（`A = Wᵀ = I`, `δ = 0`）就已把全部 36 / 32 个列出的操作映成母群操作**——根本不需要搜索；
② SG 88 UNI 741 与 SG 227 UNI 1630 在**去掉带心因子**后有精确 (A, δ) 解（分别 16 与 48 个
A-map）；③ 账本里那个"0 存活"**只有把磁群自己的带心矩阵 C 乘进去才会复现**（7 种 C 变体
全部 0）；④ 只剩 **SG 3 UNI 24** 在任何族里都是 0（7 种 C 变体、X=I、6,960 个 U × {A, A⁻¹} ×
自由 δ），审核方还给出**奇偶性论证**：在 `A = U·Wᵀ` 模型下它列出的纯平移 `(1/2,1/2,0)` 被映到
`U·(−1,−1,1)`，三分量全偶 ⇒ `det U` 为偶 ⇒ 不可能属于 `GL₃(Z)`。
**据此的代码修正**：`search_parent_setting` 里那个带心因子已**删除**（基直接取记录的 basis 的
转置），并新增**常驻不变量测试**：只要朴素映射已经完整包含该记录（实测 **5,972** 条），搜索就
**必须**至少找到恒等候选——**0 条反例**（这正是能抓住那次 bug 的测试）。修正后的存活直方图
`{0: 10151, 2: 96, 3: 2, 4: 247, 6: 16, 8: 1429, 16: 1875, 24: 55, 32: 62, 48: 2788}`（仍**没有**
唯一存活），见证：UNI 1333 → **4**、UNI 1221 → **8**、UNI 1630 → **24**、UNI 741 → 0、
UNI 24 → 0、SG 1 → 48。**账本更正**：① 存活计数**不是**包含性证据（旧直方图把 1333/1221 的
"已包含"报成 0）；② 上一版撤销里写的"1333 得 12 组解"与"首个 δ"**不可复现**（审核方得 24 个
A-map，且首解依赖枚举顺序）——**这些数字不再引用**，只保留可复现的存活计数与不变量；
③ 审核方的口径里"每个列出操作都要映"与库的"每类一个代表元 mod 自身平移格"在 **39/16,612**
行上不同（全是带心群），已作为**约定差异**记录；④ 审核方**未跑**的：一次性全语料搜索、
被排除的 109 行、路线 (b)（用 spglib Hall 设置当母群操作源）、`U ∈ GL₃(Z)` 超出 {−1,0,1} 的部分。 **干净树电池（15k 修复后）**：`target/logs/r9g/summary.txt`
（`revision b1b0699 dirty-files 0`）**734 passed / 0 failed**、45 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0
（上面引用的 r9f 只覆盖修复**之前**的 `e253731`，15k 的改动由 r9g 承载）。

**第 15l 轮补遗（r9c 审核者的 ADDENDUM，已接受）**：它在**第二个 worktree** 上独立复跑了 15k 的
改动——新直方图 `{0: 10151, …, 48: 2788}` **逐记录完全复现**（16,721 行 **0 差异**、仍 0 唯一存活），
新回归 `the_setting_search_family_is_not_a_decision_procedure` 通过（含 `permissive == 5972`、
`contained_but_zero == 0`）、恒等映射见证 UNI 1333 → 4 / UNI 1221 → 8 全部复现；它**先在旧基上
跑新代码时在 919 行上不一致**，从而从**两侧**把"直方图变化来自基的改动"钉死。**遗留待钉项（重要）**：
`search_parent_setting` 与 `measure_parent_containment` 的包含判据是
`canonical_translation(diff, parents_pure_translations) == 0`；在**我们抽取的格**（母群纯平移生成）
下这等价于该格的成员资格，但审核方用**另一套**成员资格复算旧族得到
`{0: 9614, 8: 1336, 16: 1916, 32: 33, 48: 3822}`，与库的 `{0: 10308, …}` 不同 ⇒ **两者的"母群格"
必有一个不对**（我方抽取的纯平移是否恰好生成母群在**该设置**下的完整格，尚未独立钉住）。
这条连同 **SG 3 UNI 24 的 0 解**、以及审核方未跑的路线 (b)（用 spglib Hall 设置当母群操作源）
一并作为 stage 2b 的**下一步待办**；在此之前**仍不得**声称父子包含已验证。

**第 16 轮（本轮，两个开放项一个闭合、一个仍在查）**：
① **包含判据已闭合**：用**独立锚点**——空间群 Hermann-Mauguin 符号首字母（P/A/B/C/I/F/R）对应的
期望带心余集——与 `symmetry_operations_of(sg)` 的纯平移所生成的格做**逐余集**比对：**230/230
完全一致**（P149×指数1、A4×2、C16×2、F16×4、I38×2、R7×3，符号 vs 格的直方图也逐项相符，
0 不符）。⇒ 库的母群格是对的，`canonical_translation(diff, 母群纯平移)==0` **就是**母群格成员
资格；审核方那套"另一套 membership"（给出 `{0:9614,…}`）是它自己那一侧的问题，不是库的。
② **SG 3 UNI 24**：在**不加**记录格约束、只要求"旋转映进母群旋转集 + 单位类落在母群内"时，
整数 A（分量 ∈{−2..2}）+ 自由 δ 有 **320 组解**（首解 A=[[-2,0,-2],[0,-2,0],[-2,0,-1]]、
δ=(−1,−1,−1)）；但把"记录 basis 必须被实现"这一约束加回去（`A·L_M` 与记录格的关系）时，
**我这一轮的两版约束实现都不可用**：第一版把 `|det W|`（母群**初基**帧的指数）与在**常规**帧
里算出的磁群格指数相比（帧混淆），第二版用 `parent_primitive_basis` 自己拼 `W_conv = W·P`
时又给出**奇异矩阵**（行列式 0），因此两版的"0 解"**都作废、不作为结论**。正确做法是**不要
在探针里重推帧变换**，而是在模块里复用普通分导已经审计过的转换
（`isotropy::basis_in_parent_conventional` / `SubgroupEmbedding::from_isotropy_subgroup` 的同款
约定），再跑约束搜索。**因此 stage 2b 的下一步固定为**：把"记录 basis → 母群常规帧"的转换
**落进模块**（含单元测试：与 `basis_in_parent_conventional` 逐项一致、奇异/非整必须报错），
然后才重跑 (A, δ) 约束搜索与全语料覆盖统计；在此之前**仍不得**声称父子包含已验证。

**第 17 轮（本轮交付：常规帧转换进模块 + 测试；约束搜索仍未收敛）**：
① **已交付**（`src/irrep/magnetic_embedding.rs` + `tests/magnetic_geometry.rs`）：新增
`basis_in_parent_conventional` / `origin_in_parent_conventional`（**精确**把记录的
`basis`/`origin` 从母群**初基**帧换到**常规**帧，复用 `isotropy::parent_primitive_basis`
的约定，离网格即报 `ParentBasisOffGrid`、母群不可读报 `ParentPrimitiveBasisUnavailable`）与
`conventional_lattice_index`（返回 **`Rat`**：带心母群的常规格比初基格大，所以这个"指数"是
有理数，例如 SG 167/R 心的记录是 `1/3`）。**实测**：全 16,721 行与 f64 助手
`isotropy::basis_in_parent_conventional` / `origin_shift_in_parent_conventional` 逐项一致
（<1e-12，作为常驻测试）；常规帧指数直方图
`{1:3204, 1/2:707, 1/3:41, 1/4:262, 2:5575, 2/3:66, 3:667, 4:4223, 4/3:108, 6:496, 8:1333, 8/3:39}`
（钉住）；见证：UNI 1333 → `1/3`、UNI 1221 → `1/2`、UNI 741 → `1/2`、UNI 1630 → `1/4`、
UNI 24 → `2`、UNI 1 → `1`，与各自的带心类型相符。② **约束搜索仍未收敛（如实）**：
用 `A = S·(W_conv)ᵀ`（S 跑 48 个有符号置换）+ **精确解出的 δ** 跑全语料，得直方图
`{0:8965, 2:2, 4:364, 6:4, 8:1364, 10:1, 12:36, 14:2, 16:1776, 18:10, 20:3, 24:136, 28:1,
30:1, 32:60, 36:40, 40:3, 42:4, 48:3949}`、唯一存活 0；**但 5 个见证全是 0**，而审核方已
**证明** UNI 1333/1221 用**恒等映射**（`A = I`, `δ = 0`）就包含全部列出操作 ⇒ 这批记录的
表格操作**本来就在母群帧里**，所以候选族必须同时含**恒等映射**（以及普通有符号置换），
只按"记录 basis 的转置"造族会整批漏掉它们。⇒ **下一步**：把候选族定义为
`{I} ∪ {S} ∪ {S·W_primᵀ} ∪ {S·W_convᵀ}`（S 为 48 个有符号置换），统一用
"旋转映进母群旋转集 + 单位类落在母群格 + 反幺正旋转在母群旋转集内 **+ 记录格被实现**"
验证，再谈唯一性与覆盖统计；**本轮两次探针式改动都不作为结论**（一次族构造写坏、
一次超时前未收敛），已在代码里只保留**通过测试**的那部分。 **干净树电池（第 17 轮交付）**：`target/logs/r9h/summary.txt`
（`revision e1d1826 dirty-files 0`）**736 passed / 0 failed**（比上一档 734 多出**两条**新测试：
常规帧转换与 isotropy 助手逐项一致 + 未知母群必须报错）、45 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。
（同一轮的 r9f/r9g 只覆盖修复**之前**的修订。）

**第 18 轮（本轮交付：修正后的嵌入搜索进模块 + 见证/普查回归）**：新 API
`embed_in_parent_conventional(geometry, set) -> Vec<ParentEmbedding>`（`ParentEmbedding` =
`map`（**实际合成的映射**，`Mat3R`：对偶基带分母，`Mat3I` 装不下）、`shift`（**精确解出**并已
模母群格归约）、`kind`、`realises_record_lattice`）。候选族 = `S·B`，S 跑 48 个有符号置换，
B ∈ {`I`（**恒等在内**）、`W_primᵀ`、`W_convᵀ`、`W_prim⁻¹`、`W_conv⁻¹`}；判据 = 逐类旋转映进
母群旋转集 + 逐类平移满足 `A τ + (I − R_p) δ ≡ τ_p (mod L_parent)`（δ 由锚点类精确高斯消元求出、
核空间枚举后逐个验证）；**不含**任何带心因子。**实测（分层子集 = 每个母群每 20 条 + 6 个见证，
851 行，常驻测试钉住）**：见证 `(总解数, 实现记录格的解数)` =
**SG 88 UNI 741 (28,28)**、**SG 142 UNI 1221 (90,90)**、**SG 227 UNI 1630 (288,288)**、
**SG 167 UNI 1333 (24,0)**、**SG 3 UNI 24 (0,0)**、**SG 1 UNI 1 (240,240)** —— 前四个都**含恒等
映射且 δ=0**，正是第 17 轮"只按记录 basis 造族会整批漏掉"的那批，现已由模块 API 复现。
**仍不是判定程序（如实）**：851 行里 **260 行 0 解**、**503 行没有"实现记录格"的解**、
**唯一实现记录格的解 = 0 行** ⇒ 这个族太宽（宽容母群如 SG 1 有 240 个解），**不得**据此断言
"记录是/不是子群"。**唯一未解见证 SG 3 UNI 24 的诊断（已钉进测试）**：母群 P 1 2 1 只有恒等与
一个 2 重轴且**平移全为 0**，而记录的 2 重类带 `(1/2,1/2,0)`；48 个纯有符号置换里只有 **16 个**
通过旋转检验；第 16 轮的穷举（分量 ∈{−2..2} + 自由 δ）有 **320 组解**，所以这是**族的限制**、
不是"该记录不是子群"的证据；测试同时钉住"母群 2 个操作且平移全 0"这一前提。 **第 15m 轮审核（独立审核方，F1 重大 + 三条，已全部接受并修复；上面的 (240,240)/(28,28)/(90,90)/(24,0)
与 260/503 是修复前的数，已被下面取代）**：① **F1 行/列转置**：`realises_record_lattice` 用
`M⁻¹v`（记录的**列**格）判定，而 `basis` 的**行**才是格矢 —— 与 15i 的 P1 同类；审核方在
83,143 个条目上量到 **8,828 处不一致**，并预言见证 SG 167 UNI 1333 应为 **(24,24)**。已修为
`(M⁻¹)ᵀv`。② **"磁群自身的格"错把表格胞的 Z³ 单位向量也算进去**：对带心群（R-3c 等）这使
任何嵌入都不可能"实现记录格"；现在只用**纯平移**生成。③ **标志依赖构建方式而非映射**：同一
个恒等映射在不同 `kind` 下会得到不同判定，而映射的靶帧恒是母群常规帧；现在标志**只是映射与
记录的函数**。④ **枚举不完备**：δ 的核空间枚举原先截断在系数 −2..=2，漏掉有效 (map, shift)；
现在 `shift_coset` 在有限环面里把仿射集 `particular + ker(I − R_p)` **走到闭合**（含半步），
不必猜范围。**独立佐证**：审核方的穷举网格此前发现库漏了 SG 88 UNI 741 的 **+4** 与
SG 142 UNI 1221 的 **+6** 对 —— 修复后正是 **32** 与 **96**；1333 也如其所料变成 **(24,24)**。
**修复后的新钉值（分层子集 851 行）**：0 解行 **259**、无"实现记录格"解的行 **347**、
**唯一实现记录格的解仍为 0 行**；见证 `(总解数, 实现记录格的解数)` =
**SG 1 UNI 1 (1920,1920)**、**SG 88 UNI 741 (32,32)**、**SG 142 UNI 1221 (96,96)**、
**SG 167 UNI 1333 (24,24)**、**SG 227 UNI 1630 (288,288)**、**SG 3 UNI 24 (0,0)**。
审核方另已确认（其独立校验器）：六个见证 + SG 2/SG 14 返回的每一对 (map, shift) 都满足逐类条件，
`map` 确为 `S·B`、`shift` 确是所在 coset 的字典序最小代表。**仍未变**：族依然**不是**判定程序
（唯一实现记录格的解 = 0），SG 3 UNI 24 仍 0 解。

**第 15m 轮最终报告的补充（已全部落实，2026-10-02）**：① **健全性**：审核方用它**自己**的有理算术
与逐操作校验器审计了 **970** 条返回项 —— 全部满足逐类条件**并且**满足更严的"每个列出操作都要映"，
每个 `map` 恰为 `S·B`、每个 `shift` 恰为所在 coset 的字典序最小代表；没有任何库返回项落在它的
穷举网格之外（0 假阳性、0 map 级假阴性）。② **完备性已由它交叉验证**：`shift_coset` 修复后，
它的穷举网格与库在 **6 个见证中的 5 个上逐对一致**（32/32、96/96、288/288、24/24、0/0）；
唯一"不一致"的是 SG 1（自由 δ）：它按 1/q 网格采样得 122,880 个点，而库给的是**有限 coset 代表元**
（1920）——这是**计数口径**差异，不是漏解（库的值是仿射集在环面里的闭合枚举，连续统本身不可枚举）。
**更正**：先前账本写"SG 1 有 240 个解"是**截断后的采样数**，不再引用。③ **SG 3 UNI 24 的结论要
加强而非削弱**：审核方复核第 16 轮的穷举 —— 320 个小整数映射（分量 ∈{−2..2} + 自由 δ）中有
**144 个同时"实现记录格"**（见证 `A=[[0,0,-2],[0,-2,0],[-2,0,-2]]`、δ=0，逐类复验通过），
所以"族的限制、不是'该记录不是子群'的证据"这句**成立而且偏保守**：**确实存在小的显式嵌入**，
只是不在当前候选族里；而"自然的幺模扩展 `S·B·U`（6,960 个小 U）"仍是 **0**。④ **标志措辞更正**：
`realises_record_lattice` 的定义是**群纯平移**的像落在记录格（行约定），代码、文档与账本已统一为
此；审核方实测两种读法的差别是 **347（纯平移）vs 422（把表格胞的 Z³ 也算进去）**行无解，
并指出我先前给的理由（"否则带心群永不可能实现"）**不是它测到的现象**——排除 Z³ 的真正理由是
"Z³ 是该设置的规范（gauge）产物、不是对称平移"。代码文档注释已按此改写。

**第 19 轮（本轮交付：公开校验器 + 显式嵌入见证）**：新增
`verify_embedding(geometry, set, map, shift) -> Result<(), GeometryError>`（`NotInParent` 携带
UNI 与出问题的旋转），把搜索内部用的判据对外暴露，任何来源的 (map, shift) 都能被验证或否证。
**常驻回归**（`tests/magnetic_geometry.rs` 第 13 项）：SG 3 UNI 24 上同时钉住三件事 ——
① `embed_in_parent_conventional` 返回**空**（族不含它）；② 审核方给出的**小显式嵌入**
`A=[[0,0,-2],[0,-2,0],[-2,0,-2]]`、δ=0 **通过** `verify_embedding`；③ **恒等映射被拒绝**
（负对照：母群 2 重轴平移为 0，而记录的 2 重类带 `(1/2,1/2,0)`）。这条把"族限制、不是'记录不是
子群'"从措辞变成**可复现的对象**。 **第 15n 轮审核（独立审核方，F1 重大 + 三处措辞，已全部接受并修复）**：
① **1(a)–(c) 已确认**：它用自有精确算术在**全部 278,357 条**返回项上复算 —— 行约定 `(M⁻¹)ᵀv`
**0 处不符**（相对旧的列约定有 2,430 处）；683/851 个记录格**不含 Z³**，若强行要求 Z³ 会有
206,358 条翻转 ⇒ 只用纯平移这一修正**是实质性的**；12,681 个经多种 `kind` 到达的映射里
**0 个**出现标志冲突。② **1(d) 部分成立、措辞过头**：走查终止、半步在（分母 2/4），六个见证
的 552 对全部通过更严校验，1/4 网格找不到库漏掉的有效 shift；但**核非零时仿射集是连续统**，
所以 `shift_coset` 的"走到闭合/完备"是**过头**的 —— 它是步长集 `{±1,±1/2}` 给出的**有限样本**
（SG 1 每个映射 8 个 vs 1/4 网格 64 个，多出的都落在已实现的像集上）。文档已按此改写。
③ **F1（重大，我第 18 轮引入）**：`embedding_is_consistent` **跳过反幺正类**，所以返回项只安置
了**幺正部分**；用也检查反幺正类的严格校验器复核，**278,357 条里 128,354 条（46.1%）不成立**，
最小反例 **SG 6 UNI 29、`map=I`、`δ=0`**（其 primed 类 `(m|(0,1/2,0),T)` 的像是 `(m|(0,1/2,0))`，
不是母群操作）；代码注释"Check every class"与事实不符。**已修**（反幺正类走同一条平移方程；
时间反演不改变平移方程），并补常驻回归 `the_antiunitary_classes_are_checked_too`（该反例必须被
`verify_embedding` 拒绝、且不得出现在搜索返回里；同时断言**每一个**返回项都通过公开校验器）。
**重钉数值**：分层子集 851 行，0 解行 **259 → 402**、无"实现记录格"解的行 **347 → 416**、
**唯一实现记录格的解仍为 0**；六个见证的 `(总解数, 实现记录格)` **不变**（1920/32/96/24/288/0）。
④ **账本更正**：（i）先前 15m 补记里"320 个小映射中 **144** 个实现记录格"**不可复现** ——
审核方两套独立实现都给 **240**（见证映射本身没错），已改为 240；（ii）同处"库的值是仿射集在
环面里的闭合枚举"在退化（核非零）情形**是错的**，已按 ② 改写；（iii）同处①的"每个列出操作
都要映"审计**不能推广** —— 正是 F1 的反例，已注明它只覆盖被审计的那 970 条。
⑤ **SG 3 UNI 24 的结论被加强（标签已按 15o 更正）**：审核方复核了奇偶性证明（`A = U·Wᵀ`，U 幺模时
纯平移 `(1/2,1/2,0)` 迫使 U 的列和 ≡ 0 mod 2 ⇒ det U 偶 ⇒ 不可能），48 个有符号置换与 6,960 个
元素 ∈{−1,0,1} 的 U **全 0 通过**；**320 个小整数映射**（分量 ∈{−2..2}）满足**严格判据**
（四类全部安置，1/24 细化下不变；修复前只查幺正类的口径是 992 条）；**第 15p 轮更正（L4；条件名在第 20 轮更正）**：
把 **1,984 个**通过旋转检验的映射**筛到 320 个**的条件**不是**"记录格映进母群格"——
SG 3 的记录行格是整数格、A 也是整数矩阵，`A L_record ⊆ Z³` **是**空条件——而是**磁群自己的纯平移**
`(1/2,1/2,0)` 的像落在母群格内；两个 320 集合重合，所以**数字不变、条件名错了**
（第 20 轮的 `realises_record_lattice` 已把"记录格实现"改成双向相等）；其中 **240 个**额外满足
**记录格实现** ⇒ **UNI 24 在合适 setting 下确实是子群**，账本措辞"族限制"成立且偏保守。

**第 15o 轮复核（独立审核方，修复获确认 + 两条新发现，均已处理）**：① **反幺正修复获确认**：
它用**自写**的逐类校验器（含 HNF 格成员资格）在 851 行子集上检查**全部 150,003 对**返回项，
**0 反例**；把"跳过反幺正类"在私有副本里复原后（环境变量 A/B、同一二进制）搜索恰好返回旧的
**278,357** 对、其中 **128,354 = 46.1113%** 被拒（首个失败正是 SG 6 UNI 29 `(I,0)`），修复后的
集合是**真子集**（0 个新对）⇒ 缺口确由该修复闭合。② **重钉数值全部复现**：851 行 / 402 / 416 /
0 唯一实现 / 六个见证元组；它用 Python 独立重聚合（新 18 s、旧 ~40 s）。③ **账本数字核实**：
240 可复现、144 不可复现；`shift_coset` 的"有限样本而非闭合"与代码一致（SG 1 UNI 1 每映射
8 个 shift vs 1/4 网格 64 个，64 个全部可用且**像集相同**）；402/416 与见证不变确认；⑤ 的
**标签**已按其指出更正（见上）。④ **证据确认**：`r9m` 头部/47 壳/741-0（从 `pool/` 重聚合、**47** 个文件无 FAILED；
第 15p 轮 L5 更正：先前写"48 个文件"是错的，48 属于 `r9o`）/`VERDICT complete`/门禁 exit 0；三 TSV sha256 在 4 与 8 线程副本上相同；
主检出干净；在**未打补丁的原始源**上私有复跑两个磁性测试壳 = **20 项 0 失败**。
⑤ **它指出的残余风险已修**：旧的 `search_parent_setting` 与 `measure_parent_containment` 对
**反幺正类只查旋转**（计数器命名诚实，但文档里"落在母群 grey 群里"的括注不由旋转检查蕴含，
不变量里 `permissive` 也用的是弱口径）。**已修**：两者现在都安置反幺正类（旋转**和**平移方程）；
`ParentContainment` 新增 `antiunitary_classes_in_parent`（完整安置）并保留
`antiunitary_rotations_in_parent`（仅旋转，注明它**不**表示包含）；**旧直方图重钉**为
`{0: 10524, 2: 120, 3: 4, 4: 237, 6: 14, 8: 1414, 16: 1623, 24: 54, 32: 47, 48: 2684}`、
`permissive` **5972 → 5818**；`contained_but_zero` 的 **115** 是**中间口径**（搜索已改严、准则仍弱）
下的读数 —— **修前**的代码本身是 **0**（恒等候选满足当时的弱检查），修后仍是 **0**（第 15p 轮
L3 更正措辞）⇒ 不变量在两种口径下都由 5,818 条记录实际行使，且有牙齿（用仅旋转的计数会得
5,972 并使测试失败）。⑥ **它另记录的边界（非本修复缺陷）**：
150,003 对里有 **1,728 对**在更严的**逐操作**口径（要求**每个列出操作**都安置，而非每类一个
代表元）下失败，**全部 `realises_record_lattice = false`**、集中在 6 个带心行（UNI 20/22 @
SG 211/217/218/224/199/214），**第 20 轮更正**：当时把根因写成"映射没把磁群自身的平移格送进母群格 —— 这正是公开标志
报告的内容"，这是**逆命题误用**：`realises_record_lattice` 的靶是**记录格**、不是母群格，
第 20 轮给出合成反例（SG 5/UNI 20、`W=2I`、`A=I`：整群包含成立、源格与母群格相同，标志却是 false）。
这些行的直接事实仍然成立（列表里的冗余代表元没有被安置），但"标志=false ⇔ 自身格没进母群格"
不成立；两个量现在分别是**包含闸门**与**格相等标志**，见第 20 轮条目。
**第 15p 轮复核（独立审核方，1–3/5 全 PASS，第 4 项 5 处措辞已修）**：① **旧路径修复获确认**：
它自带精确有理算术、自写伴随矩阵（2 万矩阵自测）、自写 HNF 格成员资格（2 万向量与库的 BFS
对照）、自写 48 候选族与安置方程；在**全语料 16,721 行**上其存活计数与库**逐条相等**，六个
`ParentContainment` 计数**逐条相等**（`survivor_mismatch 0 containment_mismatch 0
identity_mismatch 0`），并用"只记录不改判"的私有补丁复核了**每一个**报告出的存活映射：
**170,196 个映射、0 个不成立、0 个集合差异**；HM 带心字母 vs 库的纯平移锚点 **230/230**。
② **重钉数值全中**：直方图逐项、`unique 0`、`permissive 5818`、`contained_but_zero 0`、
见证 4/8/0/24/0/48；弱口径复现历史 5972/115。③ **不变量成立**：朴素映射**就是** `S=I` 的族成员
（`base = basisᵀ = map_matrix`），搜索判据与测量判据同一段计算 ⇒ "朴素严格完全包含 ⇒ 必有存活"；
实测 `identity_mismatch 0`、5,818 条记录实际行使该不变量；**牙齿的边界（如实记录）**：第 15k 的
基族错误会让它在 **413** 条上触发，但**只删掉恒等成员不会触发**（那 5,818 条都还有别的存活候选）。
④ **账本 5 处措辞已修**（它逐条给出，均非功能缺陷）：L1 `ParentContainment` 的**类型级文档**仍
把"仅旋转"计数说成"磁群落在母群 grey 群里"（与新字段文档矛盾）→ 改为明确它**不**蕴含包含；
L2 `SettingSearchReport` 文档里的 **436** 是弱口径，严格口径为 **413** → 已改；
L3 账本里"修前 115"是**中间口径**（搜索已改严、准则仍弱），**修前代码本身是 0** → 已改；
L4 15n ⑤ 说"记录格映进母群格对 SG 3 是空条件"**是错的** —— 在修正后的"只用纯平移"定义下它把
**1,984** 个通过旋转检验的映射筛到 **320** → 已改；L5 `r9m` 是 **47** 个文件（48 属于 `r9o`）→ 已改。
⑤ **证据 PASS**：`r9o` 头部/48 壳/741-0（从 48 个 pool 日志重聚合）/`VERDICT complete`/两门禁
exit 0；主检出干净；在**未打补丁**的私有树上重跑两个磁性壳 = **20 项 0 失败**；三 TSV sha256
两种线程副本一致；`r9n`（`dirty-files 1`）**明确不引用**，§3d 引用的每个电池都是 `dirty-files 0`。
它另独立复现 SG 3 UNI 24：{−2..2}⁹ 的 1,953,125 个映射里恰好 **320** 个通过严格安置。 **干净树电池（15p 的 5 处措辞修正之后，当前最新）**：
`target/logs/r9p/summary.txt`（`revision 581cdb7 dirty-files 0`）**741 passed / 0 failed**、
48 个测试壳、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0（本条引用本身是纯文档提交，
不再单独跑电池）。

**第 20 轮（本轮交付：完整平移格闸门 + 记录格相等标志 + 反例回归）**：第 15o 的独立审核发现
`verify_embedding` 只检查 `set.classes`，**没有检查完整源平移格的像**；本轮的独立事实性复核
（`target/fact-review/REVIEW.md`）又给出**语料内**反例。已修：

① **完整包含闸门**：新增 `full_translation_lattice`（`L_M = Z³ + span_Z(列出的非零幺正纯平移)`；
`canonical_translation` 本就隐含模 Z³）与 `source_lattice_lands_in_parent`，**公开验证器与搜索共用**，
要求 `A L_M ⊆ L_parent`。语料反例一：**SG 143 `M1/S1` UNI 1**（`src/irrep/generated_data.rs` 第 1031508–1031517 行，
记录基 `W=[[0,0,1],[0,2,0],[-2,0,0]]`）——搜索曾返回 `A=W⁻¹`、`δ=0`、`PrimitiveDual`、`flag=true`，
`verify_embedding` 也通过，但 `A e₂=(0,1/2,0)` 不属于 `L_parent=Z³`，而该群只有一个类 ⇒ 类方程恒真。
反例二（更小）：SG 1/UNI 1 取 `A=I/2` 过去同样通过。这与普通分导
`docs/subduction-conventions.md` §15 已修的 `L_H ⊆ L_G` 是**同一类缺陷**（那里的见证
`U=diag(2,1/2,1)` 把 `(1,0,0)` 送到 `(1/2,0,0)`）。
② **`realises_record_lattice` 改为格相等 `A L_M = L_record`**：正向 = 完整源格生成元的像落在记录行格
（`(M⁻¹)ᵀv` 整，行约定）；反向 = 记录行格经 `A⁻¹` 回落到 `L_M`。旧定义只查列出的生成元、只查正向
⇒ 对不列纯平移的集合**真空为真**：语料反例 SG 1 `Z1/P1` UNI 3，整数映射
`A=[[0,-1,0],[0,0,2],[1,0,0]]` 把 `e₁` 送到 `e₃ ∉ L_record`，旧代码报 true。反向也不可省：
合成 SG 5/UNI 20 `W=2I`、`A=I` 的见证里整群包含成立但 `flag=false`（这正是"false ⇒ 源格没进母群格"
这一**逆命题不成立**的见证）。分层子集上这两个方向的判别力是实测的：
正向半边的行/列约定在 **32,494** 条返回项上给出不同答案，其中 **23,262** 条的**最终 flag** 不同
（另 9,232 条的 flag 本就被反向包含判为 false）；去掉反向包含会让 **7,688** 条的 flag 翻转。
测试侧逐条重推与实现**逐条相等**（0 处不符；反向半边用的是与生产 `in_lattice` 同一原语
`canonical_translation`，是表达式级的独立重推，不是成员资格原语的独立实现）。
③ **口径修正**：`translation_lattice` 文档里"反幺正纯平移不存在"**是错的**——语料确有 `(E|τ,T)`，
其平方给出幺正格矢，常驻测试对其计数并断言 > 0；`embedded_translation_lattice` 改为映射**完整**格
生成元；`EmbeddingKind` 的 "dual" 文档改为实现实际构造的矩阵 `W⁻¹`（代码是 `(Wᵀ)⁻ᵀ`；账本旧写
`W⁻ᵀ` 已在 `3e4cbbb` 更正）；`shift_coset` 的"每个三维旋转核都非零"改为"每个**固有**旋转"
（`R=−I` 时 `ker(I−R)=0`，该分支其实是精确解）；`measure_parent_containment` 与
`SettingSearchReport` 明确写成**原始帧、类级**的诊断读数，不做包含断言。
④ **钉值（分层子集 851 行；全新 cargo 构建的运行）**：返回条目 150,003 → **137,875**；
不同 `(记录,map,shift)` **76,291**、不同 `(记录,map)` **17,517**；0 解行 402 → **406**、
无"实现记录格"解的行 416 → **446**、唯一实现仍 **0**；六个见证 `(总, 实现)` 全部不变：
SG 1 UNI 1 (1920,1920)、SG 88 UNI 741 (32,32)、SG 142 UNI 1221 (96,96)、SG 167 UNI 1333 (24,24)、
SG 227 UNI 1630 (288,288)、SG 3 UNI 24 (0,0)。**851 行的每一条返回项**都在测试里用公开 API
（`basis_in_parent_conventional` + `full_translation_lattice` + `canonical_translation`）**重新推导
flag 并逐条相等**，同时逐条过 `verify_embedding`——这条给"行→列约定"和"只查正向"两个变异以牙齿。
⑤ **测试把旧漏洞本身钉住**：常驻对照 `the_setting_free_test_agrees_with_lattice_membership` 原先用
`canonical_translation` 判**整数**基矢的成员资格 ⇒ 恒真（`e₁` 也算在 `2Z×Z×Z` 里，15,239 对因此
是空转）；改用 `subduction::Lattice::coordinates` 并加负对照。`tests/magnetic_geometry.rs` 里
"115 是修前读数"（实为**中间口径**）与"仿射集走到闭合"（实为**有限样本**）两处旧措辞已改写。
⑥ **变异电池**（`target/fact-review/mutations.log`，5/5 全部被对应回归杀死，且按“哪个测试杀哪个变异”记账）：
去掉 Z³ → 反例回归；去掉心矢 → flag 回归里的 shear 断言；跳过反幺正平移方程 → 反幺正回归；
行→列约定（生产调用点）→ 851 行普查的逐条重推；去掉反向包含 → 库单测。账本旧的两处错误（"记录格映进母群格"实为**磁群纯平移格**；
`realises=false` 等于"源格没进母群格"）已按实测改写。

**第 20 轮审核（独立审核方，r20，2026-10-03）**：它用**自己的**整数 HNF 与闭包 BFS 在**全部 1,651 个 UNI**
（1,421 被引用 + 230 未引用）上复核：`L_M = Z³ + span(列出的非零幺正纯平移)` **就是**群的平移格
（0 个纯平移落在格外的乘积）、`verify_group` 1,651/1,651、反幺正平方 `2τ ∈ L_M` **0 违例**；
反幺正纯平移确实存在（**788** 个 `τ≠0` + **230** 个 `τ=0`，例如 UNI 3 的 `τ=(0,0,1/2)`）。
它在 `git archive c7fabc3` 的**父提交**私有构建上复现两条反例被接受（SG 1/UNI 1 `A=I/2` → Ok；
SG 143 `M1/S1` UNI 1 `A=W⁻¹` → 被搜索返回且 flag=true），并确认 HEAD 拒绝、搜索不再返回；
它还复现了全部钉值：HEAD **137,875 / 76,291 / 17,517 / 406 / 446 / 0**、六个见证、
40 条"有条目但无实现"的行、32,494 与 7,688 的判别力；父提交为 **150,003 / 84,707 / 18,925 / 402 / 416**；
它自建 4 个变异（去 Z³、行→列、去反向、关闸门）各自被对应测试杀死，`magnetic_geometry` 17/17。
**已接受的更正**：① `translation_lattice` 文档原写"反幺正纯平移由 `full_translation_lattice` 补上"
**是错的**（它只补 Z³；反幺正项不需要额外生成元，因为平方已落在 `Z³ +` 列出项内）→ 已改；
② `shift_coset` 文档原写"improper 旋转核为零"**过泛**——镜像 `diag(1,1,-1)` 的核是二维，
核为零的只有没有特征值 1 的 improper 旋转（`-1/-3/-4/-6`）→ 已改；
③ 32,494 是**正向半边**的口径差、最终 flag 差 **23,262** → 账本与上文已写清；
④ "`Z³`-shrinking map"措辞与见证（记录格加倍、映射是恒等）不符 → 已改；
⑤ 普查"独立重推"的反向半边用的是 `canonical_translation`（与生产 `in_lattice` 同一原语）→ 注释已写明；
⑥ 两个集成/单测的"牙齿"归属（`the_record_lattice_flag_is_equality` 不区分反向包含与行/列约定；
行/列约定由普查钉住、反向包含由库单测钉住）→ 测试文档已写明，变异电池按"哪个测试杀哪个变异"记账；
⑦ 重写的 `the_setting_free_test_agrees_with_lattice_membership` 的 15,239 对期望**全是 true**，
所以抓不住"常量 true"的实现，但它能抓住列约定回归（6,767 对会翻转），负对照在别处常驻。
**它未测（如实）**：新路径的全 16,721 行；第 20 轮的完整电池（它只跑了 `magnetic_geometry` 17/17、
2 条库单测并读了 `r20/summary.txt`）；15j–15p 的历史数字；`delta` 网格外；性能。

**干净树电池（第 20 轮交付）**：`target/logs/r20/summary.txt`（`revision 3e4cbbb dirty-files 0`）**746 passed / 0 failed**（741 + 2 条库单测 + 3 条集成回归）、48 个测试壳、三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`（**普通分导全局审计**的结论，不覆盖磁嵌入）、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0，331 s；磁性壳单独看 `magnetic_geometry` **17/17**、`magnetic_embedding` **6/6**、库单测 **454/0**（4 ignored）。

**第 21 轮（R9 全语料覆盖：新嵌入路径扫完全部 16,721 行）**：R9 验收文要求"首批
Type-I/III/IV 固定例通过后，再扫描全部 16,721 条记录，单独统计覆盖"；此前新路径只在 851 行分层
子集上复核过。本轮新增门禁 example `examples/magnetic_embedding_census.rs`（`--gate`，release
单跑墙钟 **65 s** / 8 线程（CPU 约 8m37s；同一命令的 `elapsed` 行见 `target/logs/corpus-census.txt`，池内并发时的同一条腿见 `target/logs/r21/magnetic-census.txt`，114.4 s））：
① **复核的独立性**：格成员资格（母群格 `L_P` 与源格 `L_M`）用**穷举残类**判定——把生成元按各自
分母枚举出全部可达分数部分（精确有理），不走生产的 `canonical_translation` BFS；记录行格经
`basis_in_parent_conventional` **重新读一遍记录**再用 `subduction::Lattice`（矩阵路径）判成员资格；
每条返回项还必须过公开 `verify_embedding`。三个量各自独立计数，任一不为 0 即 exit 1。
② **全语料钉值**：条目 **2,668,100**；不同 `(记录,map,shift)` **1,432,672**、不同 `(记录,map)`
**333,500**；**0 解行 8,294**（49.6%）、**无"实现记录格"解的行 8,946**（53.5%）、
**有实现解的行 7,775**、**唯一实现解的行 0**（“实现解”同时按**条目**与**map** 两种口径统计：8,946 / 8,946 与 0 / 0 一致；一个 map 可以带多个 shift 或经多个 `kind` 返回，两种口径都钉住）；containment / flag / verifier violation 全 **0**，
记录错误 **0**。与 851 行子集的 137,875 / 76,291 / 17,517 / 406(47.2%) / 446(52.4%) 逐项同量纲。
③ **对 stage 2b 的口径结论**：全语料上"唯一实现记录格的解"**一条都没有**，所以 stage 2b 的验收
**不能**是"setting 唯一"；正确口径是"给出一个经验证的 (A, δ)，或明确报告该候选族内无解"。
8,294 行族内无解 **不等于**"这些记录不是子群"（候选族仍是 `S·B` 的有限族 + 有限 shift 样本）。
④ **自查（必备）**：example 自带 3 条单测——残类枚举 vs `canonical_translation` 在（a）6 个
教科书格 × 12³ = 15,552 向量、**（b）全部 1,421 个被引用 UNI 的源格**，每个 UNI 取 `4 + 2|列出项| + 8³`（平均 516.8）个向量、合计 **734,332** 次比较、
（c）230 个母群格上逐一致。这条自查不是装饰：本轮第一版把**查询向量自己的分母**漏在缩放之外
（整数除法截断），于是"任何向量都落格"，全语料立刻报出 **147,672** 处 flag 不符；修正后为 0。
⑤ **接线**：本 example 已加入验收池（`target/chainFast.sh` 的 `magnetic-census` 作业，
`--gate`），与 ledger / family 并列。

 **干净树电池（第 21 轮交付）**：`target/logs/r21/summary.txt`（`revision 3e29cfd dirty-files 0`）
 **749 passed / 0 failed**（第 20 轮的 746 + 新 example 的 **3** 条单测）、**49** 个测试壳、
 **53** 个池作业（新增 `magnetic-census`，`--gate` **exit 0**，输出 `target/logs/r21/magnetic-census.txt`）、
 三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`（普通分导全局审计，与磁嵌入无关）、
 clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0，**290 s**。

**第 21 轮审核（独立审核方，r21，进程中止、部分结论可用）**：审核进程在两处未完成即中止（没有
写出 REPORT.md），但它留下的中间产物可以引用：① 它**自己的**独立复核脚本复现了**全部钉值**
（2,668,100 / 1,432,672 / 333,500 / 8,294 / 8,946 / 7,775 / 唯一实现 **0** / violation 全 0，
见 `target/review-r21/recount.out` 与 `census-mine.txt`），并多报三个量：
`(sg,UNI,direction,iso_label)` 去重 **11,276**、`(sg,UNI)` 去重 **7,501**、
"实现记录格"的**条目**总数 **1,688,242**（16,721 行里 7,775 行有实现解）；
② 它报的 3 例 "ADVERSARIAL FAIL"（如 `gens=[[1/5,0,0]]`、`v=(1/2,0,0)`）是**它自己的期望值写错**，
不是枚举错：`1/2 ∉ (1/5)Z = {k/5}`，它的 HNF、它的穷举、本 example 的枚举、以及生产
`canonical_translation` **四者一致判 false**——四者一致正是要的点，故**未发现反例**。
这 3 组格与向量已并入常驻回归 `the_residue_lattice_agrees_with_the_production_membership`
（分母扩到 5/7/11/13/14，9 个格 × 12³ = **15,552** 次对照）。
③ 审核进程中止属于工具侧失败，不是结论；本轮已**重开**一次独立审核，上面的数字只作佐证。
**第 21 轮审核（独立审核方，r21b，2026-10-03）**：它用**自己的**整数对角化 oracle（`M = [D·I₃ | D·g_i]`
做幺模行列变换，查询向量的分母也折进缩放）在 4,000 组随机格/向量（生成元分母 ≤ 15、**查询分母到 40
且刻意不整除**）、2,289 组暴力盒、以及全部 1,421 个被引用 UNI 的源格 **734,332** 个探针上与本
example 的枚举、生产 BFS **三方逐一致**（0 分歧），并确认上一轮那 3 例 ADVERSARIAL FAIL 是**它自己**
的期望值 bug（四种方法一致判“不在格内”）。它另跑了一遍**全语料独立重算**（152.0 s / 8 线程；并发
5 线程副本 224.6 s，两次逐字节相同）复现全部钉值，并把 example 从 HEAD 源码**强制重建**后跑单测
3/3 通过、语料探针确为 734,332 个（“>50 万”断言有 1.47× 余量）、截断类缩放变异让同一网格在 548 个
向量上分歧（即测试有牙齿）。**已接受的更正**：① 普查原先把“唯一实现解”只按**条目**口径报、标签
却写成 map → 现在两种口径都统计并分别钉住（数值一致）；② 账本里“6 个教科书格 × 1,000 向量 / × 513
向量”是 `5815108` **之前**的数 → 已改为 9 × 12³ = 15,552 与 734,332；③ “单跑 63 s”无日志支撑 →
已改为有日志的墙钟 65 s / 内部 `elapsed` 70.1 s / 池内 114.4 s；④ `5815108`（只加宽测试网格）此前
没有电池记录 → 见下面的第 21 轮补跑。

 **干净树电池（第 21 轮补跑，含 r21b 的更正在内）**：`target/logs/r21b/summary.txt`
 （`revision 750c9af dirty-files 0`）**749 passed / 0 failed**、49 个测试壳、53 个池作业
 （`magnetic-census` **exit 0**）、三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`（普通分导
 全局审计）、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0，**216 s**。**它未测（如实）**：上一轮那台坏版本 147,672 的数字（代码已
不在树里）、851 行子集的数字、`verify_embedding` 内部语义、超出其范围的分母与 i128 溢出、以及除本
节外的其他电池腿。
**第 22 轮（stage 2b 收口：族内"无解"从"没找到"变成"可判定"；含第 22b 的审核更正）**：
① **新 API**（`src/irrep/magnetic_embedding.rs`）：`parent_embedding_verdict(geometry, set) ->
ParentSettingVerdict { embeddings, absence_is_certified, excluded_by_source_lattice,
excluded_by_rotation, candidates_without_witness }`；`embed_in_parent_conventional` 改成它的
**薄包装**（只返回 `embeddings`），既有调用与全部钉值不变。
② **判定依据（两个精确必要条件，都是"嵌入"的直接推论）**：**（a）源格包含**——`A·L_M ⊆ L_P`
（第 20 轮的门禁）；**（b）旋转集**——每个类的映射旋转必须是母群旋转。任一条件被违反的 map
**永不**能嵌入 ⇒ 若所有候选 map 都被这两条排除，则"该候选族内无解"是**结论**而不是"走查没找到"。
`absence_is_certified` 即此；`candidates_without_witness` 记录**通过两条条件却仍没拿到 (A, δ)**
的 map 数（有限 shift 走查的残余，如实暴露）。
③ **全语料（16,721 行，`target/logs/corpus-verdict5.txt`）**：`rows_without_embedding` **8,294**
中 **5,649 行（68.1%）已认证**（全部由上面两条排除）、**2,645 行未决**；未决行里通过两条条件却
无见证的 map 共 **148,764** 个（门禁钉住）。分层子集（851 行）同口径 **276 / 406**（68.0%），
`CERTIFIED_ABSENCE_ON_THE_SUBSET = 276` 常驻钉住，且断言"已认证 + 未决 = 0 解行"、
**有解的行绝不许**报认证（循环内 panic 断言）。
④ **其余钉值一个没动**（与第 21 轮逐项相同）：entries 2,668,100、pairs 1,432,672、
maps 333,500、无实现解 8,946、有实现解 7,775、**唯一实现解 0**、containment/flag/verifier
violation 全 0。
⑤ **见证**：**SG 3 UNI 24**（账本自第 15j 轮起写"仍未解"的那个）现在是**已认证的无解**，
但**原因是源格包含**而不是锚点同余：记录源格含纯平移 `(1/2,1/2,0)` 而母群 P 1 2 1 的格是
`Z³`，任何候选 map 的像都落在母群格外。归属随**检查顺序**而变：本轮代码先查源格，240/240 全记在
源格上；第 22 轮审核方先查旋转，测到 **224 旋转 + 16 源格**（两者是同一批 map，只是归属不同）。
⑥ **口径（不许越界）**：`absence_is_certified == true` 只对**这个候选族**成立，**不是**
"该记录不是子群"的证明；2,645 个未决行也**不是**"能嵌入"的证据。
⑦ **第 22 轮审核（独立审核方 r22，2026-10-03）与已接受的更正**：审核方用**自己的**程序复现了
全部四个数（8294 / 5649 / 2645 / 963176）与子集钉值（406 / 276 / 130），并**证明**本轮的
"锚点同余"叙述**不成立**：① **机制错**——`refuted` 在两条前置筛选中保持不变，5,649/5,649 个
认证行**没有一个候选 map 走到过锚点测试**（它把证明记在了从没运行的检查上）；② **数学过头**——
那个"iff"是**逐法向量**测试，只是必要条件；真正的可解性是**联合条件**，审核方给出反例
（`M = diag(0,0,2)`、`L = Z³`、法向量 `(1,1,0),(1,−1,0)`、`b = (1/2,−1/2,0)`：逐条都过、
联合无解）。用**精确联合判据**在同一族、同一筛选下重测，审核方得 **≥8,106 / 8,294（97.7%）**
行可证伪、子集 **≥399 / 406**，即本轮认证数是**严格低估**、963,176 的残余是**高估**。
③ 本轮**先实现了联合判据的两版**（法向量 + 模 D 环面 BFS），都被实测否证：第二版依赖
`N·Z³ = Z^k` 的假设，而 RREF 零空间基**可以不是整核的生成元**（实测反例：母群 SG 178、
UNI 112、类 6，映射旋转 `[[-1,0,0],[-1,1,0],[0,0,-1]]`，`target=(−1,−1,1/6)`，`L=Z³`：
RREF 基 `(−1/2,1,0)` 使测试误判"无解"，而 `λ=(−1,0,0)` 就是解）⇒ **两版都不作为结论**，
联合判据**整体撤回**（函数已删除，不留未经证明的判定），只保留两条已审计的必要条件。
④ **下一步（已定量）**：正确的联合判据需要**整核（integer kernel）的生成元**或等价的
**整数格成员资格**（HNF/SNF），实现后按审核方的测量应把认证数从 5,649 提到 ≥8,106；
在此之前 `candidates_without_witness` 就是公开的残余。
⑤ 审核方还确认：**健全性方向**没问题（从不误杀可解候选；8,427 个有解行里它自己的判据都能找到
未排除的 map）、隐式 `Z³` 与 `canonical_translation` 一致、第 21 轮全部钉值逐字节不变、
⑥ 的范围围栏准确。

 **干净树电池（第 22/22b 轮交付）**：`target/logs/r22b/summary.txt`（`revision ee5148d dirty-files 0`）
 **749 passed / 0 failed**（751 减去随联合判据一起撤回的两条锚点测试）、49 个测试壳、53 个池作业
 （`magnetic-census` **exit 0**）、三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`（普通分导
 全局审计）、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0，**360 s**。

**第 21 轮审核（独立审核方，r21，进程中止、部分结论可用）**：审核进程在两处未完成即中止（没有
写出 REPORT.md），但它留下的中间产物可以引用：① 它**自己的**独立复核脚本复现了**全部钉值**
（2,668,100 / 1,432,672 / 333,500 / 8,294 / 8,946 / 7,775 / 唯一实现 **0** / violation 全 0，
见 `target/review-r21/recount.out` 与 `census-mine.txt`），并多报三个量：
`(sg,UNI,direction,iso_label)` 去重 **11,276**、`(sg,UNI)` 去重 **7,501**、
"实现记录格"的**条目**总数 **1,688,242**（16,721 行里 7,775 行有实现解）；
② 它报的 3 例 "ADVERSARIAL FAIL"（如 `gens=[[1/5,0,0]]`、`v=(1/2,0,0)`）是**它自己的期望值写错**，
不是枚举错：`1/2 ∉ (1/5)Z = {k/5}`，它的 HNF、它的穷举、本 example 的枚举、以及生产
`canonical_translation` **四者一致判 false**——四者一致正是要的点，故**未发现反例**。
这 3 组格与向量已并入常驻回归 `the_residue_lattice_agrees_with_the_production_membership`
（分母扩到 5/7/11/13/14，9 个格 × 12³ = **15,552** 次对照）。
③ 审核进程中止属于工具侧失败，不是结论；本轮已**重开**一次独立审核，上面的数字只作佐证。
**第 21 轮审核（独立审核方，r21b，2026-10-03）**：它用**自己的**整数对角化 oracle（`M = [D·I₃ | D·g_i]`
做幺模行列变换，查询向量的分母也折进缩放）在 4,000 组随机格/向量（生成元分母 ≤ 15、**查询分母到 40
且刻意不整除**）、2,289 组暴力盒、以及全部 1,421 个被引用 UNI 的源格 **734,332** 个探针上与本
example 的枚举、生产 BFS **三方逐一致**（0 分歧），并确认上一轮那 3 例 ADVERSARIAL FAIL 是**它自己**
的期望值 bug（四种方法一致判“不在格内”）。它另跑了一遍**全语料独立重算**（152.0 s / 8 线程；并发
5 线程副本 224.6 s，两次逐字节相同）复现全部钉值，并把 example 从 HEAD 源码**强制重建**后跑单测
3/3 通过、语料探针确为 734,332 个（“>50 万”断言有 1.47× 余量）、截断类缩放变异让同一网格在 548 个
向量上分歧（即测试有牙齿）。**已接受的更正**：① 普查原先把“唯一实现解”只按**条目**口径报、标签
却写成 map → 现在两种口径都统计并分别钉住（数值一致）；② 账本里“6 个教科书格 × 1,000 向量 / × 513
向量”是 `5815108` **之前**的数 → 已改为 9 × 12³ = 15,552 与 734,332；③ “单跑 63 s”无日志支撑 →
已改为有日志的墙钟 65 s / 内部 `elapsed` 70.1 s / 池内 114.4 s；④ `5815108`（只加宽测试网格）此前
没有电池记录 → 见下面的第 21 轮补跑。

 **干净树电池（第 21 轮补跑，含 r21b 的更正在内）**：`target/logs/r21b/summary.txt`
 （`revision 750c9af dirty-files 0`）**749 passed / 0 failed**、49 个测试壳、53 个池作业
 （`magnetic-census` **exit 0**）、三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`（普通分导
 全局审计）、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0，**216 s**。**它未测（如实）**：上一轮那台坏版本 147,672 的数字（代码已
不在树里）、851 行子集的数字、`verify_embedding` 内部语义、超出其范围的分母与 i128 溢出、以及除本
节外的其他电池腿。
**第 22 轮（stage 2b 收口：族内"无解"从"没找到"变成"可判定"）**：
① **新 API**（`src/irrep/magnetic_embedding.rs`）：`parent_embedding_verdict(geometry, set) ->
ParentSettingVerdict { embeddings, absence_is_certified, feasible_candidates }`；
`embed_in_parent_conventional` 改成它的**薄包装**（只返回 `embeddings`），既有调用与全部钉值不变。
② **判定依据（精确）**：候选 `(map, 类, 母群操作)` 的**锚点同余**
`(I − R_p) δ ≡ τ_p − A τ (mod L_parent)` 有解 **iff** 对 `ker Mᵀ` 的每个基向量 `n` 都有
`n·b ∈ n·L_parent`（右端由 `n·e_i` 与母群纯平移的 `n·g` 生成，是一维整数格，用精确有理数
判成员资格）。无解 ⇒ 该候选**永不**能嵌入（任何嵌入都得安置该类）⇒ 这个 map 被证伪——
这是**证明**而不是"走查没找到"。**`Z³` 必须显式算进去**：`parent_lattice` 只列**非零**纯平移，
漏掉隐式 `Z³` 会把整数目标全判死（写这条测试时抓到的实现 bug，已修）；现在由手写样例
（二重轴 + `(1/2)e_2` 不可解、C 心把它变可解、`M = 0` 时整数目标可解、镜面 rank-1 需要**两个**
法向量、可逆 `M` 恒可解）与**暴力网格对照**（8 矩阵 × 6 目标 × 4 分子 × 2 分数 × 3 格 =
**1,152 例**，在 `1/24` 网格上穷举 δ 并用 `canonical_translation` 判 `Mδ − b ∈ L_parent`，
与"法向量 + 整数格"算法**完全不同**的代码路径）钉住；**单点变异**（删掉隐式 `Z³` 那一项）
让两条测试同时 FAILED（`0 passed; 2 failed`），修复后 2/2 通过。
③ **全语料（16,721 行，`target/logs/corpus-verdict.txt`，墙钟 66 s / 内部 75.2 s）**：
`rows_without_embedding` **8,294** 中 **5,649 行（68.1%）被精确证伪**——对这些行
"该候选族内无解"是**结论**；**2,645 行仍未决**（有候选的锚点同余可解，但有限走查没找到 δ）。
这些未决行里共有 **963,176** 个"同余可解但无见证"的候选 = stage 2b 目前的**残余不完备**，
作为数字钉住而不是藏起来。分层子集（851 行）同口径：**276 / 406**（68.0%）已认证、
`target/logs/...` 中的 `CERTIFIED_ABSENCE_ON_THE_SUBSET = 276` 常驻钉住，并断言
"已认证 + 未决 = 0 解行"且**有解的行绝不许**报认证（循环内 panic 断言）。
④ **其余钉值一个没动**（与第 21 轮逐项相同）：entries 2,668,100、pairs 1,432,672、
maps 333,500、无实现解 8,946、有实现解 7,775、**唯一实现解 0**、containment/flag/verifier
violation 全 0——证伪测试只**跳过**被证伪的候选，不改变任何已找到的 (A, δ)。
⑤ **见证升级**：**SG 3 UNI 24**（账本自第 15j 轮起写"仍未解"的那个）现在是**已认证的无解**：
`absence_is_certified == true`、`feasible_candidates == 0`；理由是记录的二重类带
`(1/2,1/2,0)` 而母群 P 1 2 1 的两个操作平移全为 0，`(I − R_p)` 的像是不含 `(1/2)e_2` 的平面。
⑥ **口径（不许越界）**：`absence_is_certified == true` 只对**这个候选族**成立，**不是**
"该记录不是子群"的证明；2,645 个未决行也**不是**"能嵌入"的证据。剩余工作按代价排序：
(a) 未决行的 δ 需要"格平移后的右端"（`b + λ`）与 `M⁻¹(L_parent)` 的商枚举，属于新的精确线性代数；
(b) 候选族仍可扩（spglib 替代设置对 122/1652 个 UNI 非恒等）；(c) 反幺正类的角色已覆盖但未单独统计。

 **干净树电池（第 22 轮交付）**：`target/logs/r22/summary.txt`（`revision 43d1d25 dirty-files 0`）
 **751 passed / 0 failed**（第 21 轮的 749 + 两条新回归 `the_anchor_congruence_test_handles_the_hand_cases`
 与 `..._agrees_with_a_brute_force_grid`）、49 个测试壳、53 个池作业（`magnetic-census` **exit 0**，
 输出里 `rows_without_embedding_certified 5649`）、三 TSV 仍钉住（4 == 8，SHA 未变）、
 `VERDICT complete`（普通分导全局审计）、clippy/doctest/oracle/`descriptors`/`descriptors-empty`
 全 exit 0，**343 s**。

**仍未做（审核方未测，如实）**：**新嵌入路径**（`embed_in_parent_conventional` / `verify_embedding`）只在 851 行分层子集上做过独立复核（第 20 轮起该子集的每一条返回项都由测试自行重推 flag），未跑全 16,721 行；旧 `search_parent_setting` 诊断路径的全语料复核见 15p 条目，两者不可互相顶替；`delta` 超出其网格、
映射分量超出 {−2..2}；带心见证的比 1/4 更细网格；路线 (b)（spglib/Hall 设置）。 **干净树电池（第 15o 修复之后，当前最新）**：`target/logs/r9o/summary.txt`
（`revision 81364a5 dirty-files 0`，含 `fd0c0f3` 的旧路径修复 + 其 clippy 清理）**741 passed / 0 failed**、
**48** 个测试壳、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。（`fd0c0f3` 之后的第一次电池跑在
**脏树**上（`dirty-files 1`），已按规矩**不作为证据**；`81364a5` 是它之后唯一的干净修订。）⑥ **证据已复核**：`r9j` 头部与 47 壳/739-0/`VERDICT complete`/门禁一致，三 TSV
sha256 在 8 与 4 线程副本上相同（4==8），私有复跑两个磁性测试壳 18 项 0 失败；主检出在它检查时
干净（`0fff9ca`）。

**干净树电池（第 15n 反幺正修复之后，应以此为准）**：`target/logs/r9m/summary.txt`
（`revision cdbba2d dirty-files 0`）**741 passed / 0 failed**（比上档 740 多出 F1 那条回归）、
47 个测试壳、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。
**干净树电池（第 19 轮交付）**：`target/logs/r9l/summary.txt`
（`revision 0d39ea4 dirty-files 0`）**740 passed / 0 failed**（比上档 739 多出这条见证回归）、
47 个测试壳、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。

**干净树电池（第 18 轮交付时的修订）**：`target/logs/r9i/summary.txt`
（`revision f4596f2 dirty-files 0`）**739 passed / 0 failed**、47 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。
**干净树电池（15m 四条修复之后，应以此为准）**：`target/logs/r9j/summary.txt`
（`revision dac63df dirty-files 0`）**739 passed / 0 failed**（测试条数不变：修复的是既有测试所钉的
语义，不是新增测试）、47 个测试壳、三 TSV 仍钉住（4 == 8）、`VERDICT complete`、
clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。
**干净树电池（15m 最终补充的文档修正之后，当前最新）**：`target/logs/r9k/summary.txt`
（`revision 429c50b dirty-files 0`）**739 passed / 0 failed**、47 个测试壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/`descriptors`/`descriptors-empty` 全 exit 0。

### 3c. R7 官方方向 descriptor（进行中，先读这一条）

**第 1 步（采集，已完成，见本提交）**：`scripts/collect_direction_descriptors.py` 逐
（父群, Miller-Love irrep）记录调 `iso` 的 `SHOW DIRECTION VECTOR`，把**程序自己的**方向串
（"官方串"）与我们表里的内部串并列落盘，带来源 sha256、JSONL 缓存与断点续采、
**逐记录故障隔离**（单条失败不影响整轮）：实测 **4,777** 个记录、**15,044** 个方向、
**4,665 ok / 112 empty / 0 failed**，来源哈希 `iso 242b2c6e…`、`data_irreps.txt 80395779…`、
`data_isotropy.txt 65512dab…`；产物 `scripts/data/direction_descriptors_v1.json`（1.07 MB）
+ `.manifest.json`。**空表记录 112 个**（SG 23/24/82/121/… 等），另有 **195** 个内部标号
在程序的方向向量表里没有对应行——这两条都要按"报告数量 + 给可替代 selector"处理，不许
用内部串冒充官方覆盖。
**官方串与内部串差异的量化（去空格后仍不同 9,706/15,044）**，差异形状已实测：
① 分隔符——官方用 `;` 分隔**同一向量内**分量、`,` 分隔**独立向量**（`(a;0;0)`、
`(a,b;c,d)`），我们内部两者都用 `,`；② `dim=2` 的官方串依赖 irrep 复/实（内部 `(a,0)` → 官方
`(a;a)`，内部 `(a,a)` → 官方 `(a;0)`，内部 `(0,a)` → 官方 `(a,0.577a)`）；③ `dim≥4` 官方逐
irrep 打印分量表（内部 `4D1(4)/4D` → 官方 `(a,b,c,d)` 或 `(a,b;c,d)`）。这些都直接对应
里程碑点名的"复杂分量分隔符"验收项。
**第 2 步（已交付，见本提交）**：`scripts/freeze_direction_descriptors.py` 把 JSON 冻结成
`src/irrep/direction_descriptors_data.rs`（4,665 个记录 / **15,044** 条方向串 / 112 个空表记录；
按 `(sg, ml)` 与 label 排序二分，`--check` 在电池里保证 Rust 表与 JSON 同步），公开查询
`isotropy::official_direction_descriptor(sg, ml, label) -> OfficialDescriptor`
（`Official(string)` / `TableEmpty` / `LabelNotInTable` / `RecordUnknown`，四路**分别**可测），
以及新选择器 **`IsotropyDirection::OfficialDescriptor(&str)`**（去空白、**保留**程序的分隔符；
Label/Index 照旧永远可用）。旧 `Descriptor` 继续表示内部串，文档写明两者**不是拼写关系**。
**实测（这就是为什么要分开）**：15,044 条官方串里，只有 **7,214** 条规范化后等于自己那一行的
内部串；**7,158** 条规范化后**没有任何**内部串与之相等（旧选择器直接拒绝）；**672** 条会落到
**别的行**——最干净的见证是 SG 101 `X1`：`P1` 的官方串 `(a;a)` 正是 `P3` 的内部串、`P3` 的
`(a;0)` 正是 `P1` 的内部串，旧选择器把两者**互换**（测试钉住：`Descriptor("(a;a)")` 选中 `P3`，
`OfficialDescriptor("(a;a)")` 选中 `P1`）。
**验收清单逐条常驻**（`tests/direction_descriptors.rs`，6 项集成 + `isotropy` 内 2 项单测）：
221 `GM4+` 三个轴向 `(a,0,0)/(a,a,0)/(a,a,a)`、SG5 `L1` `(a;a)`、SG91 `A1` `(a,0)`、
SG194 `GM6+` `(a,0)`、复杂分隔符（SG177 `L1` `(a;b;c)` 单向量用 `;`；SG100 `R1` `(a,b;c,d)` 两个
向量之间用 `,`）、**全部 15,044 条官方串逐条选回自己那一行**（语料级扫描）、磁方向负例
（磁记录的程序表不存在：磁选择器对 `OfficialDescriptor` 报 `NoOfficialDescriptor`，`Label` 仍可用）。
**干净树电池**：`target/logs/r8h/summary.txt`（`revision ffb20c1 dirty-files 0`）
**720 passed / 0 failed**、**43** 个测试壳（比上一档多出 `direction_descriptors`）、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0；电池尾段现在多跑一条
`python3 scripts/freeze_direction_descriptors.py --check`（Rust 表必须与采集 JSON 同步）。
**如实记下的缺口 / 防御分支**：112 个记录的程序方向表为空，它们的 **195** 个内部标号因此都是
`TableEmpty`（**不是** `LabelNotInTable`；内部串没有被冒充成官方串）；`LabelNotInTable` 在本语料
**0/15,044** 无见证，是防御分支，由 `classify_official` 的单测覆盖；磁记录的官方串**没有采集**
（程序不打印），查询对磁记录会拿同 `(sg, ml)` 的**普通**记录作答，文档与测试都写明这一范围。

### 3b. 当前执行计划：R6.7 full-star 参数分区与逐块审计（7 张任务卡，先读）

> 目标：**建立完整的 full-star 参数分区，在正确的分区内验证分解重数恒定，并让审计中的
> 每个结论都对应到实际检查的子群块。** 现有精确有理运算、分解引擎与整数 syzygy 求解器
> 继续复用；改动集中在参数分区、同调比较的前提检查、审计统计与跨参数比较。
> 触发它的三个已复现缺陷（外部审查给出见证，均已接受）：
> ① **P1 分区漏掉 full-star 变化**：`child_exceptional_parameters` 只对参考折叠方向枚举
> 例外参数。见证——ordinal 10030（SG 196 `DT1` → #18）参考候选只有 `{0,1/4,1/2,3/4}`，
> 但另一条折叠臂在 `t=1/8` 获得阶 4 **非平凡** cocycle；ordinal 10038（SG 196 `DT1` → P1）
> 所有子群小群恒平凡，臂却在 `t=1/8` 合并（`1/9`、`1/7` 六个一维块各重数 1，`1/8` 四个块
> 重数 2,1,1,2）。因此"当前分区内完整分解恒定、每域一个代表点足够"**已被证伪，待完整
> 分区后重新验证**（`subduction_line_domain.rs`、`docs/subduction-r6-coverage.md` §4b、
> 本文件 §2 B 的对应句子已按此标注撤回）。
> ② **P2 同调比较只比阶不比群**：`cohomologous_to` 仅检查阶相同就逐项相减。见证——
> SG 83、方向 `(0,3,1)`，`t=1/2`（C₂×C₂）与 `t=1/3`（C₄）返回 `Ok(true)`，商 cocycle
> 根本不是 cocycle。
> ③ **P2 边界审计跨块混用证据**：cocycle 取自参考折叠点，而 `TargetClass::Constructed`
> 只表示"某个块含构造目标"。见证——ordinal 13688（SG 225 `SM1` → #134，`t=1/8`）非平凡
> 阶 16 块全为 stored，构造目标在别的块。逐块重算后更正为 **192 / 0 / 0**（原报
> 292 / 44 / 4，即"构造的非平凡类 340 个"作废；外部审查给出的逐块口径是 `192 / 0 / 0`，
> 但本条**不是**已验证数字——卡 4 必须重测并以其测量值为准）。
> 另有措辞错误：`w ∈ L*` **不**蕴含对每个实数 `t` 都有 `t·w ∈ L*`（只在 `sZ` 上成立）。

**执行顺序：更正声明 → 修复同群比较 → 完整分区 → 逐块统计 → 正确的域内匹配 → 门禁 →
全量重算/独立审核/提交与文档收口。** 完成标志：三个已复现问题都有永久回归；完整分区能
解释全部臂与星的变化；审计不再跨块混用证据；并且能准确陈述当前 73 个冻结参数族的覆盖范围。

* **卡 1（更正数学声明）✅ 已完成（`7729abd`）** 涉及 `subduction_line_domain.rs`、`docs/subduction-r6-coverage.md`、
  本文件。保存并辨认现有 `--domain-sweep` 草稿（**已存于分支 `wip/domain-sweep` 的
  `42ee4c5`，main 保持干净**）；把"当前分区内完整分解恒定、每域一个代表点足够"标为
  **待完整分区后验证**；更正 `w∈L* ⇒ t·w∈L*` 的错误解释。**保留并写明真正成立的局部
  定理**：设 `q(t)=t v`，固定小余群中每个旋转满足 `R^{-T}v=v`；对选定 Seitz 代表元
  `(R,τ_R)` 定义 `β_t(R)=exp(2πi t v·τ_R)`，则 `ω_t(R,S)=β_t(R)β_t(S)/β_t(RS)`
  ——即该固定小余群上的因子系统是 **coboundary**（对每个实数 `t`）。完整分解重数恒定
  还需补星、臂归属与表示输运的论证。验收：文档清楚区分"固定方向的局部定理"与
  "完整 full-star 分区的覆盖结论"，旧结论保留撤回说明。
  **结果**：模块文档 / coverage §4b / 本文件 §2 B 三处均已按此改写，两个见证（10030、10038
  均在 `t=1/8`）写在原处并注明"待完整分区后验证"；成员资格版本的错误解释按"空条件 +
  51,804 中失败 4,877"改写、"24,430"（不可复现，按描述是 5,117）原地撤销、边界统计
  `292/44/4 = 340` 撤回（外部审查的逐块口径是 `192/0/0`，尚未由本方复算：卡 4 重测）；
  `--domain-sweep` 草稿留在分支
  `wip/domain-sweep`（`42ee4c5`）。
* **卡 2（同群比较）✅ 已完成（`2f1e03f`）** 涉及 `subduction_catalogue.rs`、`subduction_line_domain.rs`，必要时
  在 `subduction_star.rs` 加错误类型。`cohomologous_to` 改为：① 按精确旋转矩阵建立两边
  操作对应；② 确认旋转集合相同并验证对应保持乘法；③ 按对应重排另一张 cocycle 表后逐项
  相减；④ 群不同返回明确错误（如 `IncompatibleLittleCoGroups`）。**同一旋转集合、代表元
  平移不同**可以产生相差 coboundary 的因子系统，不得仅因代表元不同而拒绝——要保证的是
  共同群元素身份与乘法。永久回归：SG 83 `(0,3,1)` `t=1/2` vs `1/3` 必须明确拒绝；同群
  同步重排结果不变；同群显式加 coboundary 返回同调；同群已知非平凡 vs 平凡返回不同调。
  验收：上述负例在修复前能失败；既有 syzygy 与 projective catalogue 测试继续通过。
  **结果**：`cohomologous_to` 按精确旋转建立操作对应并验证其保持乘法，再按对应重排后相减；
  群不同（含阶相同、旋转集合不同）返回 `IncompatibleLittleCoGroups`；代表元平移不同仍允许。
  回归含 SG 83 `(0,3,1)` `1/2` vs `1/3` 的拒绝见证、同群重排、D16→D4 非平凡 ≠ 平凡；
  `--lib catalogue` 12 项通过。
* **卡 3（完整分区，本轮核心）✅ 已完成（本轮提交）** 涉及 `subduction_line_domain.rs`、
  `subduction_star_decompose.rs` 及必要的少量内部接口。复用生产路径 `line_arms` 的**未约化**
  方向臂与精确逆转置作用：把母群臂 `a_i` 折叠为 `v_i=T^T a_i`、`q_i(t)=t v_i`。分区同时覆盖：
  (a) 母群小群增强/形式诱导边界（保留现有 parent-domain 判据）；(b) 某条子群臂的小群增强
  `t(R_H^{-T}v_i − v_i) ∈ L_H*`；(c) 不同臂进入同一子群星或折到同一点
  `t(R_H^{-T}v_i − v_j) ∈ L_H*`。(b)(c) 可用统一的 `(i,j,R_H)` 枚举实现：`i=j` 含稳定子
  变化，`i≠j` 含臂合并。要求：复用现有精确步长求解器；**差向量为零时记为"整个参数域恒
  成立"，不得当作有限孤立边界**；检查**所有**折叠方向的周期条件（不能只查参考臂）；同一
  参数去重但保留触发的臂与旋转见证；数学边界与官方锚点 `1/4`、一般抽样点**分开存放**
  （抽样点不得自动成为边界）；几何上的 `t mod 1` 周期继续与表示标签 monodromy 分开。
  永久回归：10030 的完整分区必须含 `1/8` 且检查该点其他臂的阶 4 非平凡 cocycle；10038
  即使子群小群阶恒为 1 也必须含 `1/8`。旧的"参考方向恰为四分之一网格"测试可留，但须标明
  它只测单方向查询、不代表 full-star 分区。验收：每个新增边界都有可重算的精确见证，两个
  反例都被正确切开。
  **结果**：新 API `line_domain::{arm_images, FoldedArm, StarEventKind, StarEvent, StarBoundary,
  FullStarPartition, full_star_partition}` 与 `decompose::line_star_geometry`（生产几何的公开
  读数）；生产 `decompose::line_arms` 改为委托 `line_domain::arm_images`，分区与引擎共用同一份
  臂表。`(i, j, R_H)` 统一枚举，差向量为零记为 `permanent_*`（恒真，不是边界），边界保留
  `(kind, arm)` 有界见证 + 精确计数，`boundaries` 与 `probe_parameters(parent)`（并上母群
  形式边界）分开存放。语料实测（新回归 `the_full_star_partition_of_the_frozen_corpus_is_the_eighth_grid`，
  5,756 对全覆盖、并行 9 s）：分区**恰为八分之一网格**（46,048 = 8 × 5,756 条边界）、
  **2,273** 对严格大于参考分区（多 11,009 条边界）、50,226 条折叠臂**逐条**是子群倒格矢、
  枚举旋转集合 == 生产折叠拉回的旋转集合（1,006/1,006）、事件计数
  1,039,264 / 1,981,608 / 7,474,912、恒真 27,008 / 0 / 178,036。两个见证各有常驻回归（10030
  的 `1/8` 双臂阶 4 非平凡类；10038 的 `1/8` 四臂合并 + 生产几何 6 块→4 块 + 生产分解
  `6×(1,1)` → `(1,1),(1,1),(1,2),(1,2)`）。变异实验：子群旋转换成母群旋转被旋转集合断言抓住；
  只留 `i=j` 被语料回归与 10038 抓住；只留参考臂三个回归全部失败。
  **未做（留给后续卡）**：census 的**主探针集**仍按旧的参考分区取样（`probes=42073` 逐字未变，
  卡 6 才切换并接入区间控制——**该预测未实现**：卡 6 交付的是边界通过程 + 区间守恒，
  主探针集始终是 `probes=42073`；卡 4 已另起 full-star recount 通过程消费 `full_star_partition`）；
  区间内 `stored`/`constructed` 允许变化，跨参数比较走卡 5 的几何 + 字符匹配；母群形式边界仍由
  `parent_domain` 提供。
* **卡 4（逐子群星、逐块统计）✅ 已完成（本轮提交）** 涉及 `examples/line_domain_census.rs`
  （本轮唯一改动文件；另有 `subduction_star_decompose.rs` 增量：`FullStarBlock` 现在保存并暴露
  它的折叠点、代表点位置与 `arm_indices()`，即**跨参数稳定的块身份**）。`BlockSource{Stored,
  Constructed,Mixed}` + **只吃一条 target 切片**的纯分类器 `classify_block`（旧两值口径
  `classify_probe` 保留仅作对照）；每个 `result.blocks()` 条目一条 `BlockStat`，键为
  (ordinal, parent_sg, child_sg, label, parameter, block index)，含星大小、臂数、臂表、块维数、
  **该块自己的**小余群阶与 cocycle 类、目标来源、逐目标 (维数,重数)、`same_mod` 判定的参考点
  携带、是否有臂到达 Γ；小余群与类在**代表点**上重算（`check_blocks` 用新的 `PointClassCache`
  再读一次，这是有检测力的那一半），块内其它点的循环只是守卫——那些点由共轭性保证与代表点
  同类，语料上不可能分歧（卡 4 审核 F4）。`--output-blocks` 新增逐块 TSV（16 列），`--output` **一字未动**。
  **实测**（`--gate --require-covered`，8 线程 45–55 s，exit 0）：`probes=42073 stored=33985
  constructed=8088 unsupported=0 errors=0` **逐字未变**；**80,293 块 / 42,073 探针**
  （0 空块、每探针恰一块携带参考点、22,385 块到达 Γ）；块来源 `54,718/25,575/0`，**块自己的**
  非平凡类 `7,828/408/0`（阶 4/8/16 = 6,126/1,882/228）；**2,332 个探针内部块来源不一致**
  ——旧 probe 口径正是在这些探针上错标。
  **订正后的边界表**（子群例外参数 ∧ 参考点非平凡，4,330 探针，0 缺参考块）：
  `stored=4,138 / constructed=192 / mixed=0`，逐子群阶 `4: 3,068/192`、`8: 936/0`、`16: 134/0`。
  **外部审查的 `192/0/0` 与这张表的 constructed 列（按阶 4/8/16）一致**——按
  (stored, constructed, mixed) 读应为 `4,138/192/0`；至于对方原意是否就是那一列，本仓库证据
  无法判定（审核 F10：这属于推断，可测的内容已如上钉住）。旧 probe 口径表保留并标 withdrawn，其
  非平凡三元组实测 `3,990/340/0`、逐阶恰为被撤销的 `292/44/4 = 340`（旧数字被复现而非被替换）。
  **full-star recount 通过程**（`--full-star-recount`，也随 `--gate`）：新增集恰为
  `full_star_partition` 边界 \ 参考候选，共 **11,009 个 (记录,标号,参数) 三元组**——其中
  **1,278 个本来就是主普查探针**（`t=1/4`: 639、`t=1/2`: 639），它们贡献 27,507 块中的
  **1,593 块重复计数**（全部 stored），所以"11,009 个新增探针"是三元组口径而非全新探针
  （审核 F6）；27,507 块 / **28 种块几何**；来源 `18,231/9,276/0`、非平凡类 `2,020/0/0`
  （阶 4: 1,364、8: 656）；1,692 对 (记录,标号) 的新增参数几何与 generic `t=1/7` 不同；
  新增参数按构造**不是**子群例外参数 ⇒ 旧参考块口径在其中选中 0 个（非平凡块只存在于逐块
  口径）。**残余（审核 F9）**：recount 只产出聚合值，没有逐探针产物，因此"集合相等/28 种几何/
  1,692 对"目前只能靠独立复算核对；`--output-recount` 留给卡 5/6（区间比较本来就需要同一份
  逐探针几何）。
  **Γ 到达单列**：23,024 个 (参数,臂) 条目，**23,024 全部落在 full-star 边界上，例外 0、
  恒 Γ 臂 0**；"整点群精确固定该臂"的例外在语料上**无见证**，由合成单测（含"未精确固定必须
  失败"负例）覆盖；Γ 集按参数集形状 + 对数聚合（8 种形状，和为 5,756），因为它是 (记录,标号)
  的函数而不是源的函数。
  **见证**：13688 `SM1` @ `1/8` 的阶 16 非平凡块 stored 且携带参考点，同 probe 另一块阶 4
  非平凡 **constructed** ⇒ probe 口径 constructed、逐块口径 stored；10038 `DT1` `1/9` 六块
  各 1 臂 → `1/8` 四块 2,1,1,2；10030 `DT1` `1/8` 有阶 4 非平凡 stored 块、`1/9` 无
  （其 `1/8` 只由 recount 覆盖，参考候选集只有 `{0,1/4,1/2,3/4}`）。
  **变异（先做后跑）**：① 块来源改成 probe 口径 → 门禁 **2,449 violations**/exit 1（首条
  `ordinal 10030 SM1 t=1/8: block 1 is recorded as constructed but its own 1/1 stored target(s)
  classify it as stored`），example 测试 1 项失败——这是**主路径**口径；在共享的 `block_stats`
  内改同一处给 **2,450**（2,448 + 2 个 pinned 见证），审核 F7 记录的差异仅此；② 块自己的
  cocycle 换成参考点 cocycle → **14,819 violations**/exit 1，example 测试 1 项失败。串行/并行**两个 TSV 逐字节相同**
  （42,074 / 80,294 行；probe TSV SHA-256 仍为 `c7b8606e…`，block TSV
  `07dedd421efe15cab846d7e3686ecb203cc7c8d49d23e139860cee761ddc4df0`）。
  **未做**：跨参数目标匹配（卡 5）、区间内两点控制（卡 6）、母群形式边界的内点。
  **与规格的偏差（如实记录）**：该 example 原本**没有** `#[cfg(test)] mod tests`（规格假设有），
  本轮新建 4 项；`mixed` 在语料上从不出现（0/80,293、0/27,507），变体与打印路径有合成单测。
  `--output-blocks` 的行数检查在第一次运行时因"未写文件却要求行数"自杀失败，已改为"发射循环
  计数 + 回读文件计数"两条都在。
* **卡 5（修正 `--domain-sweep` 的比较对象）✅ 已完成（本轮提交）** 草稿（`wip/domain-sweep`
  的 `42ee4c5`）整体替换为两层比较，由 `--domain-sweep` 驱动；该 flag 单独运行也 exit 1
  （与 `--full-star-recount` 同一规则：报错后 exit 0 的检查是"不失败的失败路径"）。改动文件：
  `examples/line_domain_census.rs`（主）+ `subduction_star_decompose.rs` / `subduction_star.rs` /
  `subduction_scalar_star.rs`（新公开读数）。
  **几何层**：每个 (记录,标号) 用 `partition.probe_parameters(parent)`（**不是** `intervals()`）
  切出开区间，每区间取两个精确三等分内点各跑一次生产分解；块按**母群臂集合**一一配对（块序、折叠点、
  代表点、构造目标编号都随 `t` 动，臂集合不动），再比块数 / 星大小 / 臂数 / **逐点臂分组** / 块维数 /
  小群旋转集合；不符时报文含 ordinal、标号、两个参数与出错块的臂集合。
  **规范统一层**：每对匹配块取共同 seed 臂，在**该臂的 child 小群**（child Hall 帧，按旋转对齐）上取
  每个目标的**逐臂** little-group 字符，除以卡 1 的显式 gauge `exp(2πi q(t)·τ_h)`，用字符内积一一配对，
  再比配对后的重数；**禁止排序 (维数,重数) 表**。匹配歧义 / 无伙伴 / 维数不符 / 重数不符全部显式报错。
  **新 API（规格要的单一 accessor 不够，理由为实测）**：`FullStarBlock::target_character(term, op)`
  （诱导 full-star 字符，child Hall 帧，含块自身 q / 存储 k 的 Bloch 相位）与
  `FullStarBlock::target_little_character(term, point, op)`（**逐臂**读数，`point` 按波矢 mod 星自身
  倒格定位，故不依赖随 `t` 变的臂序；满足 `Σ_点 = target_character`）；错误
  `FullStarError::UnknownTargetTerm`；库内 `ChildStarEvaluator::point_character` 与三个 star 的
  `point_character`。理由：诱导字符是 `Σ_{被固定的臂} χ_臂(h)`，每臂带自己的 `exp(2πi q_j(t)·τ)`，
  实测没有任何单一 gauge 能跨参数对齐它（分数只有 0.73–1.0），逐臂读数则是 `1−2.2e-16`。永久库回归
  `the_per_arm_character_sums_to_the_induced_character`（10030 `DT1`，两参数 × 全部代表元 + 越界 term 报错）。
  **实测**（`--gate --require-covered --domain-sweep`，8 线程与 `--sequential` 各一次，**两次都 exit 0**）：
  **5,756** 对、**46,048** 区间、**92,096** 次区间内分解、**46,048** 次比较、**0 失败**；匹配
  **168,408** 块对 / **174,672** 目标对；区间内块来源 `stored=0 / constructed=174,672 / mixed=0`（语料
  区间内没有 stored 目标）；每块目标数 `{1: 162,144; 2: 6,264}`；seed 小群阶
  `{1: 91,984; 2: 62,408; 4: 13,584; 8: 432}`；最差匹配分数 `0.99999999999999978`；重数不符 0、歧义 0；
  多目标块形状 `{[(1,1),(1,1)]: 6,264}`、**同维数可交换重数对 0**、非 full-star 边界的探针参数 0。
  主探针集逐字未变：`probes=42073 stored=33985 constructed=8088 unsupported=0 errors=0`。
  **卡 4 残余**：新增 `--output-recount <path>`（每 recount 探针一行：键 + 逐块臂集合/臂数/维数/来源），
  行数断言 == recount 探针数 **11,009**，写出的每行都**解析回读**并与内存行逐字段比较（表头用独立字面量）。
  串行/并行三个 TSV **逐字节相同**：probe `c7b8606e…`（42,074 行，未变）、block `07dedd42…`
  （80,294 行，未变）、recount **`a14598c1…`**（11,010 行 = 表头 + 11,009 行，新）。
  `cargo clippy -p cryspglib --all-targets --release -- -D warnings` exit 0；`--lib` **441 passed / 0 failed**；
  example 测试 **10 项**。
  **变异（在冻结源上先做后跑，每次还原后复核 sha256）**：① **排序 (维数,重数) 表**替换字符匹配 →
  新模块测试 `the_matcher_uses_characters_and_not_a_sorted_term_table` **失败**（`the swapped
  multiplicities must fail, got Ok(([(0, 0), (1, 1)], 1.0))`），而**整个语料门禁仍 exit 0**——实测 6,264 个
  双目标块**全部**是 `[(1,1),(1,1)]`（重数相等），"两个不同一维目标交换重数"在本语料上是 no-op
  （`same_dimension_swaps = 0` 已钉住），该情形只能由模块测试承担；② 去掉卡 1 gauge → **exit 1**
  （21,608/46,048 区间失败、40,428 violations，首条 10030 `DT1` `(0,1/8)` `t=1/24 vs 1/12` 块 `[4,5]`）；
  ③ 用**诱导**字符代替逐臂读数 → **exit 1**（15,712 区间、24,932 violations）；④ 第二个参数的目标重数
  **+1** → **exit 1**（46,048 区间全失败、168,412 violations，报文点名块与"multiplicity 1 … and 2"），
  而把双目标块的重数**互换**（数据变异）→ exit 0（同上 no-op）。
  **本方新增的第五个变异发现了一个真实盲点（已修）**：把比较**两侧都取自第一个参数的分解**
  （`M5`）时门禁**仍 exit 0**——46,048 次"比较"、0 失败、计数逐字不变，正是本计划禁止的
  "检查对象丢失但门禁通过"。修法是按参数绑定几何：每个匹配块要求两侧 seed 点**不相同**
  （`q1 == q2` 即判失败："与自身比较是空转"），并各自与本侧参数的 `t·direction` mod 子群倒格对齐；
  `SweepBlock::read` 另按**本侧参数**验算块里每个折叠点（审计 F5 实测：删掉这条后日志逐字节相同 ⇒
  它在语料上**没有**检测力，真正关掉 M5 的是上面两条；保留为 belt-and-braces。用 mod 相等是因为边界
  上合并臂报告的是等价类代表元——第一版用精确相等，10038 的 `1/8` 立即失败，这个反例写进了测试注释）。同一 `M5` 变异现在 **exit 1（336,820 violations）**；只把**几何层**两侧取自
  `r1` 的变体 **exit 1**（576 个区间失败，报"seed 臂不在自己块的点里"）；把两个内点都塌到左端点
  （`M6`）**exit 1**（85,163 violations）。`interior_points` 同时改为拒绝非正区间（零长区间 = 与自身比较）。
  新回归 `the_sweep_binds_every_block_to_its_own_parameter`（错参拒绝 + 三点内点正值 + 非正区间报错）。
  **永久回归（example 10 项，其中卡 5 新增 6 项）**：字符匹配/排序表禁令与重数交换、匹配歧义、存储↔构造
  （同上测试内）、几何层按臂集合而非块序号配对（含打乱序、逐点分组变化、小群变大、块数变化）、
  gauge 载重与"仅 q/构造编号变化"正对照（10030 `DT1` 区间 `(1/8,1/4)`：构造点 `1/3`→`1/6`、2 阶小群、
  诱导字符 `−1`→`−√3`，gauge 后分数 1）、10038 `DT1` 的区间逻辑（`1/9∈(0,1/8)`、`1/7∈(1/8,1/4)`，
  `1/8` 不是任何区间的内点，跨边界比较按块数 6 vs 4 失败）、按参数绑定、recount 指纹行往返与坏行拒绝。
  **未做 / 限制（如实）**：① 母群形式边界是独立集合，但本语料上 `probe_parameters(parent)` 与
  `partition.boundary_parameters()` 给出同一组参数（实测 `parent_only_parameters = 0`），故"并集"这条
  在本语料**没有见证**，代码按并集实现但无法用本语料变异证明；② 区间内 stored 目标不存在，
  存储/构造互换只能由合成分支钉住；③ 同维数不同重数的目标对在本语料不存在，重数交换只能由模块测试钉住
  （见变异 ①④）；④ `--gate` 单独运行不跑 sweep（验收命令同时给两个 flag），但 sweep 自己的失败在
  `--domain-sweep` 单独运行时也 exit 1；⑤ 区间内两点是引擎侧经验控制，完整覆盖的数学依据仍是
  穷尽事件的分区推导（卡 6 做计数守恒与故障注入）。
* **卡 5 审核轮（两项独立对抗性审核，针对 `9a48424`，各自私有 worktree + 私有 target）**：
  **数学审核 无 P0，3×P1 + 4×P2；审计审核 无 P0，2×P1 + 7×P2**；全部接受或反驳并处理（本提交）。
  **数学 P1-3（反驳 + 补控制）**：审核方指出 sweep 在 seed 臂（最小母群臂）而非块的规范点上取
  gauge（实测只有 608/1168 个块两者相同），称"多余相位 `C ≡ 0` 无人推导或钉住"。本方推导证明
  `C ≡ 0` 是**定理**：gauged 值携带 `exp(2πi q_a·(R_h − I)τ_a)`（由 `(R_a^T v_a)·(R_a^{-1}w) =
  v_a·w` 化简），而区间内小群的 mod-`L*` 固定是**精确**固定 ⇒ 该项为 0；约化偏移 μ 项被 catalogue
  字符的代表元无关性吸收。推导写入 `FullStarBlock::target_little_character` 文档，并把前提做成
  **永久精确控制** `exactly_fixes`（逐匹配块 × 逐对齐操作 × 两侧；实测 **549,184** 次检查 / **0**
  不符，门禁断言 `checks > 0 && mismatches == 0`）；新单测
  `the_exact_fixity_control_distinguishes_mod_lattice_fixity`（同一旋转对 `(1/2,1/2,0)` 是 mod-`L*`
  固定但非精确、对 `(0,0,1/3)` 两者都成立——控制因此不是空转）。变异（去掉小群过滤）现在给出
  **686,560** 条 fixity mismatch + exit 1。
  **数学 P1-1（接受并修）**：stored 目标的 Bloch 相位是 pinned `k`，卡 1 gauge 对它未证明；现在
  `gauge_unified_targets` **fail-closed**（`refuse_stored_targets` + 单测
  `the_stored_branch_of_the_gauge_fails_closed`）。语料上该分支不可达（实测 `stored=0/174,672`），
  审核方另用穷举（5,756 对 × 全部臂 × 存储 k 与 ±k，**325,912** 次精确巧合全在边界、**0** 严格落在
  区间内）替代了本方原先两点式的证据——该穷举是其证据，本方未复跑。
  **数学 P1-2（接受为范围声明 + 记录）**：分区只枚举齐次谓词；未标注的还有 (a) 仿射的 stored-k 巧合
  （按上述穷举是边界专属）、(b) **约化墙**（审核方在更密网格上实测 **96** 个严格落在区间内，见证
  13719 SG 225 `SM1` `t=1/6`：`stored_k` 跳变而 gauge 后内容仍一致到 3.3e-16）、(c) 求解器的离散
  平凡化 χ₀。响应：把"报告的分解在区间内恒定"改写为"**gauge 统一后的小群内容**恒定，至多差引擎的
  规范代表元/枚举编号与 χ₀"（模块文档 + §3b + coverage §4b）；新增计数 `representative_shifts`
  实测 **168,408/168,408**（每一对的约化代表元都不同 ⇒ `stored_k` 不能当跨参数键）并**钉值**；
  约化墙本身按审核方测量记录在案，未由本方复跑。
  **数学 P2 全部处理**：`character_score` 的相位盲性写进文档（全局相位正是 gauge 自由度；恒等操作
  那项是维数——正实数——才锚定相位）；`point_character` 的错误契约与 `character` 一致（越界操作返回
  `OperationNotInParentGroup`，不再是 0/1.0，三个 star 类型都改）；`point` 多臂重合时 Component/
  Constructed 取**首臂**（Σ 恒等式以臂两两不同 mod `L*` 为前提）写进文档，sweep 的运行期恒等式检查
  是守卫。
  **审计 F1（P1，已修）**：sweep 的参数集**没有绑定到分区**——把 10038 `DT1` 的 `1/8` **移动**到
  `1/7`（不是删除）时门禁仍 exit 0，唯一变化是打印的 `parent_only_parameters` 0→1（分区见证被静默
  停止切割；最终数学审核 P2-d 更正措辞：**四块几何**恰出现在奇数八分之一上（`(1/4)Z` 的陪集），
  但**单条**合并关系的解集是含 0 的子群（见证 10038：各八分之一上合并事件数 30/4/14/4/…），
  区间比较看不见它是算术原因——分区支撑在 `(1/8)Z` 上时内点 `l+k/24`、`l+2k/24` 同时落在网格上
  当且仅当 `3|k`，实测 0/92,096 个三分点落在网格上）。现在 `sweep_label` 逐对断言
  参数集 == `partition.boundary_parameters()` ∪ 母群例外参数（集合相等），并把
  `parent_only_parameters == 0` 与 `multi_shapes == {[(1,1),(1,1)]: 6,264}` 钉成门禁断言。同一变异
  现在 **exit 1（11 violations）**，首条点名 `ordinal 10038 DT1`。**该控制覆盖不到的**：若变异发生在
  `boundary_parameters()` 内部（两侧一起动），由卡 3 的语料回归（八分之一网格钉值）负责。
  **审计 F2（P1，已修）**：per-arm 恒等式检查在第二侧用了左索引。现在按 side 取
  `r1.blocks()[index]` / `r2.blocks()[partner]`。**数字更正（`d66db48` 的审核轮）**：第一轮审核
  报的"23 处 panic"是进程中止前观察到的 panic 次数，不是对数；第二轮的仪表化计数实测
  **1,728 个匹配对 `index != partner`**（576 个区间 / 72 个 (记录,标号) / 25 个 ordinal；每个
  (记录,标号) 恰 24 个，是块 {4,5,6} 上的 3-循环）。本条先前的措辞已按此更正。
  **影响范围如实说明**：`Σ_点 = target_character` 对任意块都成立，所以旧写法**不会漏检**，只会把报文
  指到错的块（归属错误）。
  **审计 F3/F4/F5/F6/F7/F8/F9**：F3 两条打印量现在都钉成断言；F4 星大小/臂数/块维数比较此前无反例，
  现在在 `the_geometry_layer_matches_blocks_by_arm_set_and_not_by_index` 里各自单独构造合成不符并
  逐字断言报文；F5 见上（M5 归属更正）；F6 串行墙钟受负载影响（本方 465.45 s vs 审核方在并发编译下
  500.97 s，只作参考；本轮复跑 **466.83 s**）；F7 `contains(..).unwrap_or(false)` 会把格错误吞成
  `false`（两侧对称 ⇒ 不可见），现在 `engine_block` / `block_stat` 传播错误；F8 **残余**：label↔table
  绑定依赖 `t=1/4` 的内容锚点而非单射（审核方：964/1,006 记录存在同内容标签组），留给卡 6/7
  ——**卡 6/7 的记录未涉及 F8，该指针截至本轮仍悬空**；F9 见上。
  **`d66db48` 的第二轮审核（无 P0 级结论被推翻，但 2 个 P0 级"控制未绑定"被发现并已修）**：
  ① **P0-2**：精确固定控制的 `549,184` 只是**打印**，门禁只断言"跑过 + 无不符"，
  于是 `exactly_fixes` 恒为 true 时门禁仍绿，把循环缩到只剩恒等操作时检查数 549,184→336,816
  也**门禁与 12 项测试全绿**。现在门禁把检查数按独立关系钉住
  （**2 × Σ(小群阶 × 块对数) = 549,184**，即每块对每个对齐操作每侧一次），并加了
  **门禁级合成自检**（同一四分之一转对 `(1/2,1/2,0)` 必须非精确、对 `(0,0,1/3)` 必须精确）；
  变异实测：恒为 true → **exit 1**（自检 violation），只留恒等操作 → **exit 1**
  （`ran 336816 … predicted 549184`）。② **P0-3**：fail-closed 守卫的**调用点**未绑定
  （把 `refuse_stored_targets(block.targets())?;` 整行删掉时门禁与 12 项测试全绿）——现在守卫
  内联进 `gauge_target_slice`（`gauge_unified_targets` 的同一路径，字符读取以闭包注入），
  单测直接调用该函数并证明守卫在**读取任何字符之前**触发；删掉守卫的变异现在**测试失败**
  （门禁仍绿，因为语料不可达 —— 如实说明）。③ **P1-4**：`point_character` 的成员校验分支
  此前**零覆盖**，现在库回归在 `t=1/4`（stored 路径）与 `1/6`、`5/24`（constructed 路径）上
  断言外来纯平移对两个 accessor 都返回 `OperationNotInParentGroup`。④ **P2**：F4 合成反例
  是唯一见证、F7 传播在语料上不可见（无格错误注入测试）、`representative_shifts` 的两处文档
  互相矛盾（已统一为"度量约化代表元是否随参数变化，不度量约化墙"）、F1 控制的"未覆盖"
  其实被双重覆盖（分区内部改动会同时触发卡 3 语料回归与被钉住的 recount 块数 **27,507**；审核方
  对"把边界在 `boundary_parameters()` 内部移动"的重建实测是 11,009 探针 / **27,517** 块 / 29 种几何，
  门禁 exit 1 —— 先前的措辞写成"钉值 27,518/27,507"是错的，27,518 从未被钉住，已按实测更正）、
  `census:1496` 尚有一处 `let Ok(..) else { continue }`（卡 6 范围，5,756 的钉值使其收缩可见）。
  **`b2d39f3` 的验证审核（无结论被推翻，但发现 1 个新 P0 + 1 个 P1 + 4 个 P2，均已处理）**：
  ① **P0（操作数未绑定）**：把被检查的旋转**换成恒等**（循环、计数器、直方图都不动）时，549,184 次
  检查照跑、自检照过、门禁 exit 0 —— 即上一轮的控制只钉住了"跑了多少次"，没钉住"检查了什么"。
  现在新增 `little_fixity_non_identity_checks` 并按独立关系钉住
  （每个对齐小群恰有一个恒等 ⇒ `2 × (Σ(阶×块对数) − 块对数) = 212,368`）；计数器放在
  `check_exact_fixity(report, rotation, point)` **内部**，数的是**实际传进去的**那个旋转
  （第一版把计数写成"循环打算检查的操作"，同一变异仍能逃逸；另外第一版的预测式有优先级错误
  `2 * (sum).saturating_sub(..) = 0`，被门禁自己当场抓住，两处都已修）。同一变异现在 **exit 1**
  （`checked 0 non-identity rotation(s), predicted 212368`）；把操作数换成恒定的**非恒等**旋转也
  **exit 1**（409,412 violations，mismatch 计数抓住）。恒定的**非恒等**旋转无法藏身：它必然在某个点上
  不精确固定，被 mismatch 计数抓住。（如实说明：计数关系两侧都来自同一 `aligned` 列表，
  它钉的是"循环覆盖了列表"，**不是**列表本身的来源——列表来源由阶直方图钉值与普查 child-order
  交叉检查覆盖：`aligned.truncate(1)` 变异被那两条抓住，exit 1 / 82,693 violations。）
  ② **P1（Component 分支零覆盖）**：删掉 `ComponentStar::point_character` 的成员校验时整套电池
  （23 个测试二进制 614 项 + doctest + clippy + 普查门禁）**全绿**。现在新增库回归
  `a_component_star_rejects_a_foreign_operation`（SG 83 `GM3+GM4+` 对 `GM1+`/`P1` 子群，走到
  `ChildStarEvaluator::Component`），同一删除变异现在**测试失败**；测试自带"必须真的走到
  Component 星"的非空转断言。③ **P2**：门禁自检的**输入**现在也被绑定（两个点都必须满足小群自己的
  mod-`L*` 谓词，否则"两个点被换成同一个"的变异仍能过）；"独立关系"的措辞已按上一条收紧；
  "守卫在读字符前触发"只在测试把 stored 目标放首位时成立（已注明）；`target_character` 的拒绝由
  `character` 自身的校验给出、不经 `point_character`（已注明）；计数钉值与自检只在
  `--domain-sweep` 下运行（属已披露的"`--gate` 单独不跑 sweep"）。
  **本提交的验证**（源码 `baeeeb5c…`）：`--tests` 23 个二进制 **615 passed / 0 failed**（+1 为新的
  Component 星回归）、doctest 27、
  `--lib line_domain` 20、`--lib catalogue` 12、`--example line_domain_census` **12**、严格 clippy
  exit 0；`--gate --require-covered --domain-sweep` 8 线程与 `--sequential` 两次 exit 0（串行 wall
  470.12 s，随机器负载波动），钉值逐字未变、新计数 `168,408`、`549,184/0` 与
  **`212,368` 非恒等**入断言（含门禁级合成自检与其输入绑定）；三个 TSV 串并**逐字节相同**（SHA 仍 `c7b8606e…` / `07dedd42…` / `a14598c1…`）；
  family / ledger / 全局三门禁审计全部 exit 0。

* **卡 5 外部审核轮（第三条独立审核线，针对 `d66db48`，两条 P2，均已修）**：
  ① **同调比较的重排对称性**：`cohomologous_to` 允许按旋转重排一侧，但求解器仍把**下标 0** 当
  恒等元（`cocycle_is_a_coboundary` 的变量消元把恒等元的相位 gauge 成 0，`generators()` 的生成
  元闭包从 0 开始）。审核方用 D4 fixture 造**非零** coboundary（`φ[7] = 1/4`，`ω = δφ`）再整体
  反转操作与 cocycle 排列，实测 `ω_rev → 平凡 = false` 而 `平凡 → ω_rev = true`（同调关系
  失去对称性；旧的重排测试只用非 coboundary 的 D16 section，两个方向都给 false，所以看不见）。
  现在新增 `LittleCoGroup::identity_position()`（找**零平移**恒等元），`cocycle_is_a_coboundary`
  与 `generators()` 都用它，`cohomologous_to` 构造商群后再把恒等元换回首位（保持结构体
  "identity first" 的文档不变量）。新回归
  `a_nonzero_coboundary_compares_symmetrically_after_reindexing`：四个方向断言（coboundary ↔
  平凡、重排 ↔ 平凡、重排 ↔ 原）加**直接**对求解器的断言（重排后的 coboundary 仍是
  coboundary、重排后的 D16 section 仍非 coboundary）。变异实测：把求解器的 identity 或
  `generators()` 的 span 退回 0 → 该测试**失败**（原先两者都能逃逸）。
  ② **字符匹配的相位/归一化门禁**：`character_score` 用的是归一化内积的**绝对值**，只判共线，
  于是 `[1,1]` 与 `[-1,-1]` 被当成同一目标（分数 ≈ 1；审核方把第二侧全部 174,672 个统一后
  字符乘 −1，整套门禁仍 exit 0 且报告逐行不变）。现在改为**有符号**的归一化内积（取实部），
  并在 `gauge_target_slice` 里加字符合法性校验：所有分量有限、且 `χ(E)` 必须等于报告维数
  （正实数）——卡 1 gauge 消掉之后没有残余相位自由度，`−1` 会把 `χ(E)` 变成负维数，本就不是
  任何表示的字符。变异实测：审核方的"第二侧全局乘 −1"→ **exit 1**（46,048 区间全失败、
  **168,412** violations，报文"has no character partner"）；把 `abs()` 改回去 → 新回归
  **失败**。新回归：`the_matcher_uses_characters_and_not_a_sorted_term_table` 增加全局符号翻转
  与有符号分数断言，新测试 `the_gauge_validates_the_character_at_the_identity`（`χ(E) ≠ 维数`、
  非有限分量、缺零平移恒等元三种错误）。**语料不受影响**：最差匹配分数仍是
  `0.99999999999999978`，46,048 区间 0 失败。**本提交的验证**（源码
  `examples/line_domain_census.rs` = `54e44650…`、`subduction_catalogue.rs` = `569579d7…`）：
  `--tests` 23 个二进制 **616 passed / 0 failed**（+1 为新的重排对称性回归）、doctest 27、
  `--lib line_domain` 20、`--lib catalogue` **13**、`--example line_domain_census` **13**、
  严格 clippy exit 0；`--gate --require-covered --domain-sweep` 8 线程与 `--sequential` 两次
  exit 0（串行 465.92 s），46,048 区间 0 失败、钉值未变；三个 TSV 串并**逐字节相同**且 SHA
  未变（`c7b8606e…` / `07dedd42…` / `a14598c1…`）；family / ledger / 全局三门禁审计 exit 0。
* **卡 6（接入门禁）✅ 已完成（本轮提交）** 唯一改动文件 `examples/line_domain_census.rs`（库零改动）。
  **① 边界点进入 sweep**：`sweep_label` 现在对每个 (记录,标号) 在 `probe_parameters(parent)` 的
  **每个**参数上跑生产 `subduce_line_at_parameter`（此前只有区间内点）。实测 **46,048 边界点 /
  46,048 成功 / 0 失败**，失败报文带 ordinal、标号、参数与引擎错误原文；计数在调用点前后各加一次，
  所以 `boundary_points == successes + failures` 结构性成立（门禁断言 + 钉值）。两个取自返回分解的
  数（父维数和 == 覆盖维数和 == **429,888**）与审计独立累计的闭式 `Σ(参数数 × 小维数 × 臂数)` 相等
  ——这条使"计数器对但引擎没被调用"的假成功无法蒙混（本方变异实测：假成功 → exit 1 / 3 violations）。
  **② 直接重算谓词与残类**（最终数学审核 P2-b 收紧措辞：独立于**求解器与残类机械**，但
  臂表、旋转集合与子群倒格仍取自分区对象——它们的独立锚点是钉住的维数恒等式 73/73）：新
  `CensusRelation` 用自备算术枚举全部 `(i,j,R)` 三元组
  （`(i,i,1)` 除外），差向量显式算出、在子群倒格基下取坐标、按 `t` 缩放判整；由各关系残类并集
  （有理 LCM + `Lattice::coordinates`）**独立推出**边界集，在每个边界点逐类比对事件计数，在每个区间
  内点断言无非恒真关系成立，并用轨道–稳定化子 `|G|/|Stab|` 重算臂数。实测 **2,477,298** 条关系
  （== 逐对 `n²r−n` 闭式）、**205,044** 条恒真（== 分区 `permanent_counts` 合计）、边界集
  **46,048/46,048** 相符、谓词实例 **18,178,032**（边界）+ **36,356,064**（内点）；两条"恒等式"
  （`evaluated×pairs == boundaries×(relations−permanent)` 与
  `interior_evaluated×pairs == 2×intervals×(relations−permanent)`）**在本语料上只是
  8/8 均匀网格的代数推论**（最终数学审核 P2-a：逐对直方图都是 `{8: 5756}`，所以两边都退化成
  `×pairs`；它们的残余检测力是非对称漏算，均匀同时缩小要由 `relations == n²r−n` 抓）、
  内点成立关系 **0**、
  臂 **50,226**（5,756 次检查 / 0 分歧）、分歧 **0**。
  **③ 消除静默跳过**：`records_of` 的两处（行读取失败、child sg 超 `u8`）、`block_dimensions` 的
  `unwrap_or(0)`、帧包含检查的 `contains(..).unwrap_or(false)`、generic 采样的 `if let Ok` 全部改为
  计数失败/显式错误并接入门禁；`if gate {}` 块内的 `boundary_errors` 等按卡片要求原样保留（其
  `little_co_group_order` 分支只计数不报报文，已在报告说明）；其余 `unwrap_or("")`（报文默认）、
  锁中毒、`official.ok()`、`content.ok()` 就地注明为防御性且仍被既有门禁捕获。
  **④ 故障注入（example 测试 19 项，新增 6 项）**：10038 `DT1` 删 `1/8` → 独立重推的边界集报
  `does not cut [1/8]`；同一变异下突变区间 `(0,1/4)` 的两个三分点 `1/12`、`1/6` **都是 generic**
  （已断言：切口是点事件，区间比较原理上看不见），被删切口本身经 `match_block_geometry` 是
  **6 vs 4** 块数变化；13688 `SM1` `1/8` 借用他块 source → `check_blocks` 自身计数与引擎读数两条
  报文齐发；用 10030 的嵌入喂 10038 的边界通过程 → 8/8 计数失败、每条含引擎错误原文、守恒仍成立；
  另有正对照与门禁级**合成自检**（诚实夹具不报、记录计数改 `0/1/0` 必报、边界 `1/2→1/4` 必报，
  夹具数钉 **3**）。**本方独立复跑的源码变异**：删边界通过程 → exit 1（6 violations）；假造成功
  不调引擎而计数不变 → exit 1（3 violations，维度闭式 + 钉值）；删边界计数比对 → exit 1
  （仅合成自检可见，1 violation，如实说明）；残类返回空 → exit 1（**5,760** violations，边界集不符）；
  只审第一个内点、删轨道–稳定化子、枚举丢恒真关系亦全部 exit 1（实现方实测 2/3/10,917 violations）。
  **验证**（源码 `84ac1786…`）：`--gate --require-covered --domain-sweep` 8 线程 exit 0（本方
  1m39.8s 量级）、`--sequential` exit 0（本方 wall **564.88 s**）；`probes=42073 stored=33985
  constructed=8088 unsupported=0 errors=0` **逐字未变**；三个 TSV 串并**逐字节相同**且 SHA 未变
  （`c7b8606e…`/`07dedd42…`/`a14598c1…`）；`--tests` 23 二进制 **616/0**、doctest 27、
  `--lib line_domain` 20、`--lib catalogue` 13、example **19**、严格 clippy exit 0；family / ledger /
  全局三门禁审计 exit 0。**未做/限制（如实）**：① 参数集绑定无法由 `FullStarPartition` 数据变异
  触发（两侧同源），见证仍是卡 5 的库内变异；② 边界计数比对在语料上只走"相等"方向，靠门禁级合成
  自检绑定，删掉自检调用与钉值本身不可检测（belt-and-braces）；③ `records_of` 两处转换在语料上
  不可达（0 次），是 fail-closed 栅栏；④ `--gate` 单独不跑 sweep（验收命令给两个 flag），
  `--domain-sweep` 单独运行在自己的失败上 exit 1（已实测）；⑤ 边界答案的维数守恒是 belt-and-braces
  （引擎已自检）。
* **卡 7（全量重算、独立审核、提交与文档收口）✅ 已完成（本轮提交）** 两项**独立终审**
  （各自私有 worktree + 私有 target）跑在 `36925ed` 上：**数学终审无 P0**（2×P1 + 4×P2）、
  **审计终审无 P0 结论被推翻但对卡 6 发现 2 个新 P0 级空转**，全部处理（本提交）。
  **审计 P0-1（边界通过程未绑定引擎）**：把"每 (记录,标号) 只调一次引擎、8 个参数复用答案"
  放进去时门禁 exit 0、报告逐字节相同——因为 `parent_dimension()` 是每对的常数、
  `covered_dimension()` 被引擎自证相等、"独立闭式"就是同一个乘积。现在边界通过程为**每个**
  已答参数记录引擎自己的**块数**，门禁钉住直方图 `{1: 21872, 2: 10752, 3: 12356, 4: 628, 5: 440}`
  （和 = 46,048）；复用答案的变异给出 `{1: 46048}` → exit 1。**审计 P0-2（内点审计可重复同一点）**：
  `[first, first]` 变异原本全绿；现在逐区间按**实际迭代到的**参数去重，门禁要求
  `distinct == 2 × intervals` 且 `repeats == 0` → 同一变异 exit 1（46,052 violations）。
  两个绝对钉值再配**门禁级合成自检**（诚实/复用答案/丢项 × 诚实/重复/丢项共 6 个夹具，夹具数钉 6；
  把判定掏空 → 自检报 2 条）。
  **数学 P1-a**：恒定命题补上"连续性 + 整值性"论证（`subduction_line_domain.rs` 模块文档）；
  **P1-b**：gauge 前提（seed 臂是类的最小臂 ⇒ gauge 点恰是它自己的倍数）从散文前提升级为
  **精确相等**的运行期控制；**P2-a/b/d** 措辞按审核更正（两条"恒等式"只是 8/8 均匀网格的代数
  推论；"独立"限于求解器与残类机械，臂表/旋转集合/倒格仍取自分区对象，独立锚点是钉住的
  维数恒等式 73/73；10038 的四块几何是陪集而单条关系解集含 0，区间比较看不见它是 `3|k` 的算术）。
  **卡 7 要求的口径**：完整分区 **46,048 边界 = 8 × 5,756**、**46,048 区间**；新增（超出旧参考
  候选集的）**11,009** 个边界按事件种类
  `[小群增强仅, 臂合并仅, 轨道识别仅, 多种] = [0, 2,100, 0, 8,909]`（和为 11,009，门禁断言）；
  实际检查：**46,048 边界点 + 92,096 内点 = 138,144 次生产分解**、168,408 块对、174,672 目标对；
  逐块 cocycle/source 分类见卡 4（80,293 块；块来源 54,718/25,575/0；块自己的非平凡类
  7,828/408/0；订正边界表 4,138/192/0）；**失败/未覆盖/跳过**：主探针 `unsupported=0 errors=0`、
  sweep `0 failed intervals`、边界通过程 `0 failed`、audit `0 disagreements`、recount 失败 0。
  **哪些是数学结论 / 哪些是运行验证**（数学终审逐条给出）：分区穷尽性对**齐次谓词**是定理，
  "分区恰为八分之一网格"是语料测量；卡 1 coboundary 定理是定理（前提"区间内小群恰为 P"由分区
  给出，也是定理）；**重数恒定本身是定理**（连续性 + 整值性，P1-a 补的论证），引擎侧两点控制是
  测量；残类并集与轨道–稳定子臂数是定理，其与分区的数值相等是测量；两处外部 P2 修法是定理级；
  "区间内无 stored 目标""无约化墙内容变化"是测量（数学终审另用 100,480 个新内点加固）。
  数学终审另记录：其独立实现对**每对**的边界数直方图都是 `{8: 5756}`、逐对闭式维数与臂数 0 分歧、
  全 5,756 对边界集 == 八分之一网格、0/92,096 三分点落在网格上、gauge 点精确性 21,051/21,051。
  **验证**（源码 `examples/line_domain_census.rs` = `d8fd7b94…`、`subduction_line_domain.rs` =
  `fbebc9a5…`；`AGENTS.md` = `87dcf5eb…`、coverage = `60fd231d…`）：
  `--gate --require-covered --domain-sweep` 8 线程与 `--sequential` 两次 exit 0（串行 wall 564.01 s）；`probes=42073 stored=33985 constructed=8088 unsupported=0 errors=0` 逐字未变；
  三个 TSV 串并**逐字节相同**且 SHA 未变；`--tests` 616/0、doctest 27、`--lib line_domain` 20、
  `--lib catalogue` 13、example 19、严格 clippy exit 0；family / ledger / 全局三门禁审计 exit 0。
  **残余（如实）**：① 每个绝对钉值本身可被删除而不被发现（门禁级合成自检只覆盖绑定判定与审计
  自检；`SELF_CHECK_CASE_PIN`/`BINDING_CASE_PIN` 是唯一被测试断言的两个）；② anchor 内容 oracle
  仍按报文子串 `"!= pinned"` 键控（`census:6170` 读 `census:4634` 写），改措辞会静默关闭它；
  ③ `--gate` 单独不跑 sweep；④ 墙钟数字随机器负载波动（终审在 load 7–10 下测得 217 s / 718 s）。
  ⑤ **本轮新增**：`CHARACTER_SIDE_PIN` 也有结构性等式（`2 × matched target pairs`）与门禁合成自检
  兜底，但删掉钉值＋等式仍不可见；`BINDING_CASE_PIN` 已由 6 改为 18。
* **卡 7 外部复核轮（第四条独立审核线，针对 `67a95fe`）：1×P1 + 2×P2，全部接受并修复（本提交）**。
  三项都是**验收证据的绑定缺口**，数学论证本身未被推翻（复核方原话：完整分区、coboundary、
  连续性＋整值性论证未发现新反例；发现针对验收证据，正常数据无分解数值错误）。复核方在原始树上
  复现：三处变异各自都让门禁 exit 0 且四份终报逐字节相同。
  **① P1 字符比较退化为自比**（第二侧读取）：把第二侧改成重读第一侧的块/点/操作后，跨参数比较
  变成"左 vs 左"，下游全部计数、匹配与钉值照旧通过。新增 `SweepSide`（引擎答案 + 本侧参数 +
  块下标 + seed 臂 + seed 点）与 `ReadSource`/`SideReading`：`SweepSide::block()` 在**读任何字符
  之前**逐项校验（答案自己的参数 == 本侧参数、块下标存在、seed 臂属于该块、seed 点属于该块），
  `read()` 记录的 provenance **取自被校验的答案本身**，配对层面由 `side_pair_error` 要求两侧
  记录到的参数分别是本区间的两个参数且互不相同。计数 `character_side_checks`（在读取路径内按
  目标向量累加）与 `character_side_mismatches`；门禁断言 `mismatches == 0`、
  `checks == 2 × matched target pairs` 且 == 钉值 **349,344**。变异实测：第二侧读成第一侧 →
  **exit 1**、**168,408** 条 wrong-side reading、共 168,411 violations。新回归
  `the_character_reading_is_bound_to_its_own_side` 走该调用路径：误读读数结构上完全合法、向量与
  左侧逐位相同（分数 1.0），只有 provenance 检查拒绝；另覆盖块下标越界、外来臂、他参数的点、
  错参数四类拒绝。
  **② P2 边界直方图未绑定到实际参数**：把 `t > 1/2` 反射成 `1 − t` 后每对只问 5 个参数，
  46,048 个参数组合中 **17,268** 个（=3×5,756）从未分解，而块几何在反射下不变，钉住的直方图与
  维数和全部照旧。修法：每次成功把 `result.parameter()` 与请求比对
  （`boundary_parameter_mismatches`）、逐对按**返回的**参数键比较多重集（`boundary_key_error`），
  并累加 requested/answered 两张 `(num,den)` 映射由 `boundary_parameter_binding_error` 要求
  **完全相等**（同时覆盖"复用一个答案"这一 `36925ed` 终审 P0）。变异实测：反射 → **exit 1**、
  `8 requested / 5 answered`、**17,268** mismatch、5,756 对键不符、共 23,027 violations。新回归
  `the_boundary_pass_binds_its_answers_to_its_requests` 走真实调用（诚实 8/8 键、每键 1 次）并用
  反射键表与"一键答八问"夹具驱动判定。
  **③ P2 内点去重数的是循环变量**：把第二次求值实参由 `&parameter` 换成 `&first`，审计实际把
  第一个内点算了两遍，而记录的两个"参数"仍不同。修法：`relation_counts(..)` 在**求值入口**把实参
  push 进 `recorded`（与判定同一绑定），区间结束后由 `recorded_parameters`（**独立去重计数**；
  第一版误用只排序不去重的 `sorted_parameters(..).len()`——`Rat` 无 `Ord` 所以那个 helper 不
  dedup——被门禁合成自检当场抓住并修正）与 `interior_record_error` 判定"恰好两个、互不相同"；
  `interior_distinct/interior_repeats` 改由记录值驱动，边界关系循环接入同一入口记录并断言与
  claimed 集等势。变异实测：`&first` → **exit 1**（"recorded the same evaluated parameter 1 time(s)
  over 2 point(s)"）、**92,100** violations（`36925ed` 那一轮的 46,052 是同一变异在旧代码上的数，
  见上条卡 7 终审；本条是本次修复后的数）。新回归 `the_interior_audit_records_what_it_evaluates`
  直接以重复实参调用真实记录路径。
  **门禁合成自检**扩到 **18** 个夹具（`BINDING_CASE_PIN = 6 → 18`）：原 6 + 键表诚实/反射/复用 +
  累积映射诚实/反射/复用 + provenance 诚实/两向自比 + 入口记录诚实/重复/缺失。
  **本方自查把"同一类缺口"在其余调用点上关掉（不是只修被报的那一处）**：
  `answered_parameter_error(result, requested)` 抽成统一守卫并接到其余生产调用点——sweep 的两次
  内点分解、主探针通过程（`for (parameter, census_order) in parameters` 里先把循环项存成
  `requested`，再与答案比对；不一致时**不记录该探针**）、full-star recount 通过程、recount
  witness；门禁另新增"recount 通过程自身 `failures` 为空"的断言（此前**行已发射之后**记录的失败
  ——维数不符、块统计——只打印，聚合与钉值全不动）。自查变异（先做后跑）另发现并修了两处同族缺口：
  ① **内点分解**把 `t>1/2` 反射成 `1−t`（连守卫一起重绑）时门禁 exit 0——现在分解结果必须按
  **返回参数**等于区间自己的两个三分点（`answered == [first, second]`，比较对象来自 `interior_points`，
  循环内重绑无法满足）；② **recount** 同样反射时门禁 exit 0（几何反射不变 ⇒ 11,009/27,507/
  28 种几何/1,692 对全部照旧）——现在 recount 的**返回参数集**必须等于它自己的 `added` 边界列表。
  关系审计另有 `recorded == [first, second]`（区间自身）与 `recorded_parameters`（入口记录）两条。
  **本提交的变异电池（8 个，全部先做后跑，逐个还原并复核 sha256；8/8 exit 1）**：
  p1 第二侧重读第一侧（168,408 wrong-side reading / 168,411 violations）；
  p2a 边界反射（8 requested / 5 answered、17,268 mismatch / 23,027）；
  p2b 内点实参重复（92,100）；p3 内点分解反射（23,034，首条点名区间与反射后的点、
  `character readings` 掉到 174,672/87,336 即一半区间被重复覆盖）；p4 recount 反射（7,461）；
  p5 行后注入 recount 失败（11,010，只有新断言能看见）；p6 seed 臂与 gauge 点不对应（43,658）；
  p7 主探针反射（同 p3 的守卫形状，见本轮验证）。**残余（如实）**：
  绝对钉值仍可被删除而不被发现（见上条⑤）；`boundary_parameter_binding_error` 是逐对键比较的
  聚合兜底（逐对比较用的是真实请求列表）；`--domain-sweep` 报文新增两行打印（TSV 与全部钉值未变）；
  "同一守卫接到 4 个调用点"由 p3/p4/p7 三个变异分别证明三个调用点，`recount_witnesses` 未单独变异
  （其两个 pinned 参数都 < 1/2，反射是恒等，见 p7 说明）。
  **本提交的验证**（源码 `examples/line_domain_census.rs` = `238d056a…`；8 个变异逐个还原后复核
  sha256）：8/8 exit 1（p1 **168,411**、p2a **23,027**、p2b **92,100**、p3 **23,034**、
  p4 **7,461**、p5 **11,010**、p6 **43,658**、p7 **24,171** violations）；
  `--gate --require-covered --domain-sweep` 8 线程 exit 0（wall 130 s）与 `--sequential` exit 0
  （wall 634 s，随负载波动），`probes=42073 stored=33985 constructed=8088 unsupported=0 errors=0`
  逐字未变，新计数 `character readings: 349344 provenance check(s) over 174672 matched target
  pair(s), 0 reading(s) recorded from the wrong side`、`boundary pass parameter binding:
  8 requested key(s) / 8 answered key(s), 0 mismatch(es)`、`46048 interval(s) / 0 failed`、
  `92096 interior point(s)`；三个 TSV 串并**逐字节相同**且 SHA 未变
  （`c7b8606e…` / `07dedd42…` / `a14598c1…`；行数 42,074 / 80,294 / 11,010）；
  `--tests` 23 二进制 **616/0**、doctest 27、`--lib line_domain` 20、`--lib catalogue` 13、
  example **22**（+3）、严格 clippy exit 0；family / ledger / 全局三门禁审计
  （`full_success=366260/366260`，`VERDICT complete scope=global`）与四个 python 门禁测试、
  离线 oracle / other-rows 全部 exit 0。
* **卡 7 外部复核轮的第二次复核（第五条审核线，针对 `9ceedc2`，私有 worktree + 私有 target）：
  3×P0/P1 + 3×P2，全部接受并修复（本提交）**。复核方给出**三个自己的单行变异**，各自让门禁
  exit 0 且报告与全部计数/钉值逐字不变，另复现了上一轮的两个变异（p1、p2a），并指出两处文档
  与一处计数措辞问题。三项绑定缺口的共同形状是**"校验的不是它实际持有的操作数"**。
  **P0-1 边界通过程**：把 `t>1/2` 反射成 `1−t` **并把循环变量一起重绑**（记录与守卫一起移动）
  → `5 requested / 5 answered`、仍打印 `46048 boundary point(s)`，46,048 个参数组合中 **17,268**
  个从未分解；缺的是"请求键锚定到**调用方的参数表**"（recount 有 `added` 这层锚点，这条路没有）。
  修法：循环项先存成 `requested_here`，循环结束后把**引擎实际回答的参数**与 `parameters` 本身
  比较（本对内有引擎失败时跳过——那已是致命违规）。变异 n1 现在 **exit 1 / 5,757**。
  **P0-2 比较的操作数**：两侧读数都诚实、计数器仍 349,344，但 `let other_targets = targets;`
  让 174,672 次跨参数比较全变成自比；它甚至**掩盖**了"第二侧全部向量取负"这一总崩溃（诚实
  操作数下同变异 **exit 1 / 168,413**，加上操作数交换后 exit 0）。修法：provenance 检查与字符
  匹配合并为一个函数 `compare_readings(&first, &second, …)`，交换只能作为**实参**出现、并被
  provenance 检查在读任何字符之前拒绝；新回归断言交换被计数且 **`targets == 0`（不比较任何
  字符）**，诚实对作正对照。变异 n2 / n2b 现在 **exit 1**（168,413）。
  **P1-3 recount witness**：把 `1/8` 重绑成 `1/9`（守卫随动）→ 两次迭代都走 `1/9` 分支，
  10038 的合并见证与 10030 的阶 4 见证从未被检，exit 0。修法：循环项存成 `requested_here`，
  并把**返回参数**锚定到 `witnesses` 列表；两个见证都在场也顺带把"按参数分支"的期望两侧都走到。
  变异 n3 现在 **exit 1**（4 violations，首条点名 10030 的阶 4 见证）。
  **P2-6 计数位置**：`character_side_checks` 的文档写"在读取路径内累加"，实际在调用点，于是
  绕过 `SweepSide` 但保留自增仍让钉值绿。现在自增移进 `SweepSide::read`：绕过读取路径时计数为
  0、`targets` 钉值（0 vs 174,672）随即触发；变异 n4 现在 **exit 1**（3 violations）。
  **同类加固**：主探针通过程新增"记录的探针参数 == 调用方 `parameters`"锚点；区间内两条锚点
  （内点分解、关系审计记录）的期望点改为在锚点处**从 `(left, right)` 重算**，循环内重绑
  `first`/`second` 无法移动它们；边界通过程的循环项与 witness 通过程的循环项都改为独立命名。
  **P2-4（文档数字）**：描述**本提交** p2b 的句子写成 46,052（那是 `36925ed` 那一轮旧代码上的数），
  本提交实测 **92,100**；两处文档已改正并保留两者区别。
  **P2-5（提交信息）**：`9ceedc2` 的信息里写的源码 sha `673c46f0…` 是编辑过程中的中间版本
  （那一版上 p3/p4 还 exit 0），实际提交内容是 `238d056a…`；提交信息不可改写，本条与本提交
  即为更正记录。
  **P2-7（钉值断言）**：`AGENTS.md` 曾说 `SELF_CHECK_CASE_PIN`/`BINDING_CASE_PIN` 是"两个被测试
  断言"的钉值，实际只有前者有测试断言（`BINDING_CASE_PIN` 只在门禁里）。现在新增 example 测试
  `the_binding_self_check_drives_every_fixture`（断言夹具数 == `BINDING_CASE_PIN` 且无 violation），
  该句话因此成立；example 测试 22 → **23**。
  **P2-8（负结果，如实记录）**：复核方另试了"两侧各自读对方的操作列表"的变异（其 n5），实测
  **exit 0 且报告逐字节相同**，但这是一个 **no-op**：`child_little_group` 从参数无关的子群 Hall 帧
  重建每个 `ExactSeitz`，两侧对齐列表的元素本来就相同，所以它**不构成任何证据**（其 F8）。
  **本提交的验证**（源码 `examples/line_domain_census.rs` = `d44415b4…`；14 个变异跑在紧邻的上一版上，
  两版唯一差别是删掉一个未使用的绑定，`git diff` 可核）：**14 个变异全部先做后跑、
  逐个还原并复核 sha256，14/14 exit 1**——p1（第二侧重读第一侧）**168,413**、p2a（边界调用反射）
  **23,027**、p2b（内点实参重复）**92,100**、p3（内点分解反射）**23,034**、p4（recount 反射）
  **7,461**、p5（row 之后注入 recount 失败）**11,010**、p6（seed 臂与 gauge 点不对应）**43,658**、
  p7（主探针反射）**24,171**、n1（边界反射且请求重绑）**5,757**、n2/n2b（比较操作数交换 / 再加
  第二侧取负）**168,413**、n3（witness 重绑）**4**、n4（绕过读取路径保留计数）**3**、n6（第二侧
  取负、操作数诚实）**168,413**；`--gate --require-covered --domain-sweep` 8 线程与 `--sequential`
  两次 exit 0（wall 119 / 574 s），`probes=42073 stored=33985 constructed=8088
  unsupported=0 errors=0` 逐字未变，`character readings: 349344 provenance check(s) over 174672
  matched target pair(s), 0 reading(s) recorded from the wrong side`、`boundary pass parameter
  binding: 8 requested key(s) / 8 answered key(s), 0 mismatch(es)`、`46048 interval(s) / 0 failed`、
  `92096 interior point(s)`；三个 TSV 串并**逐字节相同**且 SHA 未变
  （`c7b8606e…` / `07dedd42…` / `a14598c1…`）；`--tests` 616/0、doctest 27、`--lib line_domain` 20、
  `--lib catalogue` 13、example **22**、严格 clippy exit 0；family / ledger / 全局三门禁审计
  （`366260/366260`，VERDICT complete）与 python 门禁、离线 oracle 全部 exit 0。
  **残余（如实）**：三条新锚点（`parameters` / `witnesses` / 记录到的探针参数）都只由变异证明，
  没有绝对钉值；绝对钉值本身仍可被删除而不被发现；`recount_witnesses` 的返回参数锚点之外，
  其"两参数都 < 1/2"使得反射是恒等，未单独做反射变异（n3 用的是 1/8→1/9 重绑）。

* **第五条审核线的复验（针对 `9d0a7fd`，同一复核方、私有 worktree）：复核方确认上一轮修复全部生效，
  同时给出**三个新的同类逃逸**与两个残余；本轮按它的建议把锚点移到**持有该操作数的调用方**（本提交）**。
  复验确认：n1 → exit 1 / 5,757；n3 → exit 1（其形状 2 条，我方形状 4 条，都 exit 1）；n6 / n7 对照
  exit 1；n5 证实是 **no-op**；文档 92,100 与 `36925ed` 归属正确；诚实门禁、example 23/0、
  `--tests` 616/0、doctest 27、`--lib` 20/13、clippy `-D warnings` 全部复现。
  **① P0（等效）`compare_readings` 仍可自比**：把函数体内的 `match_targets(left, right, …)` 写成
  `match_targets(left, left, …)`（实参都在函数体内，不是调用点的交换）→ exit 0、报告逐字不变、
  23/23 测试绿，并**掩盖**第二侧整体取负（诚实操作数下 exit 1 / 168,413）。修法（复核方建议，已采纳）：
  `compare_readings` 改为**接收两侧 `SweepSide` 并在内部 `read()`**——把同一侧传两次会得到两条都记录
  `t1` 的读数，`side_pair_error` 直接拒绝；另给每个向量打上 `origin: Option<ReadSource>`（**产出它的
  读数**；未盖章是可见占位符、fail-closed），并对**实际参与比较的两个操作数**跑
  `operand_origin_error`：把一侧向量当另一侧用、或未盖章的向量，都在比较任何字符之前失败。新回归
  `the_character_reading_is_bound_to_its_own_side` 覆盖诚实对（1 个目标）、同一侧两次（计数 1、
  `targets == 0`）、操作数来源不符、未盖章向量四类。
  **② P1 边界锚点（m8）**：在 `sweep_boundary_pass` 顶部把 `parameters` 反射后重新绑定（**移动函数
  自己的输入**）→ exit 0、`5 requested / 5 answered`、17,268/46,048 未分解（example 测试能抓，
  门禁抓不到）。修法：`sweep_boundary_pass` 返回**引擎回答的参数列表**，锚点移到 `sweep_label`
  （参数列表在那里已对分区验证过）并与 `parameters` 比较；函数内锚点保留为 belt-and-braces。
  **③ P1 区间锚点（m11）**：在 `sweep_interval` 顶部反射 `(left, right)` → 两条"从区间重算"的锚点
  一起移动 → exit 0、报告逐字不变、23/23 绿。修法：`sweep_interval` 返回它实际分解与记录的两个参数
  列表，锚点移到 `sweep_label`（它拥有 `(left, right)`，用 `interior_points` 自己重算期望点）。
  同理 witness 列表也移进 `probe_record`（调用方），`recount_witnesses` 返回回答参数。
  **④ P2 残余（如实，本轮实测）**：把 `compare_operands` **函数体内**那一行
  `match_targets(left, right, …)` 直接改写成 `match_targets(left, left, …)`（m2/m2b：第二侧照旧读、
  provenance 与 `origin` 检查都看的是未被改的 `left`/`right`）→ **exit 0、报告逐字不变、23/23 测试绿**，
  并掩盖第二侧整体取负。同类还有"手工伪造读数 + 手工补计数"。这是"**控制看不见自己的删除**"这一类：
  诚实数据通过一切结构检查、按定理跨参数字符本来就相等，输出层无法区分自比与正比；与"绝对钉值可被
  删除"同族，就此披露、不再声称已闭合。**第三次复验（针对 `b79a028`，同一复核方）追加两点**：
  ① 复核方发现 `compare_operands(left, left, &first.source, &first.source, …)` 这种**把操作数与它被对照的
  provenance 一起搬动**的两实参调用点改写仍 exit 0（转发的 source 实参使检查自洽）；现在
  `compare_operands` 改为**只吃两个 `SideReading`**：参数不同（i）、每个操作数对照**它自己**读数的
  `source`（ii）、匹配两份读数自己的 `targets`（iii），**没有可转发的 source 实参**；复核方的 r2mb/r2mb2
  现在 exit 1，`AGENTS.md`/coverage 里"调用点一侧的改写全部闭合"这句话在此之前是**不成立**的（复核方
  指出，已按本段更正）。② P2：`clippy --all-targets` 不 lint example 的 `#[cfg(test)]` 模块，三个测试里
  `sweep_boundary_pass(...)` 丢弃 `Result` 产生 `unused_must_use` 警告——现在三处都绑定返回值，
  `the_boundary_pass_binds_its_answers_to_its_requests` 还断言"回答的参数集合 == 传入列表"。
  **⑤ 复核方指出**：上一轮文档里"14 个变异跑在紧邻上一版、`git diff` 可核"一句在本仓库**不可核**
  （`55d1a50…` 不在对象库里），本轮改为列出**在最终源码上**重新跑过的 16 个变异。
  **本轮验证**（源码 `1050c84f…`）：**16 个变异在最终源码上重跑**——14 个 exit 1：p2a **28,783**、
  p2b **138,148**、p3 **23,034**、p4 **7,461**、p5 **11,010**、p6 **43,658**、p7 **24,171**、
  n1 **5,757**、n2 **168,413**、n3 **4**、n4 **4**、n6 **168,413**、**m8 5,757**、**m11 23,040**
  （p2a/p2b 的条数比上一轮多，是因为调用方锚点也各报一条；m8/m11 正是本轮新锚点抓到的），
  2 个是上面④的残余（m2/m2b → exit 0）；`--gate --require-covered --domain-sweep` 8 线程与
  `--sequential` 两次 exit 0（wall 109 / 565 s），`probes=42073 stored=33985 constructed=8088
  unsupported=0 errors=0`、`character readings: 349344 / 174672 / 0`、`boundary pass parameter
  binding: 8 / 8 / 0`、`46048 interval(s) / 0 failed`、`92096 interior point(s)` 逐字未变；
  三个 TSV 串并**逐字节相同**且 SHA 未变（`c7b8606e…` / `07dedd42…` / `a14598c1…`）；
  `--tests` 616/0、doctest 27、`--lib line_domain` 20、`--lib catalogue` 13、example **23**、
  严格 clippy exit 0；family / ledger / 全局三门禁审计（`366260/366260`，VERDICT complete）与
  python 门禁、离线 oracle 全部 exit 0。

  **第三次复验（针对 `b79a028`，同一复核方）追加**：复核方确认 n1 / n3 / n6 / n7 / n5 与诚实门禁、
  全部计数复现，**m8 → exit 1 / 5,757**、**m11 → exit 1 / 92,098**（两条调用方报文都出现，锚点搬家
  确实生效）；但它给出 `compare_operands(left, left, &first.source, &first.source, …)`——**把操作数与
  它被对照的 provenance 一起搬动**（被调函数体一字未动）——仍 **exit 0**、报告逐字不变、23/23 测试绿，
  并掩盖第二侧整体取负（r2mb/r2mb2）。根因：检查所对照的"期望 source"是**调用方转发进来的实参**。
  修法（采纳其建议）：`compare_operands` 改为**只吃两个 `SideReading`**——(i) 两条读数的参数必须不同、
  (ii) 每个操作数对照**它自己**读数的 `source`、(iii) 匹配两份读数自己的 `targets`，**没有可转发的
  source 实参**；r2mb/r2mb2 现在 **exit 1 / 168,413**。上一轮文档里"调用点一侧的改写全部闭合"一句在
  `b79a028` 上**不成立**（复核方指出），已按新结构重述、只保留"函数体内刻意改写"这一残余。
  **P2**：`clippy --all-targets` 不 lint example 的 `#[cfg(test)]` 模块，三处测试调用丢弃 `Result`
  产生 `unused_must_use` 警告——三处都改为绑定返回值，`sweep_boundary_pass` 现在在**任一参数未回答**
  时返回 `Err`，`the_boundary_pass_binds_its_answers_to_its_requests` 断言"回答的参数集合 == 传入列表"。
  **第五次复验（针对 `77bd51e`）与其收口**：复核方确认 w2（重复同一侧）/ w3（伪造整条 `SweepSide`）
  已 exit 1（报文与数字逐字一致）、诚实运行与全部计数未变；但发现 **w5**：把交给比较的**操作列表**
  在单目标块上收窄成只剩恒等元 → **exit 0**、报告逐字不变、23/23 测试绿，而 174,672 个目标对中
  **162,144（93%）** 的"跨参数字符"退化成恒等分量（维数），而维数本来就是 `match_targets` 另行检查的。
  根因：`first_operations`/`second_operations` 是**调用方传入且无绑定**的实参，计数器数的是目标而不是
  (目标 × 操作) 条目（更粗的截断之所以失败，只是因为双目标块的歧义检查，不是绑定：w1 → 6,269、
  w4 → 1,517）。修法（采纳其建议）：① `SweepSide::read` **自己计算**该侧 seed 点的子群小群
  （`child_little_group(embedding, child_reciprocal, point)`），并要求交进来的操作列表的旋转集合
  **恰好**是它——**收窄、截断或重复列表在读任何字符之前失败**；**同旋转集合的替换**（平移清零或平移
  改到格矢上）则通过读前检查、在**读取过程中**被操作成员资格（"operation is not in space group 18
  modulo the parent lattice"）与字符归一化控制（"the aligned little group carries no zero-translation
  identity"）抓住（第六次复验 **x4 20,827，已计入 284,080 条字符条目** / **x9 46,059，计入 0 条**——
  归一化控制在计数器递增前触发；第七次复验更正了这两条的归属）；② 新增 `character_entries` 计数器
  （在 `read` 内按 `targets × operations` 累加），每对的增量与 `(两侧目标数) × aligned.len()` 比较，
  语料总值钉 **583,776**。**残余列表按复核方建议补齐并收紧**：**收窄操作列表已闭合**；剩下的都是
  刻意说谎——改写 `compare_readings` 自身函数体、**伪造引擎答案**（伪造整条 `SweepSide` 已被
  `SweepSide::block()` 抓住，故收紧为"伪造引擎答案"）、或手工伪造读数并补计数。
  **本轮验证**（源码 `2b3a9e65…`）：**21 个变异逐个重跑、逐个还原并复核 sha256：19 个 exit 1**——
  p2a 23,027 / p2b 138,148 / p3 **23,035** / p4 7,461 / p5 11,010 / p6 **43,659** / p7 24,171 / n1 5,757 /
  n2 168,413 / n3 4 / n4 **5** / n6 168,413 / m8 5,757 / m11 **23,041** / r2mb **46,060** / r2mb2 168,413 /
  **w1 31,875 / w4 7,835 / w5 29,843**（w5 的首条报文即新检查："the first side is handed 1
  operation(s) but the child little group at its seed point … has …"），**2 个残余 exit 0**
  （m2/m2b：函数体内刻意改写匹配实参）；诚实门禁并行 **112 s** / 串行 **569 s** 均 exit 0，
  三个 TSV 串并**逐字节相同**且 SHA 未变，`probes=42073 stored=33985 constructed=8088
  unsupported=0 errors=0`、`349344/174672/0`、**`583776` 字符条目**、`8/8/0`、`46048/0`、`92096`
  逐字未变；`--tests` 616/0、doctest 27、`--lib` 20/13、example **23**、严格 clippy exit 0；
  family / ledger / 全局三门禁（VERDICT complete）与四个 python 门禁、离线 oracle 全部 exit 0。
  **数字更正（2026-09-29，本轮重跑发现）**：本条先前的 p3 = 23,034、p6 = 43,658 取自
  **上一版源码 `19c64343…` 的电池**（见下一条），而 `2b3a9e65` 自己的电池
  （`target/logs/finalZ/summary.txt`）给的是 **p3 23,035 / p6 43,659**；本轮重跑逐字复现
  后者。差的这 1 条就是 w5 之后新增的 `character_entries` 计数行
  （"the sweep read … expected 583776"：旧构建根本不打印这一项，所以少一条 violation）。
  同批更正 m11 23,040 → **23,041**、r2mb 46,059 → **46,060**（同样来自 `19c64343` 的那一次）。
  三项都只有这一条差值，其余 violation 行逐行相同（`diff` 实测）。

* **性能轮复核的复核（第六条独立审核线，针对 `c21a010`）：8/9 项确认修好，3 项新缺陷全部接受
  （本提交）**。审核方只读复核（不跑 cargo）：P1-1/P1-2/P1-3/P2-1/P2-2/P2-3/P2-4/P2-6 全部确认
  修好且每个数字都能在它引用的日志里找到（含用 `checks/mutations.py` 对 21 个变异逐条比对三个
  电池日志）；**P2-5 只算部分修好**（`chainF.sh` 已钉库文件哈希，但 coverage 仍在引未钉的
  `finalPerf`），已改引 `finalPerf2`。**新缺陷 N1（P1，已接受）**：本提交新写的"负载不均、
  尾部只剩 2–3 个 worker"**与它自己引的 profile 矛盾**——审核方按"每个时间样本 9 个线程块"
  重新统计：前 52/90 个样本是 **8 个 worker 全忙、主线程阻塞**，后 37/90 个样本**只剩主线程**
  在跑 `run` 的串行代码（`check_invariants`、gate 段：叶帧 `child_cocycle_is_a_coboundary`、
  `little_co_group`、`from_isotropy_subgroup`、`verify_against_grid`），8 个 worker 全在
  `wait_until_cold`；本方原先把"3 个样本窗口里 3 个线程块在跑"误读成"每样本 3 个在跑"。
  收到后立即用**临时相位计时器**实测（`run()` 四个计时点，8 / 1 线程各一次）：8 线程 14.73 s =
  prologue 0.02 + 并行区 8.76 + `check_invariants` 1.52 + `report()` 1.53 + `if gate {}` 4.44，
  1 线程 66.40 s 的后三项逐项相同 ⇒ **≈7.5 s 纯串行尾**（Amdahl 拟合出的"11% 串行份额"其实就是
  它），`records_of`/`source_domains` 只占 0.02 s。文档已按实测改写，并把结论从"负载不均"改成
  **"并行化三段串行尾部"**（下一轮的目标）。**N2（P2，已接受）**：电池分解式少了
  `discover-examples 24 s`（90+38+68+56+37=289≠313，313 本身对），已补。**N3（P2，已接受）**：
  coverage 仍在引 `fastB` 的 40 s 与草稿 `5a4cada8` 的 66.5 s / 14.7 s，已按提交源码上的
  `final-round2` 改为 38 s / 66.29 s / 14.87 s 并改引 `finalPerf2`。**N4（P2×2，已接受）**：
  `final-round2` 头部的 `dirty-files 2` 未说明是哪两个文件（是当时在编辑的两份文档，两个源文件
  哈希与提交一致，已在文中注明）；"python ×5 + oracle"重复计数（日志里是 4 个 `py-*` 单测 +
  oracle），已改。**注**：本轮审核期间主树出现过临时改动（`CENSUS_PHASE_TIMINGS` 计时器），
  那是本方的测量补丁，测量后已还原（`examples/line_domain_census.rs` 仍是 `2b3a9e65…`），
  审核方对此的提醒已核销。

* **性能轮第三段（串行尾部并行化，2026-09-29）：唯一改动文件 `examples/line_domain_census.rs`
  （`fc2c7681…`）**。上一轮量出的三段串行尾里 `report()` 实测只有 **0.008 s**（此前记的 1.53 s
  是计时点错位，已在 §3.3 原地更正），真正剩下的两段：**① gate 段的逐记录表**（`if gate {}` 内
  withdrawn/corrected 两张表：**1,006** 条 `Record`（5,756 是 (记录,标号) 对的数目，复核方按 canary
  数出闭包恰好跑 `records.len() = 1006` 次）× `SubgroupEmbedding::from_isotropy_subgroup` + 逐候选
  参数的 `child_cocycle_is_a_coboundary`/`little_co_group`）→ 改成 `records.par_iter()` 每记录局部
  累积、再**按记录序**合并：两张表是按各自元组键排序的 `BTreeMap`、violation 按记录序拼接，故打印
  与报文逐字节不变；**② `check_blocks` 的逐块点类重算**（80,293 块 × `PointClassCache::classify`）
  → 先并行按 probe/block 序算出 `recomputed_classes`，串行循环只做比较（逻辑与报文一字未动）。
  **实测（A/B 交替跑，同机空闲；A = 仅 ①，B = ①+②）**：无 sweep 8 线程 14.87 → **11.30**（A 三次
  中位）→ **10.51 s**（B 三次中位）；4 线程 22.08 → 18.80（A）→ **18.28 s**（B）；带 sweep 8 线程
  36.8 → **32.44 s**；1 线程 66.29 → 66.49 s（**不变**，无单线程回归）。**输出逐字节不变**：门禁报告
  与钉住的 `finalZAA` 逐行相同（只差 cargo 前导）、三个 TSV SHA 未变（`c7b8606e…`/`07dedd42…`/
  `a14598c1…`）、**8 线程与 1 线程输出逐字节相同**、example 23 项测试 + 严格 clippy 通过；
  **21 个变异**逐个复现 exit 码与 violation 数（`target/logs/finalTailpar/summary.txt`，与
  `finalPerf2` 逐条相同，包括 w5 29,843）。**验收电池**（`target/logs/tailpar/summary.txt`，
  源码 `census.rs fc2c7681…` / `subduction.rs e4a55688…`）**193 s**：构建 0 s（只改 example，增量）
  + 发现 1 s + census-8 **32 s** + 并发档 71 s + 池 56 s + 尾 33 s，**680 passed / 0 failed**、
  family/ledger/global 三门禁 + 4 个 python 单测 + oracle 全 exit 0。**残余（如实）**：并行区本身
  8.75 s vs 理想 7.56 s（6.9× vs 8×，≈14% 调度/内存开销）；`check_invariants` 的非重算部分与 gate
  的串行壳 ≈1.3 s 未并行化；`Mat3R::inverse` / `Lattice::reduce` 仍是剩余算术热点。

* **性能轮第三段的独立复核（第七条审核线，针对 `b428a93`）：无 P0，1×P1 + 6×P2，全部接受
  （本提交）**。复核方用私有 worktree（`b428a93` 与父 `b4638e8`）+ 私有 target 做了真 A/B：
  **改动的等价性成立**——父版 `for record in &records` 循环体与新闭包体做归一化 diff 后**只差
  三处 `continue` → `break 'record`**；八个 `BoundaryGate` 字段各有唯一写入点与唯一合并点；
  canary（每记录注入一条 violation）证明闭包恰好跑 `records.len() = 1,006` 次、合并按 ordinal
  升序（1006 个 part），反转合并顺序的对照会给出降序 ⇒ 探针有检测力；`check_blocks` 的预计算
  用注入计数器实测与串行循环**分类同一批 80,293 块**（两版 `CB CALLS 80293`、`SKIPPED PROBE
  BLOCKS 0`）；8 线程与 1 线程 stdout/stderr/三个 TSV 逐字节相同、与 `finalZAA` 相同；
  所有时间数字复现（14.91→10.42、A 11.02、4 线程 22.21→18.21、带 sweep 37.44→32.36、
  1 线程 66.29→66.53）。
  **P1（接受，证据范围）**：`target/mut-*.py` 的 49 个锚点**没有一个落在这轮改动的行区间**里，
  所以"21 个变异复现"是真的、但**不是这次改动的证据**（它只证明没有回归）。修法：把
  `BoundaryGate` 与其合并提到文件作用域，新增常驻单测
  `the_boundary_gate_merge_keeps_order_and_sums`（逐字段断言：两张表按条目相加——同一键来自两条
  记录必须**求和**而非覆盖、三个计数器相加、violation 按合并顺序拼接，并带"只合并第一个 part
  必须可分辨"的对照），变异实测：把 `legacy` 的合并改成 `insert`（覆盖）→ **该测试失败**
  （`left: 1, right: 2`）。复核方自己做的 A/B 变异（`reverse_classes` 两版都 exit 1 / 21,600
  violations / 同一报告 SHA；`step_by(2)` 两版都 exit 1 / 4 violations / 同一 SHA）作为外部
  对照记录在它的报告里。
  **P2-1（接受）**：`target/gate-par-patch.py` + `target/blocks-par-patch.py` 早先重放出的源码
  **编译不过**（`E0608`：`recomputed` 被 `BlockSource` 遮蔽）——已修正补丁（声明与使用都改用
  `recomputed_classes`），并实测：对父版源码依次打这两个补丁**逐字节重放** `b428a93` 的源码。
  **P2-2（接受并补控制）**：八个合并字段里五个只在 gate 层**打印**（`drop_legacy_map` → exit 0、
  只少 20 行表；删掉 `violations.extend` → exit 0 且报告与诚实运行逐字节相同）——现在由上面的
  单测直接钉住全部八个字段。**P2-3（接受并修）**：gate 段自己产生的 violation 只被计数、从不
  回显（回显循环在 `if gate {` **之前**，canary 实测 exit 1 / 1006 violations / stderr 为空）——
  已把回显移到所有通过程之后，诚实运行输出不变（实测报告与 TSV 逐字节不变）。
  **P2-4（接受）**：文档原先把这个遍历的记录数写成 5,756，实际是 **1,006** 条 `Record`
  （5,756 是 (记录,标号) 对的数目），已改。**P2-5（接受为措辞）**："21 个变异复现"不等于"21 个都被抓住"（m2/m2b 本来就是已披露的
  残余，本提交的措辞已明确）。**P2-6（接受）**：A/B 时间数字此前只在交互式输出里，现已写入
  `target/logs/tailpar2/ab-timings.txt`（含复核方独立复现的那一组）。复核方的限制也一并记录：
  单一语料；除它自己的 canary 外没有让 gate 真正失败的输入；未测 panic 路径（`panic=abort`
  下会中止而不是计数）；时间数字来自单机。
  **本提交的验证**（源码 `examples/line_domain_census.rs` = `47a02447…`、`subduction.rs` =
  `e4a55688…`）：`cargo test --release -p cryspglib --example line_domain_census` **24 passed / 0 failed**
  （+1 为新的合并回归）、新回归的变异实测（`legacy` 合并改成覆盖 → 该测试失败，`left: 1, right: 2`）；
  门禁 `--gate --require-covered --domain-sweep` 8 线程与 1 线程各一次 exit 0，**报告与 `finalZAA`
  逐行相同、8 线程与 1 线程输出逐字节相同、三个 TSV SHA 未变**（诚实运行的 stderr 为空，回显位置的
  改动只影响失败路径）；验收电池（`target/logs/tailpar2/summary.txt`）**217 s**、41 个测试壳
  **681 passed / 0 failed**、三门禁 + 4 个 python 单测 + oracle 全 exit 0；21 个变异在本修订上
  逐个复现（`target/logs/finalTailpar2/summary.txt`，与 `finalPerf2` 逐条相同）。

* **`f2e7d09` 的验证审核（第八条独立审核线）：1×P1（**本轮自己引入的回归**）+ 4×P2，全部接受
  （本提交）**。唯一改动文件仍是 `examples/line_domain_census.rs`（外加两份文档）。
  ① **P1（回归，已修）**：上一轮把新单测 `the_boundary_gate_merge_keeps_order_and_sums` 插在
  card-6 的文档注释与 `#[test]` **之间**，于是 `the_arm_geometry_audit_reproduces_the_frozen_partition`
  丢掉了属性——它变成死代码（`cargo test --tests` 看不见它，lib 侧的 `dead_code` 也不覆盖 example），
  而新测试被**注册两次**：`cargo test --release -p cryspglib --example line_domain_census -- --list`
  实测 **24 条注册 / 23 条不同**，电池总数 681 = 680 − 1 + 1 + 1。已把 card-6 的文档注释与属性
  移回它自己的函数；现在 `--list` = **24 条不同**、`24 passed / 0 failed`（实测 0.14 s），构建该
  example 只剩既有的 `Cargo.toml` 清单警告、无 `duplicated_attribute`。
  ② **P2（已修）**：合并单测只钉住 `legacy` 表的"同键求和"，`corrected` 表**只断言长度**——把
  `corrected` 的合并从 `+=` 改成 `insert`（覆盖）时该测试**仍然通过**。现在夹具在两张表上各给一条
  **共享键**（同一 `corrected` 键来自两条记录），该变异给出 `left: 1, right: 2` 并使测试失败；
  同时补上 `corrected` 的 `len()` 断言与"只合并第一个 part 必须可分辨"的对照。
  ③ **P2（已修）**：回显循环上方的注释写"`if gate {}` 或下面的 recount 块"——full-star recount
  通过程实际在 gate 块**之上**贡献，注释已按实际顺序改写（gate 块与它下面的 flag 块才是回显之后
  追加 violation 的两处）。
  ④ **P2（已修）**：文档里仍有一处把这次遍历的记录数写成 5,756（上一轮 P2-4 的同类残留），已改为
  **1,006** 条 `Record`（复核方 F3 指出原先那句"检索现为 0 命中"本身内嵌了被检索的字面量、
  因而自指；现按语义描述，不再把该字面量写进说明里）。
  ⑤ **P2（已修）**：带 sweep 的 A/B 数字（36.8 → 32.44 s）没有日志来源；现已写入并改引
  `target/logs/tailpar2/ab-sweep.txt`（交替 A/B：**36 745 / 37 380 ms（改前）→ 32 941 / 33 058 ms
  （改后）**，两边三个 TSV 都与钉住值逐字节相同、改后报告与钉住修订逐行相同）。AGENTS.md 与
  coverage §4c 两处已统一引用同一份日志。
  **如实说明（既有行为，未改）**：无门禁 flag 的裸运行会打印三条"Gamma 计数为 0"的 violation
  却 **exit 0**——这三条来自 `check_invariants` 里**无条件**的 Gamma 断言，而计数只在
  `recount || domain_sweep`（即 `--gate`/`--full-star-recount`/`--output-recount`/`--domain-sweep`）
  下收集，是卡 6 起就有的既有行为（`f2e7d09` 的裸运行逐字相同，非本提交引入）。
  **（已被 `53c6a3e` 的 F1 修推翻并取代）**：同一原因也让 `--output <path>`、`--require-covered`
  单独运行时打印这三条；`53c6a3e` 把断言改成只在计数被测量过时生效，并把三个产物 flag 接入判决，
  现在这些组合都是 0 violation / exit 0，而 `--output-recount` 单独运行在 recount 失败时 **exit 1**。
  **本提交的验证**：`cargo test --release -p cryspglib --example line_domain_census` **24 passed /
  0 failed**、`--list` **24 条不同**、严格 clippy exit 0、`corrected` 覆盖变异使该测试失败；
  **验收电池**（`target/logs/tailpar3/summary.txt`，日志头 `revision acfc3f1 dirty-files 0`，
  两个源文件的 sha256 与提交一致）**189 s** = 构建 0 s（增量）+ 发现 1 s + census-8 **32 s**
  +〔census-4 ‖ global-audit〕**65 s** + 池 **57 s**（44 个作业）+ 尾 **34 s**，41 个测试壳
  **681 passed / 0 failed**（`final-round2` 是 680；相对它多出来的那一项是 `f2e7d09` 新增、
  `acfc3f1` 保留的合并单测 `the_boundary_gate_merge_keeps_order_and_sums`——**不是** card-6
  正对照，后者在 `final-round2` 的 680 里就已经算过一次；`f2e7d09` 期间 card-6 丢属性、合并
  测试注册两次，总数同样是 681。此句原先把 681−680 归因于 card-6，是审核轮 F2 指出的错误
  归因，已改正）、
  三个 TSV 4 线程 == 8 线程且 SHA 未变（`c7b8606e…`/`07dedd42…`/`a14598c1…`）、全局审计
  `VERDICT complete scope=global … full_decomposition=complete`、doctest/clippy/4 个 python 单测 +
  oracle 全部 exit 0；**21 个变异**在本修订上逐个复现（`target/logs/finalTailpar3/summary.txt`，
  与 `finalTailpar2/summary.txt` **逐行相同**，唯一差异是修订 sha256 行：19 个 exit 1 + m2/m2b
  两个已披露残余 exit 0）。

* **`acfc3f1` 验证审核的处置 + 第 3 轮性能（2026-09-29，`53c6a3e`）**：独立审核线（私有
  worktree `target/review-adv/wt`@`13aa832` + 私有 target，报告 `target/review-adv/REPORT.md`）
  复核了上一提交的全部结论：**三个主结论都成立**（`#[test]` 回归已修：24 条 `#[test]` →
  24 条**不同**注册 → 24 passed，而 `f2e7d09` 实测 24 注册 / 23 不同 + `duplicated attribute`
  + `never used` 两条警告；恢复的 card-6 正对照**有牙**——三种数据变异（删一条重算边界、删一条
  关系、轨道–稳定化子臂数 −1）各自使它失败，只关掉其中一条比较由另外 3 个测试抓住；
  `corrected` 的合并已被钉住（`+=`→`insert` 给出 `left: 1, right: 2`），八个字段全部有断言；
  电池逐项可复算：189 s、41 个壳 = 23 `--tests` + 18 example、681/0、三个 TSV 4==8 且 SHA 未变、
  报告与 `finalZAA` 逐行相同、`dirty-files 0` 与两个源文件 sha256 都和提交一致；21 个变异与
  `finalTailpar2` 逐行相同（唯一差异是修订行），审核方自己重跑了 n3/m11/w4 三个锚点得到同样的
  exit 码、计数与首条报文；`ab-sweep.txt` 的四个数与六个 TSV 全部对得上，审核方**自己的**交替
  A/B 也复现了钉住 TSV；裸运行披露属实且是既有行为）。发现并已处理：
  **① F1（P1，继承缺陷 + 披露不完整）**：`--output-recount <path>` **单独**运行会跑 recount
  通过程、打印全部 violation 却 **exit 0**（审核方用电池自己的 `mut-p5` 实测：11 010 条、exit 0、
  没有 `gate:` 行；而 `--full-star-recount`/`--gate` 都 exit 1），与源码里那句"与
  `--full-star-recount` 同样的失败语义"矛盾——正是本系列禁止的"不失败的失败路径"，而披露只写了
  裸运行。**已修**：三个产物 flag 通过新的 `verdict_requested` 进入判决；Gamma 计数断言只在
  "测量它们的那个通过程跑过"（`recount_ran || sweep_ran`）时才生效——原来它们对零计数照样断言，
  那三条"裸运行 violation"就是这么来的。修后实测：`--output-recount X` 单独在 `mut-p5` 下
  **exit 1（11 010 条）**，诚实语料下 exit 0；裸运行、`--output X`、`--output-blocks X`、
  `--require-covered` 全部 **0 violation / exit 0**（原来打印三条）；门禁报告从 `sources=` 到结尾
  与钉住版逐行相同、三个 TSV SHA 未变。**两个常驻回归**，都实测有牙：把产物 flag 从谓词里去掉 →
  `the_verdict_covers_every_requested_pass` 失败（`--output/--output-blocks/--output-recount must
  reach the verdict`）；把守卫去掉 → `the_gamma_assertions_run_only_when_their_pass_ran` 失败。
  **② F2（P1，`13aa832` 新引入的错误归因）**：两份文档把"681 − 680 = 被恢复的 card-6 正对照"
  写成因果——**实测不成立**：`final-round2` 就已经有 card-6（23 条 `#[test]`、合并测试还没有）
  ⇒ 680；`f2e7d09` 是 24 注册 / 23 不同（card-6 死掉、合并测试注册两次）⇒ **也已经是 681**；
  相对 680 多出来的那一项是 `the_boundary_gate_merge_keeps_order_and_sums`，card-6 对总数没有贡献。
  两份文档已按此改写（`acfc3f1` 的提交信息里 `681 = 680 − 1 + 1 + 1` 本来是对的）。
  **③ F3（P2）**："`grep` 现为 0 命中"那句本身含被检索的字面量（自指）——已改为按语义描述，
  不再内嵌该字面量。**④ F4（P2）**：§3.3 的"并行区 30.36 s、串行尾 ≈5.95 s"来自临时计时补丁的
  交互读数、**没有落盘**（同族的 A/B 数有日志），已在原处标明"未留日志"，不再当钉值。
  **⑤ F5（P2）**：合并测试文档注释写"八个字段里五个只在 gate 层打印"——按 gate 块实测是**三个**
  （`legacy`、`boundary_probes`、`boundary_errors`），其余五个正是有 pin/violation 的那些；注释已改。
  审核方另记：`--require-covered` 单独运行也会打印那三条 Gamma 计数 violation（看起来像覆盖失败，
  其实是同一个零计数问题，`f2e7d09` 相同），**已随 F1 的修一起消失**。
  **本轮的性能改动（第二个改动文件 `examples/line_transport_ledger.rs`）**：`--batch` 的 5 756 行
  原来单核跑 **24.5 s**（用户态 24.5 s）；逐行工作彼此独立，改到 rayon 上、累加仍是**按行序的串行
  循环**，所以打印的计数、前五条见证与其顺序**逐字节不变**（与电池日志 `ledger-batch.txt` 比较；
  `--witnesses --gate` 同样逐字节相同）⇒ 单跑 **3.43 s（7.1×）**，example 测试 3 项通过。
  **电池调度第三版（`target/chainFast2.sh`，零源码改动、与旧档同一批证据）**：最终只保留两条调度
  改动——池按"长作业先发"（family 8 线程 → 库壳 4 个测试线程 → 其余 → ledger），以及 5 个 python
  门禁（含 32 s 单核 oracle）与 clippy/doctest **并行**跑。**被实测否决的两条**：① 测试壳构建与
  8 线程普查重叠（普查是二进制、不占 cargo 的 target 锁，看起来免费）：**冷构建档实测更慢**——
  fat LTO 的 117 s 构建把普查从 33 s 拖到 **153 s**，整档 375 s（`target/logs/cold1`），而顺序版
  同条件 329 s（`cold-old`），所以构建改回串行；② 把 python 门禁搬进池内：池 57 → 88 s，尾
  34 → 7 s，两档合计没有收益（背后是 family 的 8 个 rayon 线程与 oracle 争核时的自旋），因此
  python 留在尾段但与 clippy/doctest 并行（尾由 oracle 的 32 s 决定）。
  **最终实测（全部 `53c6a3e`，源文件 sha256 与提交一致；`dirty-files 2` 是当时正在编辑的两份文档）**：
  增量档 `target/logs/tailpar7` **190 s** = 构建/发现 1 s + census-8 33 s +〔census-4 ‖ global-audit〕
  66/67 s + 池 **57 s** + 尾 **32 s**；冷构建档 `target/logs/cold2` **316 s**（旧脚本同条件
  `cold-old` 329 s）；两个档都是 `683 passed / 0 failed`、三个 TSV 4==8 且 SHA 未变、
  三门禁/doctest/clippy/oracle 全 exit 0。**如实结论（与预期相反）**：电池总时长基本没变
  （189 → 190 s 增量档），因为它已经**吃满 CPU**：phase 0–2 的 99 s 两段都接近满载
  （census-8 33 s；`census-4 ‖ audit-4` 66 s ≈ 8 核满载），池 57 s 由 family 扫描（单跑 39.9 s /
  **313 core·s**，8 线程效率 7.85×）与各测试壳（部分壳内部也用 rayon）的 core·s 决定，尾 32 s
  由单核 oracle（32 s）决定；family 在池里 56–88 s 的波动来自 8 核上多组线程池的自旋/调度，
  而**单独跑 + 并发 oracle 实测只有 44.6 s**（连续两次单跑 39.81 / 40.43 s，无热降频）。
  也就是说：再压调度只能挪几秒，真正能减少的只有**总工作量**（例如把 4 线程 determinism 普查
  降为周期性检查、或缩小 family 采样集、或把 oracle 脚本改成多进程），那属于证据策略的取舍，
  需明确决策后再动。本轮真正的收益是：ledger `--batch` 单作业 24.5 → **3.43 s**（7.1×，逐行
  rayon、累加仍按行序，输出与旧日志逐字节相同），冷构建档 329 → **316 s**，以及把"哪一段还
  有油水"从猜测变成了逐项实测。**如实说明（本轮未补的控制）**：`--batch` 在诚实语料上的输出只有
  四行零计数（`hard_failures=0 … failed=0`），所以"逐字节相同"这条对**行级**变异（例如把每行都
  换成同一行的分析）**没有检测力**——改动前的串行版同样如此，这是既有证据缺口；本次改动真正被
  钉住的是打印的 `rows=5756`（截断行数会改它）、退出码、`--witnesses --gate` 以及 ledger 自己的
  3 项单测。下一轮若要收紧，最省的办法是让并行 map 顺带返回行号并在串行累加里断言行号等于行序
  （能抓顺序/完整性变异），或统计不同波矢数并钉值（能抓"所有行都算成同一行"）。

* **`53c6a3e`（+ `a5a68d9`、`25243a0`）的验证审核（第九条独立审核线）：无 P0，1×P1 + 3×P2，
  全部接受（本提交 `7f8b016` + 文档）**。审核方（私有 worktree `target/review-vera/wt`@`25243a0`
  + 私有 target，报告 `target/review-vera/REPORT.md`）复核：**F1 修复端到端成立**——它用电池自己的
  `mut-p5` 在改前源码（`53c6a3e^`）上复现了缺陷原文（`--output-recount X` 单独：**11 010 条
  violation、exit 0、无 `gate:` 行**），改后同一命令 **exit 1**，而裸运行/`--output X`/
  `--output-blocks X` 都是 0 violation / exit 0；**两个新单测都有牙**（去掉谓词里的产物 flag →
  `the_verdict_covers_every_requested_pass` FAILED；删掉守卫 → `the_gamma_assertions_run_only_when_
  their_pass_ran` FAILED）；**钉值未动**（门禁报告从 `sources=` 到结尾与 `finalZAA` 逐行相同、
  88 行；三个 TSV 8 线程与 4 线程都等于钉住 SHA；4 线程报告 == 8 线程报告）；**ledger 的并行**
  与 `tailpar3`/`tailpar7` 两个日志逐字节相同、累加循环逐语句未改（它做了与上一轮同样的语句级
  diff）；四个电池日志（190 / 316 / 329 / 375 s、683/0）逐项可复算、盘上 TSV == 钉值、41 个壳 =
  23 + 18；681 → 683 是 F1 的两个新测试、680 → 681 是 `the_boundary_gate_merge_keeps_order_and_sums`
  （`f2e7d09` 的双属性机制在源码里确认）；`5,756 条记录` 字面量确已消失；sweep 的两个数已标注
  "未落盘"；26 条注册 / 26 条不同。发现并处理：
  **① F1（P1）**：新守卫 `if evidence.recount_ran || evidence.sweep_ran { check_gamma(…) }` 的
  **调用点没有常驻控制**——审核方实测：把构造处的 `recount_ran: recount` 与 `sweep_ran: domain_sweep`
  一起改成 `false`，验收命令 **exit 0 / 0 violation**、整套 example 测试 **26 passed / 0 failed**，
  于是新的 Gamma 断言**和**既有的 recount 计数钉值都被静默关掉（改前 Gamma 断言是无条件的，藏不住）。
  **已修**：`check_invariants` 现在接收两个"请求"标志，并在"请求了却没跑"时记 violation
  （`the full-star recount pass was requested but the evidence says it did not run` / sweep 同理）
  ⇒ 同一变异现在在 `--gate --require-covered` 下 **exit 1（1 violation）**，诚实语料仍 exit 0 /
  0 violation；检查器逻辑另有常驻回归 `the_evidence_must_carry_the_pass_that_was_requested`
  （含"请求+证据齐全必须干净"与**非空转**断言：单条记录的计数不等于语料钉值，所以被守卫的断言
  在该夹具上必须仍然开火）。**如实说明**：该调用点变异仍然只有**门禁**抓得到（电池每次都会跑），
  example 单测抓不到（它们自带标志）。**② F2（P2）**：F5 只改了一半——`examples/line_domain_census.rs`
  第 494 行（`BoundaryGate` 的文档注释）仍写"five of the eight fields"，已改成三个并注明两轮审核。
  **③ F3（P2）**：coverage §4c 把被否决的 `tailpar6` 变体（python 进池：池 88 s / 尾 7 s / 193 s）
  写成"当前基线"，与同一提交里的 AGENTS.md 和 `target/chainFast2.sh` 矛盾——已改为 `tailpar7`
  （池 57 s / 尾 32 s / 190 s）并附冷档与两档对比。**④ F4（P2）**：ledger 的 A/B 数没有日志
  （而同一提交刚给 sweep 的两个数加了"未落盘"标注），且 6.9× 墙钟是拿 **~14% 额外 CPU** 换的
  （user 23.8 → 27.1 s），在 CPU 饱和的电池里这一点必须披露。**已补**：
  `target/logs/ledger-ab.txt`（交替 A/B 各三次：pre **23.64/23.67/23.97 s**、post
  **3.40/3.52/3.41 s**，pre == post 输出逐字节相同、post == `tailpar3/ledger-batch.txt`，
  两个二进制都有 sha256），两份文档据此改写并写明 CPU 代价。审核方另记一条**归因口径**：
  那份标着 681 的 `tailpar2` 日志头行是 `revision b428a93 dirty-files 1`，但钉的 `census.rs`
  哈希等于 `f2e7d09` 的提交内容——"@`f2e7d09`"这个标注由**哈希**支持、不由那行 revision 支持
  （现按此措辞；先前的"`tailpar2` 是唯一写着 681 的日志"是错的，`tailpar3` 也写 681，见下一轮
  审核 N4）。
  **本提交的验证**（源码 `census.rs da24aefc…`、`ledger.rs a04f26fd…`）：example 测试 **27 项**
  （26 + 新的耦合回归）、`--list` 27 条不同、严格 clippy exit 0；`--gate --require-covered
  --domain-sweep` 的电池（`target/logs/tailpar9`，源改动后需重建 example 上下文）**220 s**
  = 构建 13 s + 发现 17 s + census-8 33 s +〔census-4 ‖ audit-4〕68 s + 池 57 s + 尾 32 s，
  **684 passed / 0 failed**、三个 TSV 4==8 且 SHA 未变；完全增量档仍是 **190 s**（`tailpar7`）；
  **21 个变异**在本修订上逐个复现（`target/logs/finalTailpar5/summary.txt`，与 `finalTailpar4`
  逐行相同，唯一差异是修订哈希行：19 个 exit 1 + m2/m2b 两个已披露残余 exit 0）。

* **`7f8b016`（+ `86dee10`）的验证审核（第十条独立审核线）：无 P0，1×P1 + 4×P2，全部接受
  （本提交 `bdb43e3` + 文档）**。审核方（私有 worktree `target/review-halley/wt`@`86dee10`，
  报告 `target/review-halley/REPORT.md`）复算：耦合修复对**它所点名的那次变异**成立（A5：
  `--gate --require-covered --domain-sweep` exit 1 / 2 条报文；诚实路径 exit 0 / 0 violation、
  报告与 `finalZAA` 88 行逐行相同、三个 TSV 8 与 4 线程都等于钉值）；新测试有牙；第 494 行确为
  三个字段；coverage 的 `tailpar7` 数字与日志相符；`ledger-ab.txt` 独立复现（审核方自己的 A/B：
  pre 23.65/23.66 s、post 3.42/3.66 s、user 27.2，且证明 pre 二进制**零** rayon 符号、post 39 个）；
  `finalTailpar5` 与 `finalTailpar4` 只差修订行；`tailpar8/9` 复算 220 s / 684/0、盘上 TSV == 钉值；
  clippy exit 0（且用注入的 `clone_on_copy` 证明它真的 lint 该 example）。发现并处理：
  **① N1（P1）**：新控制**自己的输入**没有绑定——两个"请求"标志是 `check_invariants` 的**新增参数**，
  在调用点写 `false` 对验收命令和 27 项测试**都不可见**，与清掉证据标志叠加就把被审的缺陷原样恢复
  （exit 0 / 0 violation）；把两个参数**对调**同样不可见。**已修**：请求标志移进 `CensusEvidence`
  （与"是否跑过"的标志放在一起），`run()` 再把两件事交叉核对两次——证据里的请求标志 vs 决定通过程的
  局部变量、局部变量 vs **第二次解析的命令行**；另外"要求了产物却一行都没写"（`--output-recount`
  只写表头）也是 violation。实测（`target/n1-teeth.sh`，每次变异一次构建）：诚实 exit 0 / 0；
  `recount_ran := false` → exit 1（耦合报文）；证据里 `recount_requested := false` → exit 1
  （当时的报文 "…is true where the passes are decided but false in the evidence"；本轮 P0 修复后改为 "…is true on the command line but false in the evidence"，见下面 `orion` 条目）；`let domain_sweep = false`
  （同时给 `--domain-sweep`）→ exit 1（"…is false … but true on the command line"）；
  `let recount = false` 且给 `--output-recount` → exit 1（"wrote no row"）。
  **② N2（P2）**：请求标志就是决定通过程的局部变量，清掉一个会**同时**跳过通过程与检查
  （`--domain-sweep` 被静默忽略、`--output-recount` 只写表头，两者都 exit 0）——由上面的命令行
  复核与产物约束覆盖。**③ N3（P2）**：新测试的非空转断言 `!live.is_empty()` 会被**无守卫**的
  violation 满足，所以把全部守卫关掉它照样通过；**已改**为逐条点名两个被守卫的报文
  （`Gamma enumeration reports` / `full-star recount probed`），并要求"没请求时这两条**不得**出现"；
  实测把所有守卫关掉 → 该测试**失败**（此前通过）。**④ N4（P2）**：AGENTS.md 里"`tailpar2` 是唯一
  写着 681 的日志"是错的（`tailpar3` 也写 681），已按"那份 `@f2e7d09` 的归因由哈希支持、不由
  revision 行支持"改写。**⑤ N5（P2）**：coverage §4c 的"当前基线"仍写 `53c6a3e`/`tailpar7`，与同一
  提交的 AGENTS.md 和实际脚本矛盾；已改成 `bdb43e3`/`tailpar10`（206 s、684/0），旧档降为历史基线，
  并把"三个变体…四个数"改成四个变体。
  **本提交的验证**（源码 `census.rs 4bb2a1f4…`、`ledger.rs a04f26fd…`）：example 测试 **27 项**
  （`--list` 27 条不同）、严格 clippy exit 0；电池 `target/logs/tailpar10`（日志头 `revision bdb43e3
  dirty-files 0`）**206 s**、**684 passed / 0 failed**、三个 TSV 4==8 且 SHA 未变、三门禁/doctest/
  clippy/oracle 全 exit 0；**21 个变异**逐个复现（`target/logs/finalTailpar6/summary.txt`，与
  `finalTailpar5` 逐行相同、只差修订行）。

* **`bdb43e3`（+ `2852437`）的验证审核（第十一条独立审核线）：无 P0，1×P1 + 4×P2，全部接受
  （本提交 `311d06d` + 文档）**。审核方（私有 worktree `target/review-arden/wt`@`2852437`，
  报告 `target/review-arden/REPORT.md`）复算：钉值全在（报告与 `finalZAA` 从 `sources=` 起 88 行
  逐行相同、三个 TSV 8 与 4 线程都等于 SHA、十个诚实 flag 组合 0 violation、27 条不同测试、
  严格 clippy 真的 lint 该 example）；N1 的四个变异各自被点名报文抓住；**N3 真的修好了**
  （G0 变异与"把 `check_invariants` 掏空"都使新测试失败）；N4/N5 确已更正。发现并处理：
  **① V1（P1，N2 的答案不完整）**：`let recount = false;`（即被审 N2 的 R1 见证）在**验收命令**
  （`--gate --require-covered --domain-sweep --output*`）下**仍然 exit 0 / 0 violation / `gate: ok`**，
  三个产物与钉住值逐字节相同——因为 `probe_record` 在 `recount || domain_sweep` 下都建分区、填
  recount 行，所以"写了 0 行"这条约束永远不响，而 recount 钉值块与 `1/9,1/8` 见证通过程被静默关掉
  （审核方的决定性控制：该变异 **叠加**一个故意写错的 recount 钉值仍 exit 0，而单独写错钉值 exit 1）。
  本方上一轮的 teeth 脚本用的是**没有** `--domain-sweep` 的命令，所以矩阵里显示 exit 1——这是本轮
  的教训：**控制的实验命令必须与验收命令逐字相同**。**② V2（P2）**："第二次解析"读的是**同一个**
  `arguments` 向量：在构造处加一个 `.filter(|a| a != "--domain-sweep")` 会同时清掉局部变量与它的重读
  （验收命令 exit 0、`--domain-sweep` 被静默忽略）。**③ V3（P2）**：派生的请求局部变量只与它自己的
  副本比较；`let recount = gate;` 让 `--full-star-recount` 变成静默 no-op。**④ V4（P2）**：新的交叉
  核对表没有正向控制（没有任何测试调用 `run()`），把四条缩成一条对验收命令、电池与 27 项测试**全
  不可见**，叠加 V2 的变异即可恢复 N2 缺陷。**已修（`311d06d`）**：交叉核对改为读
  `std::env::args()`（**第二次真正的进程参数读取**），核对表是**定长数组**（删条目直接编译失败
  E0308），并把**派生的** recount 请求也放进表里。实测（`target/vfix-teeth.sh`，命令与验收命令
  逐字相同）：诚实 exit 0 / 0；`let recount = false` → exit 1（点名"the recount request (…) is
  false where the passes are decided but true on the command line"）；`let recount = gate` +
  `--full-star-recount` → exit 1；`arguments` 里过滤掉 `--domain-sweep` → exit 1（`std::env::args`
  仍看得见）；删表条目 → **编译失败**。**⑤ V5（P2）**：coverage 的表行把 `chainFast2.sh` 写成了
  所有档的脚本，而前四档其实是 `chainFast.sh` 跑的——行首已分别标注脚本，AGENTS.md 同名条目
  一并对齐。
  **本提交的验证**（源码 `census.rs 756b2d4e…`、`ledger.rs a04f26fd…`）：example 测试 **27 项**、
  严格 clippy exit 0；电池 `target/logs/tailpar11`（日志头 `revision 311d06d dirty-files 1`）
  **226 s**、**684 passed / 0 failed**、三个 TSV 4==8 且 SHA 未变、三门禁/doctest/clippy/oracle
  全 exit 0；**21 个变异**逐个复现（`target/logs/finalTailpar7/summary.txt`，与 `finalTailpar6`
  逐行相同、只差修订行）。

* **`311d06d`（+ `debe373`）的验证审核（第十二条独立审核线）：无 P0，1×P1 + 5×P2，全部接受
  （本提交 `786e026` + 文档）**。审核方（私有 worktree `target/review-vega/wt`@`debe373` +
  基线 worktree @`bdb43e3`，报告 `target/review-vega/REPORT.md`）**逐字使用验收命令**做了
  A–F 六批变异，复算并确认：V1/V2/V4 的答案**真的闭合**（在 `bdb43e3` 上它自己复现了 V1、V2
  的缺陷，在本修订上都 exit 1）、V5 真的改了、钉值与诚实路径未动（报告与 `finalZAA` 从
  `sources=` 起 88/88 行、三个 TSV 8 与 4 线程都在钉住 SHA、27 条不同测试 27/0、严格 clippy
  exit 0、**十一个**诚实 flag 组合全部 0 violation）。发现并处理：
  **① N1（P1，本轮自己引入的回归）**：`311d06d` 在重写交叉核对段时**整段替换**，把
  `bdb43e3` 加的**证据侧**核对循环删掉了，于是证据里的请求标志又不被任何东西绑定：
  `recount_requested := false`（一行）在验收命令下 exit 0 / 0 violation / `gate: ok`、产物仍是
  钉住值；审核方的两行编辑（`recount_ran: false` + `recount_requested: false`）让**整个 recount
  断言块**（11,009 / 27,507 / 28 / 1,692 等钉值、added-kind 拆分、行/文件守恒）不可达，而
  `run` 里每个比较仍然诚实——决定性控制：**故意写错的 recount 钉值**（`11_009`→`11_010`，
  单独就 exit 1）与它叠加后 exit 0。**已修**：证据侧循环**恢复**，上述两种编辑现在都 exit 1
  （当时的报文 `--full-star-recount (request) is true where the passes are decided but false in the evidence`；`orion` 轮已把两侧都改成读命令行，报文随之改为 `… is true on the command line but false in the evidence`）。
  **② N3（P2）**：card-4 的 `1/9`,`1/8` 见证通过程挂在它自己的 `if recount` 后面，
  把守卫剪成 `if false` 曾完全不可见；**已修**：`probe_record` 现在报告"该通过程为多少条记录跑过"，
  门禁把它与记录数比对 ⇒ 剪掉守卫得到 `the recount witness pass ran for 0 of 1006 record(s)` 并 exit 1。
  **③ N4（P2）**：命令行复核只覆盖四个布尔 flag，`--output`/`--output-blocks`/`--output-recount`
  仍从被解析的向量读，过滤掉 `--output-recount` 会在 exit 0 下**静默不写产物**；**已修**：
  三个产物 flag 也进核对表（表变 8 项），同一过滤现在 exit 1。**④ N2（P2）**：V4 只绑定了表的
  **元数**、没绑定**内容**（把派生行改成自比较再叠加 `let recount = false` 仍 exit 0）——如实记录为
  **残余**：任何"把检查行本身改成自比较/删掉"的编辑都超出常驻控制的范围（这是本系列每一轮都在
  同一族里打转的根因），能挡的是**单点、看起来无害**的那类编辑；本轮把这类编辑的覆盖面又推进了
  三格（证据副本、见证守卫、产物 flag 存在性）。**⑤ N5/N6（P2）**：coverage 的"当前基线"与
  AGENTS.md 不一致（已改为指向 AGENTS.md 的同一行）；`tailpar11` 的分解漏了 `discover-examples`
  的 16 s（14+16+35+72+57+32 = 226 ✓，已补）。
  **本提交的验证**（源码 `census.rs d3e04720…`）：example 测试 **27 项**、严格 clippy exit 0；
  验收命令（逐字）诚实 exit 0 / 0 violation；四个变异（N1a、N1b、N3、N4）各自 exit 1 且报文点名
  （`target/nfix-teeth.sh`、日志 `target/logs/nx-*`）；电池 `target/logs/tailpar12`
  （`revision 786e026 dirty-files 2`）**219 s**、**684 passed / 0 failed**、三个 TSV 4==8 且
  SHA 未变、三门禁/doctest/clippy/oracle 全 exit 0；**21 个变异**逐个复现
  （`target/logs/finalTailpar8/summary.txt`，与 `finalTailpar7` 逐行相同、只差修订行）。

* **`786e026` 的验证审核（第十三条独立审核线，reviewer `lyra`，`target/review-lyra/REPORT.md`）：
  P0 ×1 + P1 ×1 + P2 ×5，全部接受（本提交）**。审核方逐字用验收命令、私有 worktree 与私有
  target 复算：诚实路径未动（报告与 `finalZAA` 从 `sources=` 起 88/88 行、三个 TSV 8 与 4 线程
  都在钉住 SHA、27 项测试 27/0、严格 clippy exit 0）；**P0**：`786e026` 新加的**证据侧核对循环
  是裸数组字面量**（旁邻的 `flag_checks` 有 `[(&str,bool,bool); 8]`），删掉一行照旧编译 ⇒
  该行 + 清两个证据字段（+ 故意写错的钉值 `11_009`→`11_010`）后**验收命令 exit 0 / 0 violation /
  `gate: ok` / stdout 与诚实运行逐字节相同**，整个 recount 断言块不可达——N1 缺陷原样复活；
  扫掠侧两到四个编辑同理。**P1**：N3 的计数器**数的是守卫不是通过程**（`witness_records = 1`
  写在调用之前），把它提到被剪掉的守卫之外、或把调用换成 `(Vec::new(), Vec::new())`、
  `+= 1`、把见证清单的 `1/8` 挪到 `1/9`，四种都 exit 0 且 27/27 测试全绿。**P2**：
  `--output=路径` 这种拼写解析器与核对两侧都不认 ⇒ **三个产物被静默丢弃且 exit 0**；
  N2 残余**描述不全**（`let argv = arguments.clone();` 一行、不动任何行，8 行全部空转化）；
  文档的 `tailpar12` 分解写成 16 s 而日志是 17 s（同一个 N6 类错误）；coverage 文档一条新报文
  都没引；`target/logs/nx-*` **没有 exit code**。
  **修复（本提交，唯一源文件仍是 `examples/line_domain_census.rs`）**：① 证据侧循环改为
  `let evidence_checks: [(&str, bool, bool); 2]`（删行 = `E0308`）；② 把命令行核对的两侧都抽成
  可测的纯函数——`RequestedPasses`（struct + `rows() -> [(&str,bool); 8]`）与
  `spelled_flags()`，配 4 个新回归，**逐行钉住"哪个 flag 对应哪个 local"**；③ 第二次 argv 读取
  搬进 `on_command_line`（`run` 里不再有可被一行改指向的局部量），并新增 `spells_flag`（裸写法与
  `--flag=value` 都认，`--output-blocks=` 不误配 `--output=`）；④ 见证计数器改为**通过程的返回值**
  （`witness_verified = witness_answered.len()`），门禁按闭式 `PINNED_WITNESS_RECORDS ×
  PINNED_WITNESS_PARAMETERS = 4` 断言总数与**钉住记录**上的小计，且通过程**自检自己的请求**必须含
  两个钉住参数；⑤ `artifact_path` 认两种拼写，`reject_unknown_arguments` 让未知参数**报错**
  （exit 3）而不是被忽略；⑥ 报文引用它所比较的常量（`RECOUNT_PROBES_PIN` 等）。
  **本提交的验证**（源码 `census.rs afd4fdd4…`；`target/logs/teeth3/summary.txt` 逐条带 exit code，
  这正是上一轮缺的）：**22 个变异 + 2 个正对照**——`n1a/n1b/n1c/n1d` exit 1 且报文点名；
  **`n1h`/`n1e` 现在 BUILD-EXIT=101 `E0308`**（P0 闭合）；`n3cut` exit 1（ran for 0 of 1006）、
  `n3lie`/`n3call`/`n3sumlie` exit 1（`decomposed 0 witness parameter(s), expected 4`）、
  `n3list` exit 1（`does not contain the pinned parameter 1/8`）；单 token 过滤器 `n4a/b/c`
  exit 3（把它的值留成了位置参数，被严格参数检查抓住），**把 flag 与值一起滤掉的
  `n4a2/n4b2/n4c2` exit 1 且各自点名**；`n4d/n4e`（把 `--output` 行接到 `output_blocks`）
  验收命令看不见（该命令行八个 flag 都在），**example 测试失败 1 项**——这是新回归的牙齿；
  `z1` exit 1（报文 `expected 11010`，引用常量）；`z5` exit 1（2 violation）；
  **`eqform`（`--output=…` 三种拼写）exit 0 且三个 TSV 仍是钉住 SHA**；`typo` exit 3
  （`unrecognized argument`）。example 测试 **31 项**、严格 clippy exit 0；电池
  `target/logs/fix3battery/summary.txt`（`revision 7fee570 dirty-files 3`）**282 s** =
  构建 15 + 发现 0 + example 发现 19 + census-8 **40** +〔census-4 ‖ audit-4〕**101** + 池 **73**
  + 尾 **34**，**688 passed / 0 failed**（684 + 4 项新回归）、三个 TSV 4==8 且 SHA 未变、
  三门禁/doctest/clippy/oracle 全 exit 0——**该档墙钟偏大是机器负载所致**（紧接 22 个变异的
  电池跑完，start load 3.6），逐项数字不与 219 s 基线同口径比较；该轮的**逐腿墙钟**已落盘
  （`legs.txt`：oracle **34 s**、doctest 7 s、clippy 1 s、python 各 ≤2 s）⇒ "尾段由**单核 oracle**
  决定"这一条现在有日志，而不是假设。

* **`67a95fe..c7354e3` 的外部定向复核（第十四条审核线）：无 P0/P1，2×P2，全部接受（本提交）**。
  复核方独立比较了 `Rat` 新旧实现（**18 万组输入**，数值与错误返回全部一致）、矩阵逆的余子式
  符号/转置/运算顺序（19,683 个矩阵回归通过）、oracle 串并 stdout 逐字节相同，并确认三处证据绑定
  缺口已修；本轮是**定向**复核，未重跑全部 689 项测试。两条 P2：
  **① P2-1 `--sequential` 不再真正单线程**：`b428a93` 新增的两处 `par_iter`（gate 段逐记录遍历、
  `check_blocks` 的逐块重算）**没有分支到开关**，复核方用 `RAYON_NUM_THREADS=4 … --sequential
  --gate` 实测到 4 个 worker 参与 ⇒ 单线程对照的口径被破坏（数值不受影响）。**已修**：两处都改成
  "局部闭包 + `if sequential { iter() } else { par_iter() }`"（与既有的主探针遍历同一写法），
  `check_invariants`/`check_blocks` 增加 `sequential` 参数并由 `run` 传入，单测走单线程分支。
  **实测**（`target/logs/seq-threads/summary.txt`，采样 `/proc/<pid>/task`）：
  `RAYON_NUM_THREADS=4 --sequential --gate --require-covered` → **max=1 / mean 1.00 线程**
  （修复前复核方实测 4 个 worker），同一命令去掉 `--sequential` → max=5 / mean 4.98（证明这个
  测量看得见并行）；两条命令的 stdout **逐字节相同**（`391fe4f2…`）；完整单线程 sweep
  （`--sequential --gate --require-covered --domain-sweep`）同样 max=1，三个 TSV 与 8 线程版
  **逐字节相同**、SHA 仍是钉住值。
  **② P2-2 路径缺失未封住**：`--output` 取任意非空后继，所以 `--output --bogus` **创建名为
  `--bogus` 的文件、打印 `gate: ok`、exit 0**（`--output --gate` 同理）。**已修**：新增
  `is_path_like`——"看起来像选项"的 token（以 `-` 开头且长度 > 1）按**缺少路径**报错（exit 3），
  同时保留两个显式写法（`--output ./--name`、`--output=--name`，USAGE 已写明）；单测扩到
  4 个负例（`--bogus`/`--gate`/`-x`/`--`）+ 3 个正例（`./--bogus`、`=--bogus`、`-`）。
  复核确认的其余各点（诚实路径、31+3 项测试、完整 sweep 门禁、三个 TSV SHA、三处绑定缺口）
  与本轮记录一致；**复核期间主检出保持干净**。

* **`f909a36`/`a9a5bb5`/`9fd3662`/`c7354e3` 的验证审核（reviewer `orion`，`target/review-orion/REPORT.md`）：
  P0 ×1 + P1 ×1 + P2 ×7，全部接受并修复（本提交）**。复核方在私有 worktree（gold `census.rs afd4fdd4…`、
  `subduction.rs aaf03ce4…`，每次变异后还原复核）上独立复算：诚实路径未动、两个"删行"变异确实
  `E0308`、四个命名 N3 逃逸确实闭合、Mat3R 的 **7 个**单点变异（本方 3 个 + 复核方 4 个）都让新回归
  失败、电池日志的分解逐项复核（278 s = 86+0+25+30+59+51+27、689/0；282 s、688/0；`tailpar9` 与
  `tailpar8` 只差修订行）。**P0（证据耦合的输入未绑定）**：在八行表与证据循环之间插入
  `let recount = false;`，再把两个证据字段清掉（数组一字未动）→ **exit 0 / 0 violation /
  `gate: ok` / stdout 与诚实运行逐字节相同**；再叠加故意写错的钉值（`RECOUNT_PROBES_PIN`
  `11_009`→`11_010`，单独就 exit 1）**仍然 exit 0** ⇒ lyra 的 C1h/C1i 状态复活。**已修**：
  耦合行与见证覆盖检查改成读**命令行拼写出来的请求**（`spelled_recount = spelled[7]`、
  `spelled_sweep = spelled[3]`，均取自 `spelled_flags()` 的进程 argv 读取），不再读任何可被
  rebind 的局部量；报文随之改为"… is true on the command line but false in the evidence"。
  实测（`target/logs/teeth4/summary.txt`）：`n1shadow_ev` / `n1shadow_ev_pin` 都 **exit 1**
  并点名该报文。**P1（见证控制的常量与内容未绑定）**：把 `PINNED_WITNESS_PARAMETERS` 改成
  `[(1,9),(1,9)]`（请求、闭式与通过程自检都读同一个常量）→ exit 0 且 31/31；`n3fabricate`
  （调用点返回伪造三元组）、`n3content`/`n3content_one`（把 ordinal 分支改成 `if false`）
  同样 exit 0。**已修**：① 门禁用**自己的字面量** `1/8`、`1/9` 检查通过程**返回的**参数
  （各应为 2 个）；② 通过程报告它**实际比较过的**钉住期望数（计数器放在每个比较处，沿用
  fixity 计数的先例），门禁按闭式 4 断言。实测：`n3const` → exit 1（`answered 0 pinned
  parameter(s) 1/8, expected 2`）、`n3content`/`n3content_one` → exit 1（`compared 2 pinned
  expectation(s), expected 4`）、`n3fabricate` → exit 1（`decomposed 2012 witness parameter(s),
  expected 4`——伪造的返回值对**每条记录**都生效，总数立刻偏离）。**P2 全部处理**：
  **P2-5**（手工在调用点拼请求表 ⇒ 交叉接线在验收命令与 31 项测试下都不可见）：新增
  `Options` 结构 + `Options::parse` + `RequestedPasses::of(&options)`，并新增回归
  `the_request_table_is_read_from_the_parsed_options`；同一变异（`output:` 接到 `output_blocks`）
  现在 **example 测试失败 1 项（31/32）**。**P2-1**（`oracle-ab` 日志里"tracked"与"patched"
  两个 sha 相同、"serial" 两臂其实是打补丁后的 8 job 运行 ⇒ 日志没有改前参照）：脚本改为
  接收**改前脚本**并同时钉两份 sha，重跑 `target/logs/oracle-ab2/summary.txt`：改前
  `389d829a…` **31.93/31.79 s** vs 改后 1 job **32.07/31.73 s**（无额外开销）、4 jobs
  **9.08/9.04 s**、8 jobs **5.13/5.15 s**，八份 stdout 全部逐字节相同（`960f4fac…`）。
  **P2-2**（构造输入下失败路径不同：改前"0 次会话 + FAILURES: 2"，改后先跑了 2 次会话再
  `RuntimeError`）：工作线程现在**照抄串行控制流**（无 machine records 的 case 一次会话都不跑；
  行数已不符的 case 不查方向矢量），`target/oracle-parity.py` 三个场景 3/3 一致。
  **P2-3**（`teeth3/summary.txt` 只剩 `--only` 那次的三条）：脚本改为**追加**并写运行头，
  被截断的旧日志保留为 `summary-partial-only-run.txt`，22 个变异 + 2 个正对照的完整日志重跑落盘。
  **P2-4**（Mat3R A/B 把**均值**写成"中位"）：文档改为均值 33.32 → 29.88 s、中位 33.46 → 29.96 s，
  并记录复核方自己的交替 A/B（39.15/38.74/40.47 → 34.24/34.64/31.96 s，约 12.6%）。
  **P2-6**（`--output --gate` 被当成路径）在 `634fd85` 已修（`is_path_like`），复核方也复测过。
  **P2-7**：三处 `requested_flags` 的 rustdoc 链接改指 `RequestedPasses::rows`。
  **过程说明**：复核方记录到主检出在它复核期间变脏、HEAD 前移（那是本方在并发提交，不是它的写入）；
  它据此只用自己的 worktree 做测量——这一点本方在下一轮把"变异电池运行期间不得改源文件"写成
  硬约束（本轮实际发生过一次并发编辑，已中止并重跑，见 `teeth4`/`teeth3` 的重跑记录）。
  **本提交的验证**（源码 `census.rs 9e181556…`；`target/logs/fix5battery2/summary.txt`，
  `revision b9d8d9e dirty-files 4`）：**169 s** = 构建 14 + 发现 0 + example 发现 0 +
  census-8 **30** +〔census-4 ‖ audit-4〕**63** + 池 **54** + 尾 **8**，**690 passed / 0 failed**
  （689 + 新增的 `the_request_table_is_read_from_the_parsed_options`），三个 TSV 4==8 且 SHA 未变，
  三门禁/doctest/clippy/oracle 全 exit 0；example 测试 **32 项**、严格 clippy exit 0；
  22 个变异 + 2 个正对照在**最终源码**上重跑（`target/logs/teeth3/summary.txt`，脚本已改为追加），
  每条都记 exit code；`n1a/n1b/n1c/n1d`、`n3cut/n3lie/n3call/n3sumlie/n3list`、`n4a2/n4b2/n4c2`
  等仍逐个复现，`n1h/n1e/n3count` 仍是 `E0308`/`E0425`，`n4d/n4e` 仍让 example 测试失败 1 项，
  `eqform` exit 0 且三个 TSV 是钉住 SHA，`typo`/单 token 过滤器 exit 3。

* **`e225485` 的验证审核（reviewer `mira` 第二轮，`target/review-mira/REPORT-2.md`）：P0 与 P1
  确认闭合、无新 P0/P1；2×P2 + 1 条出处说明，全部接受并修复（本提交）**。复核方在重新同步到
  `3ad3566` 的私有 worktree 上自己重建了全部变异：P0 的 `n1shadow_ev`/`n1shadow_ev_pin` exit 1
  且报文与声明逐字一致；另测"只清 `sweep_requested`"、"只清 `recount_ran`"、"把 `options` 整体
  shadow 成默认值"（表先报错）、"强制 `spelled_flags()` 为 false"、"把 `--output-blocks` 拼成
  `--output`"全部 exit 1；P1 的 `n3const`/`n3content_10038`/`n3fabricate` exit 1，且它自己
  "把 `PINNED_WITNESS_RECORDS` 缩成 1 条"的尝试被通过程里独立的 ordinal 字面量抓住
  （`decomposed 4 …, expected 2`）;P2-5、F7–F10、oracle parity 3/3 与字节一致全部复现；
  验收命令 exit 0、88 行报告与 `finalZAA` 逐字节相同、三个 TSV 在钉住 SHA、example 32/0、
  `--tests` 618/0、clippy exit 0，`teeth3` 24 条结果里只有刻意的 `eqform` 正对照是绿的。
  **P2-a（措辞 + 一个真逃逸）**：文档写的"计数器放在每个比较处"不精确——`facts += 1` 当时是
  **比较语句之前**的独立语句，所以**只把比较表达式改成 `false`**（不动计数）仍然 exit 0 且
  stdout 逐字节不变。**已修**：比较与计数一起搬进两个小函数
  （`counted_mismatch(&actual, &expected, &mut facts)`、
  `pinned_class_mismatch(..., &mut facts) -> Option<String>`），计数在函数体内、比较发生的那一处
  自增 ⇒ 丢掉比较就丢掉调用，闭式立刻变短。**实测**（`target/logs/teeth4/summary.txt`）：
  `n3compare_10038` 与 `n3compare_10030`（分别把两个比较改成 `false` / 删掉整段调用）都
  **exit 1**（`compared 2 pinned expectation(s), expected 4`）——这正是复核方给出的逃逸。
  **P2-b（验收命令看不见证据行互换）**：把 `evidence_checks` 两行的 spelled 输入互换，在
  `--gate --require-covered --domain-sweep` 下 exit 0（两个请求都被拼写），只有 gate-only 运行
  才看得见。**已修**：两行搬进 `evidence_rows(spelled_recount, spelled_sweep, evidence_recount,
  evidence_sweep)` 并新增回归 `the_evidence_rows_pair_each_request_with_its_own_field`；
  验收电池（`target/chainFast3.sh`）新增 **phase 1b `census-gate-only`**（`--gate
  --require-covered`，无 sweep，约 10 s），它就是这个家族的常驻运行期控制。**实测**：
  `n1rowswap` 在 gate-only 运行下 **exit 1**（`--full-star-recount (request) is false on the
  command line but true in the evidence`），而验收命令确实看不见它（如实记录在变异条目里）。
  **出处说明（已修）**：`target/oracle-pre/verify_isotropy_oracle.py`（`389d829a…`）此前不对应任何
  提交——它是 `a9a5bb5:scripts/verify_isotropy_oracle.py`（blob `5b4c71d5…`）只改了两行路径常量。
  现在新增 **`target/oracle-pre.sh`**（`git show <commit>:scripts/…` + 固定两行路径常量），
  重生成后 sha 仍是 `389d829a…`，所以改前参照可以随时从 git 复现。
  **本提交的验证**（源码 `census.rs ee334157…`；`target/logs/fix6battery/summary.txt`，
  `revision 3ad3566 dirty-files 1`）：**205 s** = 构建 15 + 发现 0 + example 发现 18 +
  census-8 **33** + **census-gate-only 10** +〔census-4 ‖ audit-4〕**66** + 池 **54** + 尾 **9**，
  **691 passed / 0 failed**（690 + 新的 `the_evidence_rows_pair_each_request_with_its_own_field`），
  三个 TSV 4==8 且 SHA 未变，三门禁/doctest/clippy/oracle 全 exit 0；example 测试 **33 项**、
  严格 clippy exit 0；`target/logs/teeth4/summary.txt` 的 11 个变异全部按预期（10 个 exit 1、
  交叉接线让 example 测试失败 1 项）。

* **`ea5b542` 的验证审核（reviewer `mira` 第三轮，`target/review-mira/REPORT-3.md`）：两条 P2 修复
  确认有效、出处可复现、其余未动；无新 P0/P1，1×P2 残余（本提交处理）**。复核方自己重建了
  `n3compare_10038`（比较 → `false`，现在会丢掉 `counted_mismatch` 调用）与 `n3compare_10030`
  （丢掉类期望调用）——都 exit 1 且报文 `compared 2 pinned expectation(s), expected 4`；
  `n3content_one`、`n3const2`（只缩 `PINNED_WITNESS_RECORDS`）仍 exit 1；P2-b 的行互换在
  gate-only 下 exit 1（验收命令 exit 0，属已记录的不对称），在 `evidence_rows` **内部**交叉接线
  同时让新回归失败（32 passed / 1 failed）且 gate-only exit 1；`census-gate-only` 控制存在且其
  stdout 与它自己的诚实 gate-only 运行逐字节相同；`target/oracle-pre.sh` 重生成 `389d829a…`
  与 A/B 日志一致、可运行且输出 `960f4fac…`；验收/报告/TSV/33 项测试/clippy/`fix6battery` 全部复现。
  **P2（H4，已修）**：计数器只证明**比较跑过**，不证明**结果被用**——它自己的逃逸
  `let _mismatch = counted_mismatch(…)` / `let _late = pinned_class_mismatch(…)`（保住调用、
  丢掉返回值）exit 0 且 stdout 逐字节不变；文档那句"关掉分支再补计数"又一次把逃逸描述得比实际
  费力。**修法（采纳复核方建议）**：两个 helper 改为**自己负责报告**——
  `check_arm_counts(actual, expected, facts, failures, describe)` 与
  `check_pinned_class(ordinal, label, parameter, ninth, non_trivial, facts, failures)`，计数与
  `failures.push` 在同一函数体内，返回值是 `()` ⇒ "保住调用、丢掉结果"不再是可写的逃逸
  （想拿到判决必须自己写 push，即改控制自身）。**实测**（`target/logs/teeth4/summary.txt`）：
  `n3compare_10038`（整段调用被替换成 `let _ = (…)`）**exit 1**（`compared 2 pinned
  expectation(s), expected 4`）；**下一层残余如实测量并记录**：改 helper 自身（`failures.push`
  → `let _ = describe();`，`n3discard_result`）与**把 failures 换成一次性 sink**
  （`n3redirect_sink`）都仍 exit 0 —— 这两类都是"改控制自己的正文/接线"，即文档一直披露的残余；
  每一轮把**自然写法**的逃逸往外推一层，但这一族不可能被钉值消灭，本轮把这句话写进文档。
  **本提交的验证**（源码 `census.rs feafe7b9…`；`target/logs/fix7battery/summary.txt`）：
  验收命令 exit 0 / 0 violation、报告与 `finalZAA` 从 `sources=` 起 88 行逐字节相同、三个 TSV
  仍是钉住 SHA；example 测试 **33 项**、严格 clippy exit 0；电池 **691 passed / 0 failed**、
  含 `census-gate-only` exit 0、三个 TSV 4==8。

* **`aa1c4a7` 的验证审核（reviewer `mira` 第四轮，`target/review-mira/REPORT-4.md`）：H4 闭合、
  两条残余与文档完全一致、其余未动；无新 P0/P1、无新 P2（本提交记录 + 补一条消息覆盖回归）**。
  复核方确认:`counted_mismatch`/`pinned_class_mismatch` **已不存在**(grep 0,只剩一处文档注释),
  把它们写回来 **BUILD-EXIT=101 E0425**;而等价的"丢掉调用"写法
  (`let _ = check_arm_counts(…, &mut failures, ‖{…})`)现在是**空转**(exit 0、stdout 逐字节
  不变,验证码没被绕过);真正丢掉调用则 exit 1(`compared 2 pinned expectation(s), expected 4`)。
  两条已披露残余(`n3discard_result` 改 helper 正文、`n3redirect_sink` 换 sink)仍 exit 0 且
  逐字节不变;**它明确回答"没有任何逃逸能不动 helper 正文与调用接线"**——最接近的一条
  (`n3clear_after`:在 `recount_witnesses` 里循环后插 `failures.clear();`)仍然改的是见证通过程
  自身,属已披露类;它同意这一族到此为止。其余全部复现(验收/88 行报告/三个 TSV/33 项测试/clippy/
  `fix7battery` 196 s、`census-gate-only` exit 0、691 passed / 0 failed、4==8)。
  它另记一条**观察(非 P2)**:`describe` 闭包只在**不匹配**时被调用,所以期望报文的正文在语料上
  不被执行(只在变异下出现)。本提交新增回归
  `the_witness_request_is_checked_against_the_pinned_parameters`——用生产入口直接驱动两个方向:
  钉住请求 `[1/9, 1/8]` 必须**无**失败且 `facts == 2`、`answered.len() == 2`,把 `1/8` 换成
  `1/9` 必须出现**点名 1/8 的那条报文**(`does not contain the pinned parameter 1/8`)。
  example 测试因此 **34 项**;电池 `target/logs/fix8battery/summary.txt` 复核 692 passed / 0 failed。
* **`8613504` 的验证审核（reviewer `mira` 第五轮，`target/review-mira/REPORT-5.md`）：新回归确实
  绑定它断言的报文、不是空转、`test+docs` 之外没动任何东西；无新 P0/P1，**一条 P2（文档措辞）
  已接受**。它的实测：改**请求循环**里那句报文 → suite **101**（正是新测试失败，报文点名
  `is missing the pinned parameter 1/8`）；改 `check_pinned_class` 里的报文 → suite **0**（不可见）；
  让该 helper 计数但不报告（`*facts += 1;` 后插 `return;`）→ suite **0**——即新测试断言的那句话
  来自 `recount_witnesses` 的请求循环（~5502 行），**不是**来自两个 helper，而 helper 的
  `describe` 闭包在任何测试里都仍未被调用；`facts` 不加/`+2` → **101**（`left: 0/4 right: 2`），
  `answered` 少一条 → **101**（`left: 1 right: 2`），`1/8`→`1/7` → 新测试单独失败 + 门禁 exit 1，
  换 `check_arm_counts` 的计数 → suite 全绿而**门禁** exit 1（`compared 2 …, expected 4`）；
  交换常量两项 → suite 与门禁都 exit 0（该顺序语义上是空的，非缺陷）。**P2（接受）**：本轮把
  "本提交补上了那条观察" 的说法写过头了——补的只是**请求报文**，不是 helper 的 `describe`。
  **本提交的修法**：① 新增两条回归直接驱动两个 helper 的**不匹配**分支（语料是诚实的，生产路径
  造不出不匹配），`check_arm_counts` 的闭包用计数器闭包证明"恰好调用一次、返回什么就报什么"，
  `check_pinned_class` 的三种分歧各断言计数、条数与各自措辞，诚实形状断言不报告——所以那三条
  报文不再只在变异下才被执行；② 文档按精确措辞改写。**仍未闭合（如实）**：`recount_witnesses`
  里的**调用点闭包**只在 10038 的臂数期望真的不匹配时才运行，诚实语料做不到，所以 mira 的
  J2/J3 两条变异对本套件仍不可见——看得见"丢掉调用"的是门禁的闭合式。

* **`a314ca5`（性能轮：`Rat` 单整数边 + `inverse` 单位行列式）的验证审核（reviewer `mira`
  第七轮，`target/review-mira/REPORT-7.md`）：三条直通**代数精确、错误一致、确实执行**，
  加速独立复现（它 **−19.7%** vs 本方 **−20.1%**）；**无新 P0/P1/P2**（**该结论是第七轮当时的
  判定；第八至十轮又修正了本文对探针覆盖范围的转述，见下文的"覆盖缺口"与各处撤销标注**）。
  **它的独立证据**：
  ① **代数**——自写教科书参考（`work7/mira_rat_probe.rs.txt`，把**旧的通用路径**逐字重实现）
  逐例比较**精确 (分子,分母)**与**错误 operation 字符串**，并对每个结果查规范性。**探针实际
  走到的路径由复方第十轮在本 crate 内装计数器实测，这一轮同时撤销了它自己 REPORT-7/9 的三条
  夸大描述**：每次运算的 2,200,000 次比较里，**1,400,000 走既有的整数×整数直通、800,000 走
  本轮新增的单整数边直通、双分式一般路径 0 次**（乘法与加法同形；Ok/Err 为乘法 1,800,000/
  400,000、加法 1,400,000/800,000）——所以新增直通是被 **0.8 M** 次比较覆盖，**不是** 2.2 M；
  标量输入只有 **5 个不同的 `(n,d)` 常量**（复方第十一轮在**真实探针**上重测：`(MIN,1)`
  899,999 次、`(0,1)` 700,001 次、`(MIN,MAX)` 200,000 次、`(MIN,MAX−1)` 200,000 次、
  `(−1,MAX)` 200,000 次——`(MIN,1)` 被两个量级组共用所以并集是 5；它第十轮报的"六个"来自
  **手抄副本**把 `signed` 抄错并凭空多出 `(MIN+1,·)`，已撤销），RNG 的随机取值分支被
  `below(8)` 相位锁死、从未进入，所以"1–127 位随机量级 + `i128::MIN/MAX/…` 边界注入"
  **不成立、已撤销**；
  矩阵集是 **60,002 个不同矩阵**（**1 个矩阵重复 79,999 次 + 60,001 个单例**；第十轮的
  "60,005 = 5 个常量 × 20,000 + 60,000"在 14 万次循环上算术就不可能，已撤销），其中**成功求逆 0 个**
  （`ok=0 err=140000`）⇒ `matrix_diff=0` 是**空转**，那 140,000 例只证明错误名一致。
  **覆盖缺口（明写）**：**双分式标量乘法 0 次、双分式标量加法 0 次、成功矩阵求逆 0 次**
  （45,000 次双分式乘法在行列式里中止，一般加法路径在整个探针里从未进入）；成功求逆只出现在
  下面那 6 个手造形状里（**其中 5 个成功、`i128::MIN` 那个返回 `normalize`**——复方第十一轮实测）。因此本条的规范性结论只支持**探针真正走过的路径**（整数与单整数边），
  **不**支持一般双分式路径；后者在本仓库内由 `the_rational_fast_paths_agree_with_the_schoolbook_fractions`
  （13×6×13×6 = 6,084 个网格点、18,252 次检查，逐例断言规范）与 `the_minor_rewrite_agrees_with_the_schoolbook_inverse`
  （19,683 个矩阵、成功与奇异都 > 0）以及语料级 TSV 覆盖——**那是内部证据，不是这个外部探针**。
  6 个手造形状的行列式实测 **+1/−1/+1/−1/−1/+1**（**六个全是单位行列式**，`unit_shapes=6` 就是
  这个口径；**`a05aa27` 曾写成"5 个单位 + 1 个 `det = 1/2` 对照"，那是复方第八轮 P2-a 读了标签
  （`diag(1/2,2,1)` 的行列式其实是 `(1/2)·2·1 = 1`）而没算行列式得出的错误，复方第九轮已实测
  撤销，本条还原为 `fb5eca9` 的原始措辞**）。差异计数仍是 `mul_diff=0 add_diff=0
  noncanonical=0 value_diff=0 matrix_diff=0 matrix_error_diff=0`——其中 `matrix_diff=0` 按上句
  是空转、`noncanonical=0` 只覆盖探针走过的路径，其余按上面的覆盖范围读。
  ② **错误**——没有任何输入给出不同的错误值；唯一的
  顺序差异在镜像的 `checked_add`（`c·b + a` vs `a + c·b`，同一个和，两边都是
  `RationalOverflow { operation: "add" }`）；`i128::MIN` 余子式的慢路径**可达且非死代码**
  （手造 `[[1,−2^63,0],[0,−1,2^64],[0,0,1]]`，det = −1、伴随元恰为 `i128::MIN`，返回
  `normalize`，与旧路径一致；语料里命中 0 次）。③ **是否真的执行**——它在私有副本里重新装
  计数器，单线程 `--gate --require-covered` 得到 `mul_one_int` 224,767,401+133,849,211 =
  **358,616,612**、`add_one_int` **258,591,212**、`inv_calls` **28,748,476**、`inv_unit`
  **27,323,380**，与本方 `ab2` 的 PERF 行**逐位相同**；新增拆分证据：乘法两侧 224.8 M/133.8 M、
  加法 125.6 M/133.0 M、单位行列式 +1/−1 = 18.8 M/8.5 M（**两种符号都活**）、零结果分支 167.6 M。
  **它另报一条方法论更正**：**8 线程的计数比 1 线程高约 0.2%**（乘法 359.4 M）——操作数与
  线程数**不是**不变量（共享的 `PointClassCache` 记忆化会改变命中路径），所以本方的单线程计数
  是必要的，多线程计数不能当"总工作量"。④ **速度**——它自己的交替 A/B（父提交二进制
  `a380a4c2…` vs 本提交 `d0ba5f80…`，验收命令，各三轮）：**29.03/29.69/29.81 s →
  23.34/24.19/23.54 s**（均值 29.51 → 23.69 s，**−19.7%**），六次 exit 0、三个 TSV 每次都在
  钉住 SHA 上、报告相同。⑤ **回归有牙**——本方六个变异它逐个复现（`--lib` exit 101，且每条
  命中对应的新回归，报文明点 `6 * 2/3` 的 `12/3` vs `4/1`、`M·M⁻¹` 的 `−I` vs `I`）。
  ⑥ **其余未动**：验收 exit 0、88 行报告 `60da7eb3…` == `finalZAA` 从 `sources=` 起、
  三个 TSV 在钉住值、`--lib` **447/0**、`--tests` **620/0**、clippy exit 0、电池 696/0 且日志里的
  `subduction.rs dae66726…` == 提交版本、TSV 4==8 在盘。
  **本提交的更正（两处口径，均如实）**：① **复核用的 prompt 文件**里那张表沿用了改前的旧总数
  `372,436,871`（`target/review-prompt-perf-round7.txt`，非交付物）——**账本与日志里的
  `385,076,851` 才是对的**，且加法自洽（6,623,978 + 358,616,612 + 19,836,261），该文件已改；
  ② **电池里 census-8 那一腿记 27 s、而干净 A/B 是 23.6 s**：该腿确实排在多核编译之后
  （构建 88 s → 发现 example 壳 31 s → census-8），但**脚本只在开头与结尾采样 load**——
  `[0s] 6.36` 是**构建前**的读数，census-8 从 `[119s]` 开始、没有对应的 load 读数（下一次是
  结尾的 8.83），所以"负载高"是**推测而不是测量**；复方在 load 5.31–7.26 下自己的交替 A/B
  仍是 23.3–24.2 s，说明**在已测到的负载范围（5.31–7.26）内**负载不足以解释这 3 s（那一腿
  自己的负载没有采样，电池结尾读数是 8.83，高于这个区间）。结论不变：**该引用的是交替 A/B**
  （本方 −20.1%、复方 −19.7%，两者独立；`final-ab` 与 `ab7` 两份日志），电池那一腿只当
  "同一命令仍然 exit 0、三个 TSV 仍在钉住值"的控制。
  **未查（它自己声明）**：穷尽性证明（采样 + 文档注释里的推导就是证据边界）、以及被删掉的
  探针里那些非热点计数器。
  **本条经第八至十二轮复核，第十二轮判定干净（无 P0/P1/P2，`target/review-mira/REPORT-12.md`），
  文档循环到此收尾**：这五轮里复核方重测并撤销了它自己的六条输入集/矩阵描述与一条形状描述（清单见复方 `REPORT-13.md` §5），
  账本相应改写并把每个错数字标为"已撤销"；代码自 `a314ca5` 起未再改动。**第十二轮的未查
  （它自己声明）**：没有重测（探针是定种子的、源码未变），只核对了转述与原始日志/测试源码。

* **相位精度缺口（2026-09-30 外部审核，针对 `af51b04`）：已闭合的域内仍有合法输入失败——已修复，
  两侧回归 + 语料钉值不变**。审核方的完整见证在其 `/tmp/cryspglib-review-9857cf6/review.md`，该轮未改代码。
  **缺陷**：`bloch_phase`（`src/irrep/subduction.rs`）把每个轴的精确乘积**先转 f64 再相加**。整数平移
  `t -> t + N` 是同一个 k 点，所以分解必须逐块相同；但 `t = 10^9 + 1/4` 时相位角量级 `10^9`，`f64` 在该量级的
  一个 ulp 约 `1.2e-7` 圈，`1e-12` 的字符比较因此失败：
  `character reconstruction failed at operation N: 0+0i != 7.61e-7+0i`。**外部审核给出 ordinal 10030 的见证；
  本方独立复现后发现缺口比单个见证更宽**：修前（`af51b04` 源码 + 该测试 + 一个**按语料序列出全部失败**的
  诊断版，私有 worktree `target/phasefix-prefix/wt`，未提交）实测 **`t = 10^9 + 1/4` 有 612/5,756 行失败、
  `t = -10^9 + 1/4` 同样 612 行（163 个不同 ordinal）**，**首条恰是审核方的见证 ordinal 10030 `DT1`**
  （operation 3，偏差 `7.606386089590623e-7`；`1.5212772179181246e-6` 恰是它的 **2 倍**，不是最大档——
  那一档最大的是 `√2` 型偏差 `1.4142140617040007`，重建型里最大的是 `2.824642654339076e-6`），全部 612 条都是
  **显式报错**（510 条 `character reconstruction failed at operation N` + 102 条
  `multiplicity of Z1 is … (not a non-negative integer)`），**没有静默错答**（块多重集从未不同），
  `t = 1/4` 参考侧与嵌入构造各 0 失败；`t = 1/4`、`5/4` 正常。**证据分级（2026-09-30 第 15b 轮审核后更正）**：
  `target/logs/phasefix/prefix-family.txt` 是**不完整记录**——`+10^9` 那一段只列了 610 条（诊断测试与
  会 panic 的兄弟测试同时往 stdout 写，两条被交错吃掉：ordinal 13688 `SM1`、13689 `DT2`），且**没有钉源码
  hash**；它只作为最初的线索保留。**612/612、行集相同、510+102、163 个 ordinal、首条 10030 `DT1`
  operation 3 偏差 `7.606386089590623e-7`** 这些数字现在由**两方各自重建修前代码后独立复测**得到（审核方
  用逐行 diff 比较 ±10^9 的失败行集，实测完全一致）。**更正**：本条先前与提交信息 `5746538` 写的"首条
  ordinal 13701 `SM4`，误差 `1.52e-6`；13726 DT1–DT5"是**错的**——13701/13726 确实在失败列表里（干净段
  各 10 条列表项，"15 行"是把 panic 输出也算进去的行数）但不是首条，那句是按偏差大小看的印象；
  提交信息 `f8c4288` 里"首条恰是审核方的见证"一句也**过强**：ordinal 与标号相同，但外部审核方引用的
  见证是 operation 7 / `1.52e-6`，而按语料序的首条是 operation 3 / `7.606386e-7`，且该审核报告路径已不存在、
  无法再核对其字面见证——两句都按实测改写，已推送的历史不改写。
  **修法**：新增 `Rat::principal_angle()`（精确取模到 **`(-1/2, 1/2]`**），`bloch_phase` 先按 `Rat` 精确求和、
  取主值、最后才转 `f64`。区间取**对称**是有意的：语料现有角度本来就落在其中，所以对它们是恒等变换、
  已记录的值不可能移动；且 `chi(-q) = conj(chi(q))` 在数值上仍精确。**`[0,1)` 的第一版被电池当场否掉**——
  它把 `-1/4` 搬到 `3/4`，`exp(-i pi/2)` 的实部差了约 `2.4e-16`，
  `constructed_bloch_phase_pins_the_positive_sign_convention` 的精确相等断言失败；这条留在案，说明对称区间
  不是审美选择。**口径收紧（第 15b 轮审核）**：`target/logs/phasefix/battery/summary.txt` 只记
  `697 passed / 1 failed`、`subduction.rs 50aa7a13…`，**没有点名失败的是哪条测试**，而该 hash 的源码文件
  已不存在 ⇒ "电池当场否掉"这句的**字节同一性无法复核**；可复核的是**行为**：两方各自把 `[0,1)` 变体重新
  打上（删掉负向回绕分支）都得到同一条测试的同一断言
  （`left re=-1.8369701987210297e-16` vs `right re=6.123233995736766e-17`，Δ=`2.4492935982947064e-16`）。
  **原始 k 不动**（函数只读 `wave_vector`），monodromy 约定未受影响。
  **回归**：库侧 `the_bloch_phase_reduces_the_exact_angle_before_the_float_step`（主值表 + 整数相位平移下相位不变）；
  集成侧 `tests/line_monodromy.rs::the_engine_answers_a_far_translated_parameter`（**全部 5,756 行 ×
  `t = 1/4 ± 10^9` 与 `1/4 + 10^15`、`1/4 + 10^18`**）。**第 15b 轮审核后加固**：块不再只按裸 key 排序，
  而是按**（母群臂集合, key）配对**比较（审核方实测：把 ordinal 10030 `SM1` 两个块的载荷互换，裸 key 多重集
  **接受**、按臂集合配对**拒绝**；语料上 5,756×4 行配对 0 不符，且每个结果内臂集合两两不同——这条现在是断言，
  合并臂时不会静默歧义），并一并比较 `parameter_kind()`（实测 4 个位移全一致）；**块序不是平移不变量**这句
  从注释升级成**钉值断言**：实测 `-10^9` 位移有 **2,192/5,756** 行块序不同（见证 10030 `DT1`），
  其余三个位移 0 行（两方各自独立测得同一组数）。**该测试的盲区（如实）**：两侧都是同一个引擎，
  对"两次调用同等受扰"的缺陷不可见——`[0,1)` 变体下这条测试**通过**（3.87 s）而库侧字面值断言失败。
  **两条测试的覆盖是分开的（第 15c 轮审核更正）**：把 `bloch_phase` 退回"先转 f64 再相加"时
  **库侧那条字面值断言反而通过**（fixture 恰好抵消），只有这条集成测试抓住
  （`tests/line_monodromy.rs:935`，首条 10030 `DT1` op 3）；反之 `[0,1)` 变体只有库侧抓住。
  ⇒ 先前"字面值那一半由库回归承担"这句**过宽**：两条各管一半，缺一不可。
  后两个大位移先在私有探针里测得 **0/5,756 失败**
  （`target/logs/phasefix/far-shift.txt`），把"别处还有未约化角度转 f64"这一整类回归也钉住。**证据**：三个 TSV 与改前**逐字节相同**（`c7b8606e…`/`07dedd42…`/`a14598c1…`，4 == 8），
  门禁报告与 `finalZAA` 从 `sources=` 起逐行相同、`VERDICT complete`；电池
  `target/logs/phasefix/battery2/summary.txt` **698 passed / 0 failed**（696 + 两条新回归）、
  `census-gate-only` exit 0、clippy/doctest/oracle/python 全 exit 0。**独立复算（第 15a 轮审核方，
  报告未完成但产物在 `target/review-phasefix/`）**：它自己的验收运行拿到同样三个 SHA、4==8、
  `VERDICT complete`；它用 Python `Fraction` 生成期望值写的 oracle 测试（6 项，含 `i128::MIN/7`）
  在交付源码上 **6/6 通过**（本方复跑），在 `[0,1)` 变体下 **2/6 失败** ⇒ 有牙。
  **口径更正（同一次审核，全部接受）**：① 上一轮那句"域内覆盖已闭合"已按要求限定为**固定语料的分区与规定验收**，
  **不**蕴含"任意参数的求值器都不会失败"——本条就是反例（已修，原则写进 §2 B）；② 主探针表 42,073 行里
  **11,512 行是 `ParameterKind::Formal`**（形式诱导；本方从 probe TSV 的 `parameter_kind` 列独立数出：
  formal 11,512 / line 30,561），读表时必须按形式读；③ `content=0` **只指恒等重数**（42,073 行里 20,707 行
  `content=0`），不代表该参数下没有内容——见证 ordinal 10030 在 `t=1/7` 是 `blocks=3 targets=3 content=0`
  （审核方说的"3 个块、3 个目标"与 TSV 一致）；④ §2 D 的磁/自旋措辞按审核更正；⑤ 原始目标与"三个范围"的
  口径按 `docs/subduction-next-milestones.md` 重述（见 §2 D 末句）。**审核建议的推进顺序**：先修本条相位精度，
  再做 R7/R8（官方方向 descriptor 与正式 API），然后 R9–R11（磁分导）；文档只写"固定语料的分区与验收闭合"，
  不写"功能缺口为零"。

* **第 15b 轮审核（针对 `5746538` + `f8c4288` 的窄范围对抗性复核，独立审核方，报告
  `target/review-phasefix/REPORT-15b.md`）：无 P0；A/B/C/D 四项全部接受并处理（本提交）**。
  **A（回归是否空转）**：审核方用它自己的探针测得 `key()` 覆盖 stored_k/star/arms/两个维数 +
  逐目标 `(重数,维数,ml,irnumber)`，**不含** `component`/`bc`/`row_ml`/`q`/`points`/`representative`/
  `parameter_kind`；它构造了一个**故意错**的分解（把 ordinal 10030 `SM1` 两个块的载荷互换）——
  裸 key 多重集**接受**，按（臂集合, key）配对**拒绝** ⇒ 已按其建议加固（见上条），并在语料上实测
  5,756×4 行配对 0 不符、每个结果内臂集合两两不同（现在是断言）；`None` 不可达（四个位移
  `embedding_errors=0`），`assert_eq!(compared, 5_756)` 不空转；**它独立复测块序**：`-10^9` 位移
  **2,192/5,756** 行块序不同、其余三个位移 0，与本方探针逐数一致 ⇒ 排序有载重，已升级为钉值断言。
  **B（账本数字）**：`probe.tsv` SHA/行数、formal 11,512 / line 30,561、`content=0` 20,707、
  ordinal 10030 `t=1/7` = `blocks=3 targets=3 content=0`、两份电池（698/0 与 697/1）与 §2 D 归属、
  §2 B 限定全部**确认**；它指出并已更正的四处是：偏差数字、`1.52e-6` 是 **2 倍**而非 4 倍、
  "最大档"错（√2 型最大 `1.4142140617040007`）、"13701/13726 各 15 行"（干净段各 10 条列表项）；
  并指出本方 `prefix-family.txt` 是**不完整记录**（`+10^9` 段只 610 条，缺 13688 `SM1`、13689 `DT2`，
  且未钉 hash）——审核方自己**重建修前引擎**、逐行比较 ±10^9 的失败行集，实测**两处都是 612、行集相同**，
  本方据此把权威数字改挂在"两方独立重建"上。
  **C（`checked_add` 的新失败面）**：确实存在**函数级**新错误路径（合成见证
  `bloch_phase([MAX/2+1,MAX/2+1,0],[1,1,0])`：旧 f64 路径 `Ok`、新路径 `Err(RationalOverflow)`），
  但端到端**没有**任何"修前成功、修后失败"的行：`t ≤ 10^36` 全清，`t = MAX/16` 有 638 行、`MAX/8` 有
  3,425 行溢出，而这些行在修前**也**已经在别处溢出（修后的逐行错误集是修前的**真子集**）⇒ 记为
  fail-closed 的改善，不是回归；角度的溢出阈是 `|angle| > 1.7e38`，那里旧路径本来就偏 `~2e22` 圈。
  **D（`[0,1)` 变体）**：审核方独立重打该变体，得到与电池日志**同一条**失败的同一断言
  （Δre = `2.4492935982947064e-16`）；同时实测**远平移测试在该变体下通过**——这是"同引擎两侧比较"
  盲区的实证，已写进该测试文档与上条。**字节同一性未确认**：电池日志 `50aa7a13…` 不点名测试，
  且该 hash 的源码文件已不存在，两方重打变体的 hash 是 `99d53e30…`/`52a06b02…` ⇒ 口径已按此收紧，
  只保留"行为可复现"。
  **残余（如实）**：`key()` 的其余省略项在本语料上是**潜在**而非活跃缺口（实测 0 个 constructed/realification
  目标、0 个 key 碰撞、0 个臂集合重复、`parameter_kind` 四个位移全一致）；该远平移测试是**引擎对引擎**，
  对"两侧同等受扰"的缺陷不可见（由库侧字面值钉住承担）；外部审核方上一轮的 `/tmp` 报告已不存在，
  其**字面见证**（operation 7 / `1.52e-6`）无法再核，账本里那半句只作为本方早先的读数保留。

* **第 15c 轮验证（针对 `0c97ad2`，独立审核方，报告 `target/review-phasefix/REPORT-15c.md`）：
  响应为真、无 P0；三条 caveat 全部处理（本提交）**。**复核到的**（它自己在私有 worktree 里重算）：
  块序差 0/2,192/0/0（两种指纹各测一遍）、**两侧**臂集合重复都是 0、`parameter_kind` 差 0；
  **盲点确实关掉了**——它把引擎里前两个块除 `points` 外的字段互换（只在位移参数上，这样得到的是
  **真实引擎输出**的错误分解），旧裸 key 多重集接受 2,192/2,192，新配对拒绝 2,192/2,192 并在
  `tests/line_monodromy.rs:976` 失败；**有牙**——把 `bloch_phase` 退回浮点求和后加固测试在 `:935`
  失败（10030 `DT1` op 3）；账本数字（偏差、2 倍、√2 型最大、610-vs-612 且缺 `{13688 SM1, 13689 DT2}`、
  无 hash、电池 caveat、`checked_add` 的 0/638/3425 与错误集真包含）全部复现；验收三 TSV 独立复跑
  落在钉住 SHA、4==8、`VERDICT complete`。
  **三条 caveat（已处理）**：① 臂集合唯一性断言先前只查位移侧 ⇒ 现在**两侧都断言**；
  ② 当时引用的 `phasefix3/summary.txt` 头部是 `revision f8c4288`（跑电池时还没提交）⇒ 本次提交后
  **重跑**电池并改引新日志（**`target/logs/phasefix4/summary.txt`**，头两行是
  `revision a1f58bd dirty-files 0` ⇒ 干净树的运行，**698 passed / 0 failed**、三个 TSV 仍钉在
  `c7b8606e…`/`07dedd42…`/`a14598c1…`、4 == 8、`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0）；
  ③ "字面值那一半由库回归承担"**过宽** ⇒ 已按上一条改成"两条各管一半"，
  因为**浮点求和**变异下库侧字面值断言**通过**、只有集成测试抓住（`[0,1)` 变体则相反）。
  **两条控制比看起来薄（如实记录）**：把比较**两侧都取 `t = 1/4`** 时只被 `-10⁹` 的钉值 `2,192`
  抓住，三个钉 0 的位移上不可见（新配对本身不绑定"两侧来自不同参数"）；把载荷互换**同时**施加到
  两次调用时，`line_monodromy` 12/12 全绿（文档化的同引擎盲区，这次被做成了真实变异），
  但库侧 `the_per_arm_character_sums_to_the_induced_character` 抓住它——这正是分层控制的价值。
  **对本轮审核方的一处更正**：它说 `2.824642654339076e-6` 不在本方任何产物里；实际该值在本方
  `target/logs/phasefix/prefix-family.txt` 里出现 **102** 次，只是写成 `0.000002824642654339076`
  （按 `2.82…` 直接 grep 自然是 0 次）——本方已核对。

* **R8 第一增量（正式 API；提交 `fa31dcf`）：`irrep::subduction_api` 已交付，引擎未动、三个 TSV 钉值不变**。
  新公开面：`SubductionRequest`（父群 + 凝聚名 + **显式** `LabelConvention` + `IsotropyDirection` + 可选精确 `Rat` 参数）、
  单一入口 `subduce`（`subduction_for_direction` 是它的薄拼写）、`SubductionReport`（凝聚身份 CDML/BC/Kovalev/维数/spinor/存储 k；
  方向 provenance：label/descriptor/**逐 irrep 下标**/子群号与符号/基/origin/domains/arms/全局 ordinal；参数与
  `ParameterKind`；逐块 `BlockView`（stored_k、star、臂数、**臂集合**、两个维数）与逐目标 `TargetView`（CDML/BC/`row_ml`/
  维数/重数/irnumber/component））。失败即错误、**不降级成恒等-only**：`CondensingNotFound`、
  `AmbiguousCondensing`（BC 重名给出候选表，不 first-hit）、`AmbiguousLineSource`（SG 196 `W1` `4D1` 同时承载
  `DT1`/`DT2`/`SM1`）、`NotAParameterizedLine`、spinor 显式拒绝；恒等重数仍走它自己的独立接口。
  `irrep::subduction` 与 `irrep::line_monodromy` 去掉 `#[doc(hidden)]`（`w_little_characters_data` 仍隐藏）。
  **两个被测试逼出来的 API 事实（已写进代码注释）**：① 生成表的 `ordinal` 是**全局**的（SG 196 的记录在 **9992–10074** 一档：W1 到 10050、W2 10051–10074；先前写"…10050"是错的，
  第 15d 轮审核 F3 实测），
  而 `IsotropyDirection::Index` 要的是**逐 irrep 位置**，所以按 `isotropy_subgroups` 的位置算，原先误用全局 ordinal 被
  `SubgroupIndexOutOfRange` 当场抓住；② 冻结线源用的是**源标号**（`DT1`），**不是**凝聚 irrep 的 CDML 标号（`W1`），
  所以名字先按 irrep 标号解析、失败再按线源标号解析；先验断言"196 的凝聚 irrep 叫 DT1"是错的（196 的记录是
  GM*/L*/X*/W1），这条也已写进测试注释。
  **证据**：电池 `target/logs/r8/summary.txt`（`revision fa31dcf dirty-files 0`）**707 passed / 0 failed**、42 个测试壳、
  三个 TSV 仍钉在 `c7b8606e…`/`07dedd42…`/`a14598c1…`（4 == 8）、`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0；
  新增 7 项集成验收（221 `GM4+` P1 的 provenance 往返、221 `GM3+`、213 CDML `X2` == BC `X1`、真实 BC 重名拒绝、
  未知 label/direction/descriptor、参数化线的两种拼法与 `AmbiguousLineSource`、spinor 拒绝）与 2 项模块单测；
  分支 `feat/r8-api`（worktree `target/r8/wt`）上 lib 450/0、doctest 28/0、集成 631/0、clippy exit 0，主树 cherry-pick 后同源。
  **未做（R8 剩余，如实）**：把官方 descriptor 作为**对外承诺的输入**仍等 R7 的数据取证；磁/自旋分导不在 R8 范围内。

* **第 15d 轮审核（R8 对抗性复核，独立审核方，报告 `target/review-r8/REPORT.md`）：无 P0；
  F1(P1)/F2(P2)/F3–F6 全部接受并处理（本提交）**。**它自己复现的干净面**：适配器忠实——
  **15,239** 个非自旋子群（230 个 SG 全部）与所有可达线请求上，报告与直接引擎调用逐块一致
  （无丢弃/重排/改标，`covered_dimension` == 引擎维数，0 空报告）；`index_in_irrep` 往返
  **15,239/15,239** 且确认是逐 irrep 位置（变异被抓住）；73/73 冻结源标号可达；**1,006/1,006**
  多源子群被精确拒绝；3 个 BC 重名全部精确；所有拒绝都是带类型的错误。
  **F1（P1，已修）**：源标号路径**静默取首个**匹配——一个（父群, 源, 方向）三元组可以对应多个
  子群且分解不同（实测 502 个三元组，461 个至少有一个候选**不可达**）。见证 SG 196 `DT1` `4D2`
  @ `t=1/4`：W1/10049（子群 3）vs W2/10072（子群 4）；而"命名 W2"会被 `AmbiguousLineSource`
  拒绝并提示"改用源标号"，源标号却选 W1 ⇒ **10072 完全不可达**。修法：解析改为返回**全部**候选；
  无显式上下文且候选不止一个时返回新错误 **`AmbiguousLineContext { sg, source, candidates }`**，
  并新增 **`SubductionRequest::ordinal(..)`** 显式选择（`UnknownContext` 负例同测）。两个见证
  （10038/10062、10049/10072）都有常驻测试，10072 现在可达且测试断言它与 W1 的 `blocks()` **不同**。
  **F2（P2，已修）**：源存在于父群但不沿所选方向时，原先报 `CondensingNotFound`（说"没有 DT1 这个
  标号"，与事实相反）；现在报 **`LineSourceNotInDirection { sg, source, subgroup_sg }`**，常驻测试
  用 196 `DT1` `P1`（该方向上无任何子群携带 DT1）钉住报文。
  **F3（数字）**：SG 196 的 ordinal 范围是 **9992–10074**（W1 到 10050、W2 10051–10074）——账本已改。
  **F4（文档）**：`src/irrep/subduction.rs` 模块文档仍写"deliberately `#[doc(hidden)]` until task 12"，
  已改写为 R8 转正说明。
  **F5（文档构建）**：`cargo doc` 的告警中，转正暴露的私有项链接（`GRID_SNAP_TOLERANCE`、
  `exact_primitive_basis`、`CENTRING_SCAN`、`fold_arms`、`line_wave_vector`、`super::character_of`、
  `ConstructedLittleRep`、`validate_subduction_context`）已全部改为非链接引用；**转正模块现在零 doc
  告警**（剩余 16 条都在 `api.rs`/`corep.rs`/`generated_data.rs`/`wigner.rs`/`lib.rs`，属转正前既存）。
  **F6（撤销一条旧断言）**：§2 A 的"部分记录在 `t=1/2` 因缺少子群目标字符而显式失败"**不可复现**——
  审核方对整份 pinned 语料 × 8 个参数（含 `0`、`1/2`）跑 **46,048 次调用、失败 0**；已原地撤销。
  另修一处文档口径：`covered_dimension` 的注释写"块维数 × 重数"，实际是 **Σ 块维数**（与引擎一致）。
  **同轮落地的整表 wrapper**：`subduce_table(&SubductionRequest)` 按方向**标号**逐条回答（写它时
  发现：用局部 `Index` 会在不同 irrep 间错位），参数化扫描对每条给出"能答"或"为何不能答"；
  `AmbiguousLineSource` 的提示也改为"命名源标号；若该标号本身对应多个子群，再用 `ordinal` 指定"。 **证据（干净树）**：电池 `target/logs/r8c/summary.txt`
  （`revision 35e3a68 dirty-files 0`）**710 passed / 0 failed**、42 个测试壳、三个 TSV 仍钉在
  `c7b8606e…`/`07dedd42…`/`a14598c1…`（4 == 8）、`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0；
  `subduction_api` 集成测试 **10 项**（含 F1 的两个见证与 F2 的报文见证）、clippy `-D warnings` exit 0。
  **R8 验收清单（里程碑原文，逐条常驻）**：221 `GM4+` P1、probe `GM3+`、213 的 CDML `X2` / BC `X1`
  选到同一上下文且是**`C23` 方向的 #146 几何**（`subgroup_sg == 146`；先前那条测试用的是 `P1`，虽
  合法但没验到里程碑点名的几何，已改）、**新补的缺口例**（旧的 Γ-only `subduce_irrep` 对 k 非 Γ 的
  SG 213 `X2` 直接 `ProbeNotAtGamma`，新入口给出完整分解；参数化请求在 R8 前根本没有公开入口）、
  标签歧义（BC 重名 + 多源方向）与未知 label/direction/descriptor 负例；整表 wrapper 亦有测试。
  干净树电池 `target/logs/r8e/summary.txt`（`revision b009579 dirty-files 0`）**711 passed / 0 failed**、
  三个 TSV 仍钉住、4 == 8、`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0。

* **第 15e 轮审核（针对 F1/F2 修复与缺口例，独立审核方，报告 `target/review-r8/REPORT-15e.md`）：
  确认 F1 修复成立、缺口例与 #146 成立，但抓到 **一个真 P1**（已修，本提交）**。
  **它复核通过的**：独立扫描全部 73 个源，**1,285** 个（父群, 源, 方向）三元组匹配 ≥2 个子群，
  **全部**被 `AmbiguousLineContext` 拒绝且候选表完整有序（0 漏、0 外来、0 静默 Ok）；其中
  **502** 个在 `t=1/4` 分解**不同**（精确复现 15d 的 502；另外 783 个只是"同一分解被哪个子群承载"
  不同）；**3,202** 个候选 ordinal **全部**可用 `.ordinal(..)` 取回（离散与带参数两种），
  1,285 个外来 ordinal 全部 `UnknownContext`；0 个源标号/CDML 标号碰撞，0 个方向标号重复（15,239 子群）。
  缺口例：`subduce_irrep` 对 213 `X2` `C23` 确实报 `ProbeNotAtGamma`，新入口给 #146、
  `covered_dimension` 6 == 引擎 == 凝聚维数；BC `X1` 同上下文。
  **P1（真错，已修）**：`subduce_table` 在**源标号 + `.ordinal(..)`** 时把 ordinal 丢给每个方向，
  于是"被扫 irrep 在该方向不承载该源"的条目会**解析成另一个 irrep 的上下文**——SG 196 `DT1`
  `.ordinal(10038)`（W1）有 **5** 个条目报 `condensing W2` 且 `index_in_irrep` 是 6/15/14/20/19
  而 `entry.index` 是 5/12/13/17/18；全语料 **4,116 / 416,866** 条被标错（sg 196 320、202 640、
  209 152、225 416、226 508、227 2080）。这是"给出错误子群的完整分解"——比拒绝更糟。
  修法：每个条目用**它自己那一行的** ordinal 钉住（`.direction(Index(i)).ordinal(subgroup.ordinal)`），
  于是条目永远只答被扫记录的同方向子群；新回归
  `a_source_pinned_sweep_never_answers_with_another_record` 扫**全部 73 个源**（各自第一个上下文）
  并逐条比对 `condensing().cdml` 与 `index_in_irrep()`；把该钉法去掉的变异现在让两条测试失败
  （语料扫描 **80 条错**、`the_whole_table_wrapper_covers_every_direction` 失败）。
  **P3（诊断字段名，已改）**：`LineSourceNotInDirection.subgroup_sg` 是"别处第一个承载该源的
  上下文"，名字却像"所选方向的子群"——改名 `elsewhere_subgroup_sg` 并在报文里写明"某个其它方向"。
  **账本更正（我的错）**：先前写"转正模块零 rustdoc 告警、其余 16 条在外"，**是错的**——
  `cargo doc` 共 **17** 条，其中 **7** 条属转正模块（`subduction_catalogue.rs` 3 条：
  `little_co_group`/`one_dimensional_characters`/`projective_targets`；`subduction_line_domain.rs`
  4 条：`super::decompose::LineSubduction::parameter_kind`/`minimal_parameter_step_via_coordinates`/
  `child_exceptional_parameters`/`full_star_partition`）；rustdoc 对这几条**不打印 `-->` 位置行**，
  我上次只按 `-->` 计数才漏掉。现已全部去链接化（18 处），`cargo doc` 剩 **10** 条且全部在
  `api.rs`/`corep.rs`/`generated_data.rs`/`wigner.rs`/`lib.rs`（转正前既存）。
  **更正（15f）**：先前写"9 条"是算错（17 − 7 = **10**，多出的一条是 `wigner.rs:4137` 的
  unclosed HTML tag）；实质结论不变——没有任何一条告警的文本或位置指向转正模块。 **干净树证据**：电池 `target/logs/r8g/summary.txt`
（`revision 97c3c73 dirty-files 0`）**712 passed / 0 failed**、42 个壳、三 TSV 仍钉住（4 == 8）、
`VERDICT complete`、clippy/doctest/oracle/python 全 exit 0；`subduction_api` 集成测试 **12 项**
（新增语料级"每个条目只答被扫记录"回归，去掉钉法的变异让其中 2 项失败、语料扫描报 80 条错）。

* **第 15f 轮审核（复核 15e 修复与 R7 采集数据；审核方中途挂掉，但按约定增量落盘了
  `target/review-r8/REPORT-15f.md`，463 行、STATUS 仍 in progress——结论已可读取，三条 P3 全部处理）**。
  **它复核通过的**：修复后**错标 0 / 416,866**（15e 时 4,116），离散请求与 `t=1/4` 参数化请求
  都一样；`ok_on_noncarrier = 0`，每条 `Ok` 都落在自己记录的上下文里。普通 irrep 扫描
  （全部 230 个 SG 的 **4,777** 个记录 / **15,239** 个条目）**0 错误**、顺序/标号/下标全对、
  "请求里的 direction 不改变扫描结果"成立。`scripts/data/direction_descriptors_v1.json` 诚实：
  manifest sha256 与文件一致、三个来源哈希一致、声明计数与载荷一致、记录全集与
  `machine_records()` **0 缺 0 多**、15,239 条内部串逐条与数据表相同；112 个"空表"里抽
  **12 个**用它自己的 `iso` 会话复跑确认真的没有方向行（并有同母群的对照会话打印出正常行）；
  5 个验收记录在**新鲜 oracle 运行**下逐方向一致；单个记录内官方串**无重复**（0/4,665）。
  采集脚本的**逐记录隔离**（注入一条会抛错的记录：被隔离、错误文本落缓存、进程 exit 1、
  其它记录不受影响）与**断点续采**（缓存命中时 0 次新会话）都实测通过。本方 15e 修复的
  **变异数字 80 被精确复现**（修复前形态：867 条答案里 80 条错标，且另有 1,117 条从
  `AmbiguousLineContext` 恢复成真实答案），账本数字（712/0、42 壳、三 TSV 4==8、12 项 API 测试）
  也逐条复算通过。
  **P3-1（已修）**：整表扫描里 **29,253** 条非承载条目原先报 `UnknownContext`（"这个 ordinal
  不属于这里"）——而那个 ordinal 恰恰是**它自己那一行**（另外 **92,961** 条是"该方向上没有任何
  子群承载该源"，本来就报 `LineSourceNotInDirection`，见下面的 15g 精度说明）。新错误 **`LineSourceNotInContext
  { sg, source, ordinal }`** 区分"该上下文不承载该源"与"外来 ordinal"（后者仍是
  `UnknownContext`）；常驻测试用 SG 202 `DT1` 的承载上下文扫全表、逐条断言非承载条目报新错误
  且 ordinal 等于 `list[entry.index].ordinal`，并用另一个方向的 ordinal 钉住 `UnknownContext`
  仍在。
  **P3-2（已修）**：`iso` 对"真实但空表"与"不认识的 irrep 标号"打印**完全相同**的空输出，
  所以 `status: "empty"` 只能表示"程序没有打印方向行"。现在冻结脚本**拒绝**键集与
  `machine_records()` 不一致的 JSON（负对照：塞入 `1|NOPE` → exit 1），采集脚本文档写明这一
  限制与 `failed` 的确切含义——于是 `empty` 在本语料里确实等于"真实记录的空表"。
  **P3-3（已改）**：见上面 rustdoc 告警数的更正（10 而非 9）。
* **第 15g 轮审核（复核 `401a986` 的三条修复，独立审核方，`target/review-r8/REPORT-15g.md`）：
  三项全 PASS、无 P1/P2 级反例**。它自己重新扫了 11 个母群 / 73 个源 / **5,756** 个（源, 承载上下文）
  对、共 **416,866** 条条目（离散与 `t=1/4` 两次）：`Ok=294,652`（对应记录/ordinal/下标/标号/子群号
  **0 错**）、**`LineSourceNotInContext=29,253`**（恰好是 15f 的 `UnknownContext` 总体，每一条都报
  **它自己那一行**的 ordinal）、`LineSourceNotInDirection=92,961` 不变、`UnknownContext=0`、
  其它错误 0；外来 ordinal（146 个巨大值 + 288,896 个"拿别的方向的承载行 ordinal"探针）全部仍是
  `UnknownContext`。**精度说明（已写进本条）**："每个非承载条目都报 `LineSourceNotInContext`"只对
  那 29,253 条成立；其余 92,961 条报 `LineSourceNotInDirection`（同样为真：该方向上**没有**任何
  子群承载该源，只是不带条目自己的 ordinal）。universe gate：`--check` 在提交文件上 exit 0，
  对私有副本改名键 / 改内部串 / 删内部标号分别 exit 1 且**不写输出文件**；采集脚本文档与代码一致。
  账本数字逐项复算：`revision 401a986 dirty-files 0`、**721/0**（对它自己的 43 个 `pool/*.log`
  求和）、43 壳、三 TSV 4==8（它自己 8/4 线程重跑 census 复现三个钉住哈希与行数）、
  `VERDICT complete`（它自己的审计运行除计时行外逐字节相同）、`subduction_api` **13** 项、
  rustdoc **10** 条且日志里没有任何转正模块名。
  **它点出的残余已关掉**：universe gate 只证明那个键是真实数据表记录，不证明"程序对它的方向表
  真的为空"（可能来自过期缓存）。新增 `python3 scripts/freeze_direction_descriptors.py
  --verify-empty --jobs 8`：对这 **112** 个空表记录**逐个重跑** `SHOW DIRECTION VECTOR`，任何一个
  打印出行即 exit 1；实测 **112/112 重确认、11 s（8 路）**，并已接入电池尾段。 **干净树电池**：`target/logs/r8j/summary.txt`
  （`revision 6befeb1 dirty-files 0`）**721 passed / 0 failed**、43 个测试壳、三 TSV 仍钉住（4 == 8）、
  `VERDICT complete`，尾段 `descriptors EXIT=0` 与 **`descriptors-empty EXIT=0`**、
  clippy/doctest/oracle/其余 python 门禁全 exit 0。 **干净树电池**：`target/logs/r8i/summary.txt`
  （`revision 401a986 dirty-files 0`）**721 passed / 0 failed**、43 个测试壳、三 TSV 仍钉住（4 == 8）、
  `VERDICT complete`、clippy/doctest/oracle/python（含 `descriptors --check`）全 exit 0；`subduction_api`
  集成测试 **13 项**（新增 P3-1 见证）。





* **`634fd85` 的验证审核（reviewer `mira`，`target/review-mira/REPORT.md`）：两条 P2 都确认修好，
  无 P0/P1；复核方另给 3 条 P2 残余与 1 条说明，全部接受（本提交）**。复核方用自己的
  `/proc/<pid>/task` 采样独立复测：`--sequential` 全程 **max=1 / mean 1.00**（1,974 个样本；
  去掉 flag 为 max=5 / mean 4.99；完整单线程 sweep **228.20 s、max=1**、6,161 个样本），
  并做了**正对照**（把 gate 那处改回无条件 `par_iter` → 同一命令 max=5，随后还原、重建二进制
  逐位相同、产物逐字节复现），确认"这个测量看得见这一类 bug"；串并行 stdout 与三个 TSV
  逐字节相同；`--output --bogus/--gate/-x/--` 与 `--output=`（三个 flag 各自）都 exit 3、
  不落文件，正例 `./--dashname` / `=--eqname` / `-` / `sub/--deep` 正常。**残余与修正**：
  **① F7（真缺口，已修）**：重复的产物 flag 只在**第一次出现**处解析——`--output a.tsv
  --output --bogus` 当时 exit 0 并写出 `a.tsv`、无任何诊断。现在 `artifact_path` 遍历**全部**
  出现：任一出现缺路径即报错，且**重复给同一个 flag** 本身报 `was given more than once`
  （不再"第一次赢"）。**② F8（已修）**：USAGE 说"以 `-` 开头的路径要用显式写法"，但单个 `-`
  当时被接受（并写进单测正例）。现在 `is_path_like` 拒绝**一切**以 `-` 开头的 token（含 `-`），
  单测把 `-` 移入负例。**③ F9（已修）**：文档/提交信息说"单测走单线程分支"，但 `check_blocks`
  的那处单测调用传的是 `false`（并行分支）——已改成 `true`，声明现在为真。**④ F10（说明）**：
  `--output --help` 会先打印用法并 exit 0（`--help` 在任何参数解析之前短路）——行为保留，
  写进 USAGE。**⑤ 日志**：复核方指出 coverage 里"串行 sweep 223 s"在仓库里**没有日志**；
  已修 `target/seq-threads.sh`（它当时忘了建目录/落盘）并重跑三项，`summary.txt` 现在
  逐行在案（含复核方独立测得的 228.20 s 一并记录）。**本提交的验证**：example 测试 **31 项**、
  严格 clippy exit 0；验收命令逐字 exit 0 / 0 violation、报告与 `finalZAA` 从 `sources=` 起
  88 行逐字节相同、三个 TSV 仍是钉住 SHA；电池（`target/logs/fix5battery/summary.txt`）
  689 passed / 0 failed 且三个 TSV 4==8。**复核方未做**（如实）：它没有重跑完整电池、也没有
  看到外部复核方修复前"4 个 worker"的原始日志；完整单线程 sweep 它自己的读数是 228.20 s
  （load 3.1–6.1），与本方重跑的数一并记录、并注明与文档里更早的 465–500 s 不同口径。



* **性能轮外部审查（第五条独立审核线，针对 `4159f32` + `7a96649`）：无 P0，3×P1 + 6×P2，
  全部接受（本提交）**。审核方用私有 worktree（`wt`@`7a96649`、`wt-pre`@`e4559b5`）+ 私有
  target 独立复算：**算术没被打破**——它把改动前的 `Rat` 逐字抄成参照实现写差分测试
  （`review_rat_differential.rs`：17×17 边界值含 `i128::MIN`/`i64::MIN`/`±2^64`/`±2^70`、
  20,000 组随机全宽对、精确比较 `(numerator, denominator)` 与**错误值本身**），4/4 通过；
  并用 `p`-adic 赋值法独立证明"交叉约分后乘积互素"；该差分测试本身被 4 个变异验证有检测力
  （M2 等分母跳过规范化、M3 `u64` gcd 取错、M4 左约分取 `other.num`、M5 整数快路径用 `||`）。
  它还做了**本方没做的真 A/B**：两个版本各自独立构建，三份 TSV 都与 `finalZAA` 逐字节相同，
  389,203 行全局审计报告除 `elapsed=` 外逐字节相同；并在提交版本上独立复跑 p3/p6，得到
  23,035 / 43,659（与 `finalZ`/`finalPerf` 一致）。
  **P1-1（接受）**：电池日志 `fastA`/`fastB` 的头部只记 `git rev-parse`，而它们跑的是
  **未提交**的工作树（当时 HEAD 仍是 `e4559b5`），所以"跑的是改后代码"在日志里看不出来。
  修法：`chainFast.sh` 头部现在同时钉 `dirty-files` 数与 `subduction.rs`/`census.rs` 的
  sha256；被引用的一次全量记录换成在提交版本上重跑的 `final-round2/battery`（本轮）。
  **P1-2（接受）**：原先把 `fastB` 的 285 s 与 `fastC` 的 680 项测试写进同一句；两者是不同
  运行（`fastB` 仍是 23 个 `--tests` 二进制 / 617 项）。已改为只引用 `final-round2` 那一次
  （313 s、41 壳、680/0）。**P1-3（接受）**："旧 `chainFinal2.sh` ≈16 min"无法归属——16 min
  是 `chainFinal.sh` 的运行（并行 112 s **+ 串行 569 s**），`chainFinal2` 从未写日志；现已按
  此改写，并**披露**串行档已不在电池里（现在验 4 线程 == 8 线程）。**P2-1（接受）**：新
  `2b3a9e65` 清单里的 `n4 4` 是 `19c64343` 时代的数，该版本两个日志都写 5；已改 `n4 5`。
  **P2-2（接受）**：`quick-ab.sh` 用 `diff -q` 再数 `^[<>]` 行，恒为 0（空转）；已改回
  `diff`（结论本身由 `perf-ab1/report.diff` 的真实 diff 支持）。**P2-3（接受）**：79% 叶帧
  占比可由审核方独立复算（1,582/2,004），但**逐函数占比依赖归属口径**，五种口径都不复现原
  数字；已把口径写明并把百分比标为不可钉（只保留各口径都成立的"叶帧组合相同"）。
  **P2-4（接受）**：改后倍数由表内三行相除应是 2.70–3.04，审核方实测 2.67–2.80；已改写为
  **≈2.7–2.9×**。**P2-5（接受）**：原"改后"数字量自两版未提交草稿
  （`subduction.rs e1caa0c2…` / `5a4cada8…`，仓库里不存在）；已在提交源码
  （`e4a55688…`）上重测 8/4/2/1 线程并引用该日志；`chainF.sh` 现在也钉库文件的 sha256。
  **P2-6（接受）**：`checked_mul` 文档里"零分子是仍需规范化分母的那一种情况"说过头了——
  审核方的推导正确：`Rat` 规范 ⇒ `num == 0` 蕴含 `den == 1`，一般路径自己就给出 `{0,1}`
  （删掉该分支行为不变，其 M1 变异未被差分测试抓住）。已把注释改写为"防御性、在不变式下
  不可达"。**本方核验**：M1 的论证复核无误（`num == 0` ⇒ `self == ZERO` ⇒
  `left = other.den`、`right = 1` ⇒ `den = 1`），故接受而非反驳。
  **第四次复验（针对 `3b0b0d2`）后的最终验证**（源码 `19c64343…`）：**18 个变异在最终源码上逐个重跑、
  逐个还原并复核 sha256：16 个 exit 1**——p2a 23,027 / p2b 138,148 / p3 23,034 / p4 7,461 / p5 11,010 /
  p6 43,658 / p7 24,171 / n1 5,757 / n2 168,413 / n3 4 / n4 4 / n6 168,413 / m8 5,757 / m11 23,040 /
  **r2mb 46,059**（伪造整条 `SweepSide`：`SweepSide::block()` 拒绝）/ **r2mb2 168,413**（自洽伪造 → 同参数
  检查拒绝），**2 个残余 exit 0**（m2/m2b：在 `compare_readings` 函数体内刻意改写匹配实参）；诚实门禁
  并行 **115 s** / 串行 **569 s** 均 exit 0，三个 TSV 串并**逐字节相同**且 SHA 未变
  （`c7b8606e…`/`07dedd42…`/`a14598c1…`），`probes=42073 stored=33985 constructed=8088 unsupported=0
  errors=0`、`349344/174672/0`、`8/8/0`、`46048/0`、`92096` 逐字未变；`--tests` 616/0、doctest 27、
  `--lib` 20/13、example **23**、严格 clippy exit 0；family / ledger / 全局三门禁（VERDICT complete）
  与四个 python 门禁、离线 oracle 全部 exit 0。
  **本轮验证**（源码 `6ca98d52…`）：**18 个变异在最终源码上重跑，16 个 exit 1**——p2a 23,027 /
  p2b 138,148 / p3 23,034 / p4 7,461 / p5 11,010 / p6 43,658 / p7 24,171 / n1 5,757 / n2 168,413 /
  n3 4 / n4 4 / n6 168,413 / m8 5,757 / m11 23,040 / **r2mb 168,413 / r2mb2 168,413**；**2 个残余**
  （m2/m2b：函数体内刻意改写匹配实参）；诚实门禁并行 **121 s** / 串行 **567 s** 均 exit 0，
  三个 TSV 串并**逐字节相同**且 SHA 未变（`c7b8606e…` / `07dedd42…` / `a14598c1…`），
  `probes=42073 stored=33985 constructed=8088 unsupported=0 errors=0`、`349344/174672/0`、
  `8/8/0`、`46048/0`、`92096` 逐字未变；`--tests` 616/0、doctest 27、`--lib` 20/13、example **23**、
  严格 clippy exit 0；family / ledger / 全局三门禁（366,260/366,260）与 python 门禁、离线 oracle
  全部 exit 0。
* **卡 7（全量重算、独立审核、提交与文档收口）**（原始规格，已由上面的结果条目取代）每张卡先跑对应小范围回归；阶段验收按本文件
  的基线（见下文"当前验证基线"），并明确覆盖：
  `cargo test --release -p cryspglib --lib line_domain`、`--lib catalogue`、
  `--example line_domain_census`、`cargo run --release -p cryspglib --example line_domain_census
  -- --gate --require-covered --domain-sweep`、
  `cargo run --release -p cryspglib --example line_family_coverage -- --projective-sample-sweep
  --gate`。保留按记录并行与确定性排序输出，并比较串行/并行一致。文档要报告：完整分区的边界与
  区间数、新增边界里小群增强与臂合并各占多少、实际检查的 probe/块/区间数量、全部块上的
  cocycle/source 分类、失败/未覆盖/跳过数量，以及**哪些是数学结论、哪些是运行验证**。
  审核拆成两项独立任务：**数学审核**（分区事件是否穷尽、同调比较前提、gauge 与跨参数目标
  匹配）与**审计审核**（块归属、计数守恒、错误路径与故障注入）；由对抗性 review agent 复现
  并处理发现，不设审核时长上限；通过后按任务边界提交，提交说明只记录实际执行过的验证。

### 4. 本轮交付（`5ecb70b`）

* 新 API `src/irrep/line_monodromy.rs`：`monodromy(parent, &shift)`、
  `complex_conjugation(parent)`、`LineMonodromy::{image, unique_image, orbit,
  undetermined, images}`、`LabelImage::{Unique, Ambiguous, Missing, UnsupportedShift}` 与冻结数据访问器；
  指纹按精确 Seitz 操作键控，相位精确按有理数计算并与冻结 Gaussian 整数特征标匹配；
  73/73 沿线源像唯一。
* 引擎撤销 R6.1 的 `canonical_wave_vector`（连 `parent_reciprocal` 一起删除），
  改用原始 `k(t) = t·direction`。
* `tests/line_monodromy.rs` 11 条常驻集成测试：契约恒等式（73/136/136/136）、pinned
  频率 816 条、73/73 沿线标签钉值、全表 transport 5,756/5,756、通用扭曲适用性与
  reciprocal-shift 负例，以及"同标签读法在 40 行上不同"的反例（撤销读法的钉子）。
* 审计 `w_parameter_shift` 改为对照 monodromy 像，并新增
  `skipped_undetermined_image`（本轮更名为 `comparison_skipped` 并升级为硬失败）与
  `same_label_witnesses` 两个计数（后者 = 40，证明门禁非空转）；`line_family_coverage`
  的 `CONJUGATE_GAP_*` 由 `187/58` 改为 `0/0`、
  字符层由"缺 twist 的共轭比较"改为 transport 比较（5,756/5,756）。
* 文档三阶段记账：`docs/subduction-conventions.md` §16、`docs/subduction-r6-coverage.md`
  命题 3/4 与分档、`docs/subduction-r6-plan.md` §4、本文件末尾的轮次记录。

### 5. 2026-09-25：移除一维投影字符的分母搜索悬崖

`subduction_catalogue::one_dimensional_characters` 不再按 cocycle 分母扫描网格。对每个
有限阶生成元 `g`，由 `g^r g = g^(r+1)` 的项目字符方程求出 `ord(g)·ψ(g)`，只枚举
`ord(g)` 个根，再对完整乘法表逐式校验。合成分母 512 的 C2×C2 coboundary 回归钉住
四个解；真实见证 ordinal 10030 `DT1` 在 `t=1/1000000` 完整分解通过。边界现由支持的
共群阶 / 高维射影表示族及精确有理数溢出决定，不再随相位分母增长。

本轮验证：catalogue 单测 6 项、真实高分母端到端见证、全 `--tests`、doctest 27 项、五个
example 测试组 39 项、line transport / line-family 两个 gate、全局三门禁分导审计
（366260/366260 full decomposition，exit 0）、严格 all-target clippy、4 个离线 Python
套件、live isotropy oracle 62/62 与 w-source 5756/5756 均通过。独立数学复核未发现阻断项。

在该轮之后，当时仍待补的是五个样本点以外的参数点分类与更高阶小余群表示族；特别是
order-8 非 coboundary D4、order 12/16/24/48 等群仍 fail-closed。后续第 6 节关闭了五个
采样点的 54/30 行缺口，但不构成所有 rational `t` 的覆盖证明。

### 6. 2026-09-25：D4 投影字符族与五点全表采样闭合

独立分类发现此前 `t=1/7,1/6,1/3,2/7` 的 54 行与 `t=3/8` 的 30 行全由阶 8 D4/C4v
小余群造成；一维 gauge 有 4 个，但还需要标准二维表示。新增 `dihedral_eight_targets`：
用元素阶、D4 生成关系与唯一中心 involution 识别群；必须有恰 4 个一维 projective gauge
解（coboundary 门禁）；生成 4 个一维目标与 1 个二维标准目标。负例由 D16→D4 的合法
非平凡 cocycle 构造并逐三元验证 cocycle 恒等式，不使用无效单槽注入。`MAX_ORDER` 从 6
扩到 8；order-16 负例仍返回 `MissingChildStarData`。

验证：目录回归 9/9（含 C4×C2 阶 8 阿贝尔一维路径），含 2,661 条 pinned 字符 / 22,302
个操作、其中 332 个 D4 一维源与 293 个二维源（121 个 D4）；端到端 gap 回归 2/2，另覆盖
ordinal 13543、14106 与 13691；
`line_family_coverage --projective-sample-sweep` 对 5,756 行与五个精确参数逐一扫描，
每点均完整 5,756、`missing=0`、`other_errors=0`、`content_mismatches=0`。本轮另复跑全
`--tests`、doctest 27 项、
examples 40 项、严格 all-target clippy、`line_family_coverage --gate` 与
`line_transport_ledger --witnesses --gate`；全部通过。全局三门禁审计再次得到
366,260/366,260 完整分解、`identity_only=0`、`hard_failures=0`、exit 0。此结果只说明五个
样本点的一般参数覆盖，不代表任意 rational `t` 全覆盖。

### 7. 2026-09-26：扩展到分母 3–12 的 42 个非临界参数

`line_family_coverage --projective-sample-sweep` 现扫描 `0<t<1` 中所有约分后分母为
3–12、且不属于 `(1/4)Z` 的 42 个有理点；5,756 行在每一点均完整分解，
`missing=0`、`other_errors=0`、`content_mismatches=0`。常驻 D4 端到端测试在全部 42 点验证
三条见证记录具有构造二维目标、零恒等重数与逐操作重建；全表扩展扫描保留为显式 CLI gate，
不增加默认 example 测试的分钟级耗时。该批仍是有限样本，后续需推导任意分母下 little
co-group 的精确支持域。

### 8. 2026-09-26：R6.5 精确参数域普查（把采样换成划分）

用户裁定的下一轮顺序是"先普查，再按计数选表示族"（`docs/subduction-next-milestones.md`
的 R6 与 handoff 的建议）。本轮只做普查，不动求解器：

* 新模块 `src/irrep/subduction_line_domain.rs`（`irrep::subduction::star::line_domain`）：
  `parent_domain(table)`、`child_exceptional_parameters(embedding, table)`（**签名在
  `6e0fb4c` 之后改为收 `table`**：方向与诊断标签都从冻结表取）、
  `child_candidates(child_sg, folded)`、`minimal_parameter_step(lattice, w)`、
  `minimal_parameter_step_via_coordinates(lattice, w)`、
  `little_co_group_order(lattice, direction, rotations, t)`、`verify_against_grid(...)`、
  `rotation_set(sg)`、`reciprocal_lattice(sg)`（原 `parent_reciprocal`，父子通用）、
  `require_reciprocal_direction(...)`；`exceptional_parameters` 已降为模块私有（公开
  入口必须先过作用域围栏）。新错误变体：`ParameterDomainOutOfScope`。
  数学：`R` 在参数 `t` 进入稳定子 ⟺ `t·w_R ∈ L*_parent`（`w_R = R^{-T}v − v`），
  解集是 `Q` 的子群；先求 `t·w ∈ Z^3` 的公分母步长，再用商 `Z^3/L*` 的指数
  （exponent，P=1、A/B/C/I/F=2、R=3）定出最小 `n`，步长为二者之积，`[0,1)` 内例外
  参数是其有限残类（第四轮把这里早先误写的"中心化格指数"改正：格**指数**是
  `det L*`，F 心为 4、其余 P=1 / A,B,C,I=2 / R=3，实测 230 群为
  `{1:149, 2:58, 3:7, 4:16}`；扫描界 6 要覆盖的是 exponent `{1:149, 2:74, 3:7}`，
  两条都由 `every_space_group_reciprocal_lattice_is_integral_with_small_exponent`
  断言）。
  全过程精确 `i128` 有理算术，无浮点、无随分母增长的网格；自检失败返回
  `DomainCensusInconsistent`，方向不可解析返回 `InvalidFrozenDirection`。
* `examples/line_domain_census.rs`（`--gate`、`--require-covered`、`--sequential`、
  `--output`）：按划分逐点调用**生产**分解，记录 `stored / constructed / unsupported /
  error`、子群小余群阶、生产 `ParameterKind` 与恒等重数；gate 断言冻结表 == generic
  稳定子、`ParameterKind::Formal` ⟺ 普查例外参数、`child_order == 1 ⇒ 可答`、
  `unsupported ⇒ child_order > 1`、官方锚点 5,756 行全部可答、generic 采样（`t = 1/7`）
  非形式且可答、无探针丢失，以及网格交叉验证 0 不符。
* **实测**：73 源 / 1,006 记录 / **42,073 探针**，`unsupported=0`、`errors=0`；例外参数
  形状与八分之一网格见 §2 B；网格对照 **母群 371,520 谓词 / 子群 4,134,672 谓词，均
  0 不符**，两种步长算法 **母群 2,580 + 子群 28,713 次比较 / 0 分歧**；8 线程约 20 s，
  `--gate` exit 0。
* **仍未证明**（此条已被下面的 M2 推翻，保留为历史）：域划分是精确的，但"同一域
  内部射影 cocycle 类恒定"没有证明；域内代表性由 42 点采样、每记录 `t = 1/7` 与审计
  锚点支撑。**M2（2026-09-26）已证明更强的结论：类在域内恒为单位类**，见 §2 B 与
  `docs/subduction-r6-coverage.md` §4b；该段其余内容（域划分、探针计数、门禁）不变。
* **第二轮对抗性审查（针对 `6e0fb4c` 的 9 处修复）判定 EFFECTIVE、无 P0**，并给出 10 条
  残余（1×P1 + 9×P2），已全部接受并在其后一个提交里处理。必须留在案上的更正：
  ① 上一轮把母群/子群网格写成"独立控制"是**过度声明**（它们与枚举共用步长代数），现
  已改写，并把子群侧的两种步长算法比较补上（28,713 次 / 0 分歧）——那才是子群侧的算术
  独立控制；审查者还证明：把子群网格检查喂进父群倒格（错的帧）仍报 0 不符，说明网格
  检查**看不见错的帧**（错的旋转集合能被看见：70,128/33,395,328 不符）。
  ② `6e0fb4c` 提交信息里的"非空转谓词 2,076"**不可复现**（此分解已被第三轮审查撤销，
  见下第三轮 ② 条；第四轮给出最终口径：`t = 1/2` 上 5,160 个谓词中 682 个 `w = 0` 恒真、
  **4,478 个依赖步长**（1,038 真 / 3,440 假）；可判错数是 4,478）。
  ③ 提交信息说"合并了冗余规则"当时**并未合并**（两条都在），现已真的合并为一条。
  ④ `DomainCensusInconsistent` 文档曾称覆盖"折叠方向不在子格"，实际那条走
  `ParameterDomainOutOfScope`；四条 `reason` 中只有"无中心化倍数"可达（且只在非空间群
  格上），现已如实写明并把其余三条标为防御性守卫。
  ⑤ `i128::MIN` 分子在 debug 构建会 panic（`abs()` 取负溢出），现改 `checked_abs` +
  `RationalOverflow`，附回归。
  ⑥ 零折叠方向分支在语料上 0/5,756 且无测试，现拆出 `child_candidates` 直接测试。
* **第三轮对抗性审查（针对 `0c17232`）判定"部分有效"**：8 条修复有效并复现，3 条 P1 必须
  修，均已修并留档：
  ① 子群侧新增的两种步长算法**只对步长独立、对帧不独立**（两个算法吃同一个格参数）；
  审查者把子群帧整体换成父群帧后门禁仍 exit 0。现补**显式帧断言**（子群号、倒格互相
  包含、旋转集合相等、旋转保持格不变），并用同一变异验证会失败（4,054 violations）。
  教训：以后写"某检查能看见 X"之前，先做 X 的变异实验。
  ② 我给出的"非空转"更正值**又错了一次**（第四轮再纠正一次，现已定稿）：正确分解是
  `10,320 = 5,160 个 t=0 谓词（预测恒真，对步长无信息）+ 5,160 个 t=1/2 谓词`，后者中
  **682 个是 `w = 0` 恒真**（旋转本来就在 generic 稳定子内）、**4,478 个依赖步长**
  （1,038 预测真、3,440 预测假）；可判错谓词数是 **4,478**。两次错法分别是把 `t=0` 的
  5,160 与 `t=1/2` 的 1,720 重复计数、以及把 `w = 0` 的那 682 个算成依赖步长。
  ③ "模块测试与 example 门禁都断言集合"是**假的**——当时只有模块测试断言集合，example
  只比阶；现已在 `check_invariants` 里补上集合断言（73 源）。
  ④ 计数口径更正：子群侧 28,713 = Σ over 5,756 个折叠方向（不是 1,006 记录 × 旋转 =
  6,236）；116 个子群 SG 的中心化类型是 P 89 / A 4 / C 16 / R 7（**无 I**）。
  ⑤ 另外修正：`minimal_parameter_step` 的文档补上"残类规则只在 `w ∈ L*` 时成立"的
  前提（R 心 SG 148 的 `w=(2,0,0)` 是反例）；`child_candidates` 的错误文本不再出现空
  label（改为 `"folded direction"`）；删掉一处死绑定与一处重复 `checked_sub`；父群网格
  补 `checks == 0` 的空转守卫。
* **第四轮对抗性审查（针对 `5939e69`）**：三条 P1 修复全部复现有效（帧断言、非空转口径、
  example 的旋转集合断言），给出 4 条非阻断残余，全部接受并在本提交处理：
  ① 非空转数字第三次也是最后一次更正：`t = 1/2` 的 5,160 个谓词里 **682 个是
  `w = 0`**（旋转本来就在 generic 稳定子里，恒真且与步长无关），可判错的是 **4,478**
  （1,038 真 / 3,440 假）；`docs/subduction-r6-coverage.md` 与本文 §8 均已按此改写，
  三次错误口径都在原处留档。
  ② 前三轮被撤销的中间数字改为**原地撤销标记**（§8 第二轮 ② 指向第三轮 ②），不再让
  读者把中间口径当结论。
  ③ 中心化扫描的前提从"散文声明"升级为**显式 fail-closed 守卫**：`minimal_parameter_step`
  检查格含于 `Z^3`，否则返回 `DomainCensusInconsistent`；见证 `diag(1/2,1/2,1/2)` 配
  `w = (1,0,0)`（坐标路线给 `1/2`，两条算法都测）。**写这条守卫的测试时发现文档里
  早已写错的数字**：扫描界 6 要覆盖的是商 `Z^3/L*` 的 exponent（实测 `{1:149, 2:74,
  3:7}`），而格**指数** `det L*` 在 16 个 F 心群上是 **4**（实测 `{1:149, 2:58, 3:7,
  4:16}`），不是此前写的"≤3"；新测试
  `every_space_group_reciprocal_lattice_is_integral_with_small_exponent` 把两条都
  断死在 230/230 个空间群上。
  ④ 帧断言的**兄弟群局限**已写进 example 注释：116 个子群中 109 个存在"同倒格同旋转
  集合"的兄弟 SG，断言区分不了；这不影响结论，因为帧只通过这两个量被消费，断言要排除
  的正是会改变它们的帧。
* **第五轮对抗性审查（针对 `e93686b`，两名独立 reviewer：代码/控制 + 声明/账本）**：
  无 P0；两条功能声明复现（守卫载重、直方图独立重算），门禁计数逐字复现（`probes=42073
  stored=33985 constructed=8088 unsupported=0 errors=0`、网格 `371520/0` 与
  `4134672/0`、步长算法 `2580/0` 与 `28713/0`）。9 条发现全部接受，本提交处理：
  ① **P1：子群帧控制自指**。审查者把 `reciprocal_lattice` 对单个空间群改坏（SG 38 →
  另一个心、SG 38 → `Z^3`、SG 5 → `Z^3`），**门禁全部 exit 0 且计数逐字相同**——因为
  `record.child_sg == embedding.subgroup_sg()` 之后比较的是同一个函数同一个参数；阳性
  对照 SG 38 → `6Z^3` 以 54 条 probe error / exit 1 失败，证明该函数在关键路径上。现补
  两条控制：`probe_record` 把普查自己（`child_candidates` 内联构造的格）算出的子群阶带
  到每个探针上与 `reciprocal_lattice(child_sg)` 重算的阶逐点比较；新单元测试用每个空间
  群**自己的纯平移**导出同余条件并断言其条数 == 格指数（包含 + 同指数 ⇒ 相等）。
  **两个变异现在都被抓住**（见下 ③）。教训：`f(x) == f(x)` 形式的"帧断言"不是控制。
  ② **P1：出处过度声明**。`e93686b` 提交信息说错数字"写在 `minimal_parameter_step` 的
  文档、coverage 报告与 AGENTS.md 三处"，实测**只有两处**：coverage 报告（`0c17232`）
  写"格指数最大为 3"，AGENTS.md（`84172f6`）把 exponent 表当成"中心化格指数"（F 写成
  2）；`minimal_parameter_step` 的文档在 `e93686b` 之前**没有**这两条前提句，模块文档与
  `CENTRING_SCAN` 一直写的是 exponent。coverage 报告已按两条真实旧措辞改写，本文件
  §8 第二轮 ② 的措辞也一并更正；那条"第一版测试曾断言 index ≤ 3"的说法不可由 git 复核
  （草稿未提交），已从测试注释里删除，只留数学陈述。
  ③ **P2 六条**：`DomainCensusInconsistent` 变体文档仍写"四个 reason、只有一个可达、其余
  没有负例"，而新增的 `Z^3` 那条既可达也有负例 → 已改写为五个/两个可达，coverage 报告
  同步；`every_space_group_reciprocal_lattice_is_integral_with_small_exponent` 的消息
  曾说"16 个 index-4 就是 F 心群"但只查直方图 → 现在**逐号钉住**那 16 个空间群，并新增
  A/C 同余互斥见证（指数都是 2，此前对所有控制不可见）；`exponent <= 3` 断言与直方图
  重复，标注为 belt-and-braces 而非控制；`w = 0` 在守卫**之前**返回（零属于任何格，
  两条算法都给 `None`）已写进文档并加断言；守卫的 `reason` 字符串改为钉值匹配；
  `reciprocal_lattice` 的"works for any space group"改为"该空间群号**存储的 Hall
  setting**"（27 个号有不同心的 setting，24 个 `SG_DATA_HALL` 不是第一个 Hall）；
  兄弟群注释改为如实说明普查只通过倒格与旋转集合消费帧、而兄弟帧由
  `SubgroupEmbedding::build` 的 `StaleIsotropyRecord` 挡住，记录号一致性检查因此是复述。
  ④ **流程教训（写入流程本身）**：两名审查者共用同一个 checkout 与 target 目录，其中一位
  在做变异实验并重建，导致另一位看到**源码上不可能**的中间值（`reciprocal_lattice(38)`
  的 |det| = 216、SG 148 的格含 `(1,0,0)`、F 步长 1），并把四次运行判为假阳性。今后对
  抗性审查要么用私有 worktree + 私有 target，要么在每次运行前后对源文件做哈希并留档；
  "并发变异期间的测试结果不是证据"。
  ⑤ **同一类自指漏洞的第二个值（本轮自查补上）**：`rotation_set` 在门禁里也只与自身比较，
  所以做了它的变异实验——SG 38 的旋转集合少一个元素时**门禁仍 exit 0 且计数逐字相同**，
  只有新的 `every_space_group_rotation_set_is_its_stored_hall_settings` 报
  `SG 38 (Hall 185): rotation-set order`。该测试用 crate 的
  `SymmetryOps::from_hall_number(SG_DATA_HALL[sg])`（与 `strict_sg_hall_ops` 不同的数据
  入口）重建 230/230 个空间群的旋转集合并逐集合断言；教训是"帧值有几个，就要有几个
  独立的定义源"，别只补被审查者点到的那一个。
* **第六轮对抗性审查（针对 `5b7103a`，隔离 worktree + 独立 target）**：无 P0。两条新控制
  都复现载重（SG 38→`Z^3` 门禁 exit 1 / 64 条 `probe child order 4 != census child order 2`，
  SG 38→SG 5 为 94 条；BASE 上两者 exit 0 且 summary 逐字相同；`6Z^3` 正对照 54+1 条），
  新子群阶比较在 35,039/42,073 个探针上真的执行（83.3%），包含-加-指数论证被判为可靠
  （并独立核对 230/230 的 `|det L*| == #自心平移`）。4 条发现全部接受并修：
  ① **P1：`byte-identical counts` 措辞不实**——旋转集合少一个元素时门禁 exit 0 且
  `probes/stored/constructed/unsupported/errors` 不变，但**被打印的**子群步长比较数
  28,713 → 28,666（母群侧 2,580 → 2,571）。现补**独立计数断言**：子群比较数必须等于
  Σ over (记录,标号) of（子群存储 Hall setting 的旋转数，用 `SymmetryOps::from_hall_number`
  数），变异实测 gate exit 1 且报文 `ran 28666 time(s) ... predict 28713`。
  ② **P1："两个 reason 都有负例"当时不成立**——"无中心化倍数"只有可达性、没有负例；现补
  `a_lattice_with_a_large_quotient_exponent_is_scan_rejected`（`diag(7,7,7)`、`w=(1,0,0)`
  → 该 reason；坐标路线给 7）。
  ③ **P2：兄弟群注释的理由写错**——普查消费子群帧除了倒格与旋转集合还用了嵌入的变换
  （变换不是子群号函数，故兄弟交换保留它），已按此改写。
  ④ **P2：母群侧有同类盲点且未记录**——`rotation_set(parent_sg)` 在**泛稳定子之外**少一个
  旋转时门禁 exit 0、summary 不变（母群比较数 2,580 → 2,571，TSV 里的母群阶也变），只有
  `every_space_group_rotation_set_is_its_stored_hall_settings` 与
  `every_frozen_source_is_exceptional_only_at_zero_and_one_half` 抓得住；已在 example 注释里
  写明。审查者另确认：`folded == 0` 分支在语料上 0/5,756 从未执行。
* **M2.2（2026-09-26）阶无关的类判定**：见 `docs/subduction-r6-coverage.md` §4b。要点：
  `cocycle_is_a_coboundary`（生成元传播 + 整系数 syzygy + 对偶判据）、
  `child_cocycle_is_a_coboundary`、`child_cocycles_are_cohomologous`（类相等即可计算的
  完全不变量）；与一维求解器在 ≥300 个语料共群上一致、手工 D16→D4 非平凡被判非平凡。
  门禁对每个探针算类：**generic 探针必须平凡**（7,034 个全过）；子群例外参数边界实测
  35,039 探针 0 错误，非平凡只出现在阶 4（3,260）、阶 8（936）、阶 16（134）。
  **"其中 292/44/4 需构造、合计 340"已撤回**：cocycle 在参考折叠点算，而
  `TargetClass::Constructed` 只说明某个块有构造目标（见证 ordinal 13688，SG 225 `SM1`
  → #134 @ `t=1/8`）；逐块重算为 192/0/0，新清点见 R6.7 卡 4。仍待 M2.3：域内细网格重算作为引擎侧经验控制。
* **R6.7 卡 3 审核轮（审计审核，隔离 worktree + 独立 target，针对 `470ae2a`）**：**无 P0**，
  1×P1 + 7×P2，全部接受并处理（本提交）：
  ① **P1：撤销数字未标全**。`examples/line_domain_census.rs` 里"measured: 24,430 violations"
  仍以实测口径出现（其余四处都已标撤销）；已改写为"空条件 + 51,804 中失败 4,877、
  24,430 按描述不可复现（描述给 5,117）、撤销"。该文件当时正被卡 4 使用，所以这条修复随
  卡 4 一并落地。
  ② **P2：三个零检测力断言**（就是第五轮判为 P1 的 `f(x)==f(x)` 形态）：语料回归里逐臂
  重跑生产路径的倒格成员资格判定（越界早在 `full_star_partition` 内 fail-closed）、
  "参考臂方向 == 折叠后的冻结方向"（`reference_arm` 就是按这个等式选的）、以及由
  `assert_eq!(reference, {0,1/4,1/2,3/4})` 蕴含的 `!contains(1/8)`。已改：前者的位置换成
  **轨道–稳定子**独立计数 `Σ|rotation_set(parent)|/|冻结小群| == 50,226`（新字段
  `expected_arms`，语料回归断言两路一致）；后两者删除并在原处注明理由。
  ③ **P2：新 API 无调用者/无测试**（`probe_parameters`、`intervals`、`StarEventKind::ALL/label`、
  `folded_points` 错误路径、`boundary` 的 mod 1 归约）。新增合成分区单测
  `the_partition_accessors_cover_their_edges`（空 / 单边界 / 环绕区间、`t±1` 与 `9/4` 查询、
  与母群例外参数的并集、折叠点分组、Γ 到达集合与零方向臂、`i128::MAX` 参数返回
  `RationalOverflow` 而非 panic、三种事件的 `index`/`label` 一致）；`--lib line_domain` 现 **20 项**。
  ④ **P2：不可达守卫**。`arm_images` 不可能返回空表（群含恒等元且 `deduplicate` 保非空）、
  `reference_arm` 必命中、逐臂周期前提在语料上 0/5,756 失败——三处已在原处标为
  **防御性守卫**而不是活路径。
  ⑤ **P2：作用域措辞**。模块文档与 §2 B 的"1,006 folded child directions"更正为
  **1,006 记录 / 5,756 条 (记录,标号) 参考折叠方向 / 50,226 条臂**（1,006 是记录数）。
  ⑥ **P2：交接文档仍在推荐已撤销的做法**。`docs/handoff-2026-09-26-line-subduction.md`
  第 5 步（"每域一个代表点"）已加 **Superseded** 说明并指向 §3b 卡 3–6 与 §4b 的撤回。
  ⑦ **P2：外部不可命名 `Mat3I`**。新公开签名暴露了 `irrep::subduction` 的私有导入别名；
  现改为 `pub use crate::mathfunc::Mat3I`，外部 crate 可直接书写
  `cryspglib::irrep::subduction::Mat3I`（审查者的示例正是被 E0603 挡住）。
  ⑧ **P2：证据不可见**。语料回归现在先 `println!("{census:?}")` 再断言，
  `--nocapture` 可直接读到全部钉值。
  **审查者复现的事实（留档）**：独立第二实现（自写 `(i,j,R_H)` 枚举，从不调用
  `full_star_partition`）得到 records 1006 / pairs 5756 / arms 50226 / boundaries 46048 /
  events [1039264, 1981608, 7474912] / permanent [27008, 0, 178036] / reference_parameters
  35039 / pairs_with_extra 2273 / extra 11009，与提交信息逐项一致；三个变异全部复现
  （母群旋转 437/2、只留 `i=j` 437/2 且 10030 仍过、只留参考臂 436/3），且**没有任何无关
  测试被变异波及**（说明新控制不冗余、也没有"声称能看见却看不见"的）；`--tests` 23 个
  二进制 **612 passed / 0 failed**、doctest 27、五个 example 组 40 项、三门禁与
  `--projective-sample-sweep`（42 参数）全部 exit 0。**未验证（审查者明示）**：卡 4 的
  192/0/0、卡 5–6 的引擎侧区间恒定、全局三门禁审计与 live oracle（本轮未声称）。
* **R6.7 卡 3 审核轮（数学审核，隔离 worktree + 独立 target，针对 `470ae2a`）**：**无 P0/P1**，
  4×P2；穷尽性与区间恒定推导**未被证伪**，并给出迄今最强的引擎侧证据：
  ① 独立重算（自写 `(i,j,R_H)` 枚举、步长走坐标路线、自建轨道闭合，**2,477,298 条关系**）
  与九个钉值逐项一致；每条差向量都在 `L*_H`（⇒ 残类列表就是解集，"非空区间 ⇒ w=0" 一步成立）；
  两种步长算法在**每一条关系**上一致（0 分歧）；46,048 次独立几何对照生产 `fold_arms`（0 不符）。
  ② **区间内引擎控制**：5,756 对 × 5 个区间内点 × 8 个区间 = **230,240 次区间内生产分解，
  0 错误、0 结构不符、0 呈现不符**（签名含块数、逐块星/臂/块/小群维数、排序目标与来源标志、
  `ParameterKind`）；区间内臂的精确稳定子阶最大 8，构造目录从不被要求给不支持的阶。
  ③ **存储 k 点巧合攻击**：逐臂 × 逐子群存储 k 点（±k）精确求解，**470,764 次巧合全部落在
  边界上、0 次严格落在区间内**（结构理由：区间内巧合 ⇒ 该 K 小余群 = 臂精确稳定子 ⇒ M2 使
  构造 cocycle 平凡 ⇒ 两种来源描述同一群同一类，只剩呈现差异）。
  ④ 两个见证的断言确为其实（10030 的 `1/8` 双臂阶 4 非平凡 + 参考臂平凡 + 引擎真变；
  10038 的 6 星→4 星与子项变化）。
  **4 条 P2（全部接受）**：① `intervals()` 等边界情形无测试（变异 (d) 改坏空分支与环绕分支 →
  439 passed 全绿）——已在 `36746f8` 补 `the_partition_accessors_cover_their_edges`；
  ② **见证上界与 `StarEvent::image` 无测试**（变异 (e) 去掉 `(kind,arm)` 上界并置 `image: 0`
  → 439 全绿；正常 ≤18/边界、≤120/记录，变异后 t=0 达 30–240）——已补：语料回归对每条边界
  断言 `witnesses.len() ≤ 3×臂数`、`(kind,arm)` 唯一、kind 与 `(arm,image,rotation)` 一致，
  并用 `assert_star_predicate` **逐条重算** `t(R^{-T}v_arm − v_image) ∈ L*_H`；
  `permanent_witnesses` 在 `t=0` 与 `1/7` 两点重算；③ 10038 测试里"每臂阶 1、类平凡"的
  循环是**空转**（P1 子群只有恒等旋转，两个量恒为常数）——已删除并写明理由，改为断言
  `child_rotations == {I}`；④ 措辞：`permanent_counts[1] == 0` 是 `arm_images` 精确去重的
  **必然推论**而非语料测量，`boundaries` 对真实记录也不可能为空（任何非零差向量的解集含
  `t = 0`）——已在断言消息与 `intervals()` 文档里注明。
  **更正**：变异 (a)（用母群旋转集合）实际被**两个**测试抓住（语料回归的旋转集合断言 +
  10038 的计数断言），卡 3 提交信息只写了前者——属"少写"，一并记录。
  **给卡 6 的提醒**：比较含 `ParameterKind` 的输出时必须用 `probe_parameters(parent)` 取内点，
  不能用 `intervals()`——母群形式边界是独立集合，语料上恰好嵌在八分之一网格内，没有见证能
  压到二者的并集。
* **R6.7 卡 4 审核轮（审计审核，隔离 worktree + 独立目标，针对 `3f3899e`）**：**无 P0**，
  1×P1 + 9×P2；20 多个头条数字**全部逐项复现**（含把父提交 `36746f8` 的 census 重建成
  逐字节相同、SHA 相同的 probe TSV；独立重算全部 80,293 块、订正边界表、recount 与 Γ）。
  **P1（已修）**：块来源**没有绑定到引擎**——把同一 probe 内首个 stored 与首个 constructed 块
  的 `source`/`stored_targets`/`target_count`/`terms` 整体互换（除 10030/10038/13688 外全部
  ordinal），门禁 exit 0、0 violation、4/4 测试通过；唯一探测者是 pinned 见证。现在 `Probe`
  保存**引擎自己的**逐块读数 `EngineBlock`（直接由 `FullStarBlock` 读），`check_blocks` 逐字段
  比对（星大小、臂数、臂表、块维数、来源、stored/total、terms）。**P2（已修）**：
  ① 逐目标 `(维数,重数)` 同样未绑定（`multiplicity + 1` 全表变异曾全绿）——同一条绑定覆盖；
  ② `--output-blocks` 只校验行数不校验内容（`star_size + 1` 写进每行仍全绿）——现在**逐行
  解析**并与内存统计逐字段比对（同一变异给 80,293 条 violation）；③ Γ 聚合只打印不断言
  （丢掉 `t=0` 条目会产生自相矛盾的打印且门禁仍绿）——现在把 `23,024 / 23,024 / 0 / 0` 与
  8 种形状覆盖 5,756 对钉成门禁断言（同一变异给 `reports 17268 ... expected 23024`）；
  ④ census 里新增的 10038 测试含与库内被删的同一个**空转**循环（P1 子群 ⇒ 两个量恒常；
  把点换成 `(1,2,3)` 仍 4/4 通过）——已删除并注明；⑤ 措辞四处：代表点 vs 共轭点、11,009 的
  三元组口径与 1,278 重复探针、2,449 的变异作用域、`192/0/0` 归因属于推断（见上）。
  **未修（记为残余，交给卡 5/6）**：recount 没有逐探针产物（审核 F9 建议 `--output-recount`）。
  **卡 4 第二轮审核（验证 `79e67fc`，隔离 worktree，无 P0，1×P1 + 9×P2，全部处理）**：P1 =
  `carries_reference` **未绑定**——构造后把该标志搬到同 probe 的最后一个块，门禁仍 exit 0，而
  头号订正表从 4138/192/0 变成 4146/184/0；现在 `EngineBlock` 还带 `little_dimension`（引擎自己
  的 Σ 维数×重数，独立于逐目标重数）、`representative`/`q`、`carries_reference`/`carries_gamma`，
  `check_blocks` 逐字段比对，并且**订正边界表本身**（4,330 探针、4138/192/0、逐阶 3068/192、
  936/0、134/0）与 recount 总数（11,009 / 27,507 / 28 几何 / 1,692 对）都钉成门禁断言；
  `--output-blocks` 的**表头**改为与写入端**独立**的字面量比对（共用 const 时改表头两侧一起动、
  看不见）。**新变异验证（本方复跑）**：搬移 `carries_reference` → exit 1（29,274 violations）；
  recount 置空 → exit 1（`probed 0 parameter(s), expected 11009`）；`little_dimension` 改坏 →
  exit 1（80,293）；表头换列 → exit 1（报文逐字给出表头差异）。残余仍只有 `--output-recount`。
  **新变异验证（本方复跑）**：记录来源翻转 → exit 1（引擎绑定）；重数 +1 → exit 1（同一绑定）；
  TSV 星大小 +1 → exit 1 / 80,293 条读回 violation；Γ 丢 `t=0` → exit 1（`expected 23024`）。
* **R6.7 卡 3（2026-09-26）完整 full-star 参数分区**：外部审查的 P1 修复。新 API
  `line_domain::{arm_images, FoldedArm, StarEventKind, StarEvent, StarBoundary,
  FullStarPartition, full_star_partition}`、`decompose::line_star_geometry`；生产
  `line_arms` 改为委托 `arm_images`（分区与引擎共用同一份未约化臂表；`MissingLineRotation`
  保留在薄包装里）。分区 = 对每条折叠臂 `v_i = T^T(R_i^{-T}v)`、每个有序臂对与每个子群旋转
  精确解 `t(R_H^{-T}v_i − v_j) ∈ L*_H`：`i=j` 小余群增强、`i≠j, R=1` 臂合并、`i≠j, R≠1`
  轨道识别；`w = 0` 记为 `permanent_*`（全域恒真，**不是**边界——这正是旧参考分区的镜像
  错误：参考方向被整个冻结小群精确固定，所以它自己的关系全是零）；每条边界保存**精确计数** +
  `(kind, arm)` 有界见证；`probe_parameters(parent)` 才把母群形式边界并进来；`intervals()`
  给出开区间（周期 `t mod 1`，与表示标签 monodromy 分开）。**实测**（新常驻回归
  `the_full_star_partition_of_the_frozen_corpus_is_the_eighth_grid`，1,006 记录 / 5,756 对
  全覆盖，rayon 并行 9 s）：分区**恰为八分之一网格**（46,048 条边界 = 8 × 5,756）、
  **2,273** 对严格大于参考分区（多 11,009 条边界）、50,226 条折叠臂**逐条**都是子群倒格矢
  （周期前提从参考方向扩到每条臂）、`rotation_set(child_sg)` == 生产折叠从嵌入拉回的旋转
  集合（1,006/1,006，0 不符）、参考候选 ⊆ 边界（35,039 条全过）；事件计数
  小余群增强 1,039,264 / 臂合并 1,981,608 / 轨道识别 7,474,912，恒真 27,008 / 0 / 178,036
  （**没有**两条臂的折叠方向完全重合）。**两个见证各成常驻回归**：10030（参考候选
  `{0,1/4,1/2,3/4}`）在 `1/8` 恰有两条 `(±4,0,0)` 臂获得阶 4 **非平凡**类、参考臂本身仍平凡；
  10038（P1 子群，参考候选只有 `{0}`）在 `1/8` 恰有 4 条合并事件、所有臂在 `1/8`/`1/9`/`1/7`
  的小余群阶皆为 1，生产几何 6 块 → 4 块（臂数 2,1,1,2），生产分解从 `6×(1,1)` 变为
  `(1,1),(1,1),(1,2),(1,2)`。**变异实验（先做后写）**：把枚举旋转换成母群旋转 → 新旋转集合
  断言抓住；只留 `i = j` → 语料回归与 10038 回归失败（10030 仍过：它靠"另一条臂的小余群
  增强"，两见证互补）；只留参考臂（= 旧分区）→ 三个新回归全部失败。**推导而非采样**：区间内
  没有旋转进入小余群 ⇒ 每条臂的旋转精确固定其方向 ⇒ M2 局部定理给出因子系处处 coboundary；
  几何（臂→点、点→星、每点小余群）都是所枚举谓词的真值。**未做**：census 未接入（卡 6）；
  区间内 `stored`/`constructed` 允许变化（存储 k 点只在孤立参数命中），跨参数比较按几何 + 字符
  匹配（卡 5）；`folded = 0`（整条线折到子群 Γ）仍走 `child_candidates` 的空集分支。
* **R6.7 卡 5（2026-09-26）域内跨参数比较**：`--domain-sweep` 重写（草稿 `42ee4c5` 作废）。
  改动 `examples/line_domain_census.rs`（主）+ `subduction_star_decompose.rs`（新公开读数
  `FullStarBlock::target_character` / `target_little_character`、错误 `UnknownTargetTerm`）+
  `subduction_star.rs` / `subduction_scalar_star.rs`（各自的 `point_character`）。**规格里的
  单一"把两端输运到同一套 Seitz 代表元"的 accessor 不够**：诱导字符是 `Σ_{被该操作固定的臂}
  χ_臂(h)`，每臂带自己的 `exp(2πi q_j(t)·τ)`，实测没有任何单一 gauge 能跨参数对齐（分数
  0.73–1.0），逐臂读数则是 `1−2.2e-16`；两者由库内回归
  `the_per_arm_character_sums_to_the_induced_character`（10030 `DT1`，2 参数 × 全部代表元 +
  越界 term 报错）钉住 `Σ_点 = target_character`。**几何层**按母群臂集合配对块（臂集合是跨
  参数身份；块序、点序、代表点、构造目标编号都随 `t` 动），比块数/星大小/臂数/逐点臂分组/块维数/
  小群旋转集合；**表示层**取共同 seed 臂、在该臂 child 小群（child Hall 帧，按旋转对齐）上把
  两端逐臂字符除以卡 1 gauge 后用字符内积一一配对，再比重数；**不使用排序 (维数,重数) 表**。
  **实测**（`--gate --require-covered --domain-sweep`，8 线程与 `--sequential` 各一次，两次
  exit 0；串行 wall 465.45 s）：5,756 对 / **46,048 区间** / **92,096 次区间内分解** /
  46,048 次比较 / **0 失败**；168,408 块对、174,672 目标对；区间内来源 `0/174,672/0`；
  每块目标数 `{1: 162,144; 2: 6,264}`；seed 小群阶 `{1: 91,984; 2: 62,408; 4: 13,584;
  8: 432}`；最差分数 `1−2.2e-16`；同维数可交换重数对 **0**、非 full-star 边界参数 **0**；
  主计数 `probes=42073 stored=33985 constructed=8088 unsupported=0 errors=0` 逐字未变。
  卡 4 残余一并交付：`--output-recount`（11,009 行写出 = 11,009 行解析回读逐字段比较，
  行数断言 == recount 探针数；表头用独立字面量）。三个 TSV 串行/并行**逐字节相同**：
  probe `c7b8606e…`、block `07dedd42…`、recount **`a14598c1…`**（11,010 行）。
  **变异（本方独立复跑，除注明外）**：去掉 gauge → exit 1（21,608 区间、40,428 violations）；
  用诱导字符代替逐臂 → exit 1（15,712 区间、24,932）；第二侧重数 +1 → exit 1（168,412）；
  排序 (维数,重数) 表 → **模块测试失败、语料门禁仍 exit 0**（实测 6,264 个双目标块全是
  `[(1,1),(1,1)]`，"交换两个同维数目标"在本语料是 no-op，只能由模块测试钉住，已钉
  `same_dimension_swaps = 0`）。**本方第五个变异（`M5`）发现真实盲点并已修**：把比较**两侧
  都取自第一个参数的分解**时门禁**仍 exit 0**（46,048 次"比较"、0 失败、计数逐字不变）——
  现在 `SweepBlock::read` 按**本侧参数**验算每个折叠点（`t·direction` 与引擎报告点 **mod
  子群倒格**相等；用 mod 是因为边界上合并臂报告的是等价类代表元，第一版用精确相等被 10038
  的 `1/8` 立刻打回），且每对匹配块要求两侧 seed 点**不相同**（`q1 == q2` 即判"与自身比较是
  空转"）并各自与本侧参数对齐；`interior_points` 拒绝非正区间。同一 `M5` 现在 exit 1
  （336,820 violations）、只坏几何层的变体 exit 1（576 区间）、两内点塌到左端点 exit 1
  （85,163）；新回归 `the_sweep_binds_every_block_to_its_own_parameter`。**未做/限制**：
  母群形式边界在本语料嵌在八分之一网格内（`parent_only_parameters = 0`）⇒"并集"无见证；
  区间内无 stored 目标、无同维数不同重数对 ⇒ 这两条由模块测试承担；`--gate` 单独不跑 sweep
  （验收命令给两个 flag），但 `--domain-sweep` 单独运行也 exit 1。卡 4 的 `--output-recount`
  残余就此关闭。
* **卡 5 验证（本方，2026-09-26，补丁后源码 `dbff734d…`）**：`cargo test --release -p cryspglib
  --tests` 23 个二进制 **614 passed / 0 failed**、doctest 27、`--lib line_domain` 20、
  `--lib catalogue` 12、`--example line_domain_census` **10**；严格 all-target clippy exit 0；
  `line_family_coverage --projective-sample-sweep --gate` exit 0；
  `line_transport_ledger --witnesses --gate` exit 0；全局三门禁审计
  `audit_irrep_subduction --require-complete --require-w-complete --require-full-decomposition`
  exit 0（`probe_full_success=366260/366260`、`hard_failures=0`、`accounting_violations=0`、
  `census_mismatch=0`、`VERDICT complete`，116.8 s）。

* **R6.7 卡 5 审核轮（2026-09-26，两项独立对抗性审核，各自私有 worktree + 私有 target，针对
  `9a48424`）**：**数学 无 P0（3×P1 + 4×P2）、审计 无 P0（2×P1 + 7×P2）**，逐条处理见 §3b 卡 5
  审核轮条目。要点：① 数学 P1-3 **被反驳**——"seed 臂 gauge 的多余相位 `C ≡ 0`"不是巧合而是定理
  （区间内小群的 mod-`L*` 固定是精确固定 ⇒ `q_a·(R_h − I)τ_a = 0`），推导进模块文档，前提做成
  永久精确控制（`exactly_fixes`，实测 **549,184** 次检查 / **0** 不符，去掉小群过滤的变异给
  **686,560** 条 mismatch）；② 数学 P1-1 接受——stored 目标的 gauge 未证明，改为 **fail-closed**
  （语料不可达，单测是唯一见证；审核方的穷举 325,912 次 stored-k 巧合全部落在边界、0 在区间内，
  记为其证据）；③ 数学 P1-2 接受为**范围声明**——"分解在区间内恒定"改写为"gauge 统一后的小群内容
  恒定，至多差规范代表元/编号与 χ₀"，新增 `representative_shifts` 实测 **168,408/168,408** 并钉值，
  约化墙（审核方实测 96 个在区间内、见证 13719 `SM1` `t=1/6`）按对方测量记录；④ 审计 F1 是**真漏洞**：
  把 10038 `DT1` 的 `1/8` **移动**到 `1/7` 时门禁曾仍 exit 0（只改打印量），现逐对断言参数集 ==
  `boundary_parameters()` ∪ 母群例外参数，同一变异 **exit 1（11 violations）**；⑤ 审计 F2 是**真 bug**：
  per-arm 恒等式检查第二侧用了左索引，已按 side 取块（影响为归属，不是漏检，如实写明）；⑥ F3/F4/F7
  分别补钉值断言、补合成反例、把 `unwrap_or(false)` 的静默吞错改为传播；F5 更正 M5 归属（读绑定在
  语料上无检测力）、F6 更正墙钟口径、F8（label↔table 锚点非单射，964/1,006 记录有同内容标签组）
  与 F9（Component/Constructed 取首臂）分别记为残余与文档。**本提交验证**：`--tests` 614/0（23 二进制）、
  doctest 27、`--lib line_domain` 20、`--lib catalogue` 12、example **12**、clippy exit 0；
  `--gate --require-covered --domain-sweep` 串并两次 exit 0（串行 466.83 s），三个 TSV 逐字节相同且
  SHA 未变，family/ledger/全局三门禁审计 exit 0。

* **R6.7 卡 6（2026-09-26）边界点入 sweep + 臂几何独立重算 + 故障注入**：唯一改动
  `examples/line_domain_census.rs`（SHA `84ac1786…`，库零改动）。① 每个 (记录,标号) 在
  `probe_parameters(parent)` 的每个参数上跑生产分解：**46,048 / 46,048 / 0 失败**，守恒
  `points == successes + failures` 结构性成立并入门禁；两个取自返回分解的维数和（父/覆盖都
  **429,888**）与独立闭式 `Σ(参数数 × 小维数 × 臂数)` 相等 ⇒ 假成功（计数对但不调引擎）被
  变异实测抓住（exit 1 / 3 violations）。② 独立重算：**2,477,298** 条 `(i,j,R)` 关系
  （== 闭式）、**205,044** 恒真（== 分区账）、边界集 **46,048/46,048** 相符、谓词实例
  18,178,032（边界）+ 36,356,064（内点）、内点成立 **0**、轨道–稳定化子重算臂 **50,226**
  （0 分歧）。③ 静默跳过（`records_of` 两处、`unwrap_or(0)`、帧包含 `unwrap_or(false)`、
  generic `if let Ok`）全部改为计数失败。④ 故障注入 6 项新测试 + 门禁级合成自检；本方独立
  复跑 5 个源码变异全部 exit 1（删边界通过程 6 条；假成功 3 条；删计数比对仅自检可见 1 条；
  残类返回空 5,760 条）。验证：串行 wall **564.88 s**、`--tests` 616/0、example **19**、
  clippy exit 0、三个 TSV SHA 未变、family/ledger/三门禁审计 exit 0。限制见 §3b（自检调用
  本身不可检测、两处 fail-closed 栅栏语料不可达等）。

---

## Rust 风格化改造账本（2026-08-15 起）

目标：把 C 直译内核逐步改为 Rust 风格，消除哨兵、零填充缓冲、下标 panic
和不变量可被公开字段绕过的问题。每个阶段必须全量测试、clippy 零警告、git
提交，并通过独立 reviewer 的极简严格复审后才算完成。

已完成阶段（提交 `dad5dd8` → `ee9286a`；角色数据/summary 后续基线
`ba2d997`、`969a89c`、`daf04eb`）：

1. `Crystal::new` / `with_magnetic` / `SymmetryOps::from_parallel*` 全部返回
   `Result`，不再 panic；README 与 doctest 同步。
2. `Cell::set_cell` / `set_layer_cell` / `set_cell_with_tensors` / 新增
   `set_tensors` 全部返回 `Result`，先验证后写入；周期 setter 显式清除
   `aperiodic_axis`；`Crystal::to_cell` 对层状磁性晶胞不再二次覆写非周期坐标。
3. `Symmetry` / `PointSymmetry` / `MagneticSymmetry` 移除 `new(size)` 零填充与
   `truncate`，改为 `new` / `with_capacity` / `push`；磁空间群的两条提取路径
   共享 `deduplicate_spatial_operations`。
4. 点群识别去除 `number == 0` 哨兵：`get_transformation_matrix -> Option`、
   `get_pointgroup -> Result`、Hall 搜索返回 `Option<i32>`。
5. `Crystal` 字段全部私有化，提供只读访问器；等长不变量不再可被外部破坏。
6. 清理内核生产路径 `unwrap`/`expect`、重复 `Spacegroup` 组装与映射校验；
   `transform_from_primitive` 保持旧公开行为（Primitive/BFace/Error 返回 None）。

当前验证基线（每次变更都必须复跑）：

```bash
cd /home/liuyichen/TB_rs
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo test --release --package cryspglib --tests
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo test --release --package cryspglib --doc
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo test --release --package cryspglib --example audit_irrep_subduction \
  --example census_subduction_gaps --example probe_subduction_settings \
  --example line_family_coverage --example line_transport_ledger
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo run --release -p cryspglib --example line_transport_ledger -- --witnesses --gate
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo run --release -p cryspglib --example line_family_coverage -- --gate
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo clippy -p cryspglib --all-targets --release -- -D warnings

cd /home/liuyichen/TB_rs/cryspglib
python3 -m unittest discover -s scripts -p test_verify_isotropy_oracle.py
python3 -m unittest discover -s scripts -p test_check_other_wave_vector_rows.py
python3 -m unittest discover -s scripts -p test_subduction_settings.py
python3 -m unittest discover -s scripts -p test_build_table.py
python3 scripts/verify_isotropy_oracle.py
python3 scripts/check_other_wave_vector_rows.py
```

`--tests` 不运行 example 内的回归；上面的 audit、census、probe 三个 example
必须单独执行，不能只以 library/integration 测试通过代替门禁退出码与逐星清点验证。

R6 扩展参数域门禁（5,756 行 × 42 个参数，扫描约 1–2 分钟，编译时间另计）不放入每次改动的快速基线；
修改参数化分导、projective catalogue 或折叠逻辑时，以及更新本文件的 42 点覆盖声明前，
必须显式运行：

```bash
CARGO_TARGET_DIR=/home/liuyichen/TB_rs/cryspglib/target \
  cargo run --release -p cryspglib --example line_family_coverage -- \
  --projective-sample-sweep --gate
```

当前基线（2026-09-23，R5 收口 + 复核处理 + R6.1 复核修正 + R6.2 参数族覆盖后，`-p cryspglib` 限定到本 crate）：
lib `409 passed / 4 ignored`，全部测试二进制（`--tests`，22 个）`570 passed / 0 failed /
4 ignored`，doctest `27 passed`，
example 审计回归 `20 passed`、缺口清点回归 `7 passed`、settings 探针回归 `2 passed`、
参数族覆盖回归 `1 passed`（91 s，全表 5,756 行 × 4 个网格点 + 18 个网格外支持检查）、
transport ledger 回归 `2 passed`（anchor 共轭律/范数/Bloch 协变 + 平移账本非空）；
严格 all-target clippy 通过（Cargo 仍报告既有
workspace manifest 警告）；isotropy oracle 离线测试 `9 passed`、真实 oracle
`62` 行 / `26` 个描述串 / `62` 个 origin 通过；其它波矢行门禁离线测试 `16 passed`、
pinned 数据 `checks_failed=0`（73 源 / 1,006 记录 / 5,756 行；73/73 源已解为参数化
直线 `k = Γ + t·v`，冻结 little 特征标表 73/73，引擎已算出全部 5,756 行，
参数约定 `t = 1/4`）；官方 live oracle 全量通过：w 行 5,756 = pinned 5,756、
`mismatches=0`；
settings 管线：`test_subduction_settings.py` 10 passed（离线核对 15,239 行覆盖、
身份、`|det U| = 分母³`、shift 最简；覆盖规则与 `--check` 共用
`check_ordinal_coverage`）、`test_build_table.py` 7 passed（汇编器拒绝空/截断/重复、
**新输出路径必须先知道预期全集**、`--out` 与 `--baseline` 必须一致）、
`generate_subduction_settings.py --check` 在线复推 75 条遗留记录通过、
`build_table.py --check` 可按 README 步骤 7 重建比对；第三方 reviewer 的
`gate_regression_tests.py` 4/4 通过；
全表审计（**三个门禁**：`--require-complete --require-w-complete
--require-full-decomposition`）**同时退出 0**、判词 `VERDICT complete scope=global
full_decomposition=complete`（`identity_rows=94271`、probe **366260/366260 完整分解、
恒等-only 0**、w `5756/5756`、`engine_errors=0`、`hard_failures=0`；R6.1 把 w 门禁从
Γ-only 路径升级为**完整分解**后墙钟 557.0–604.8 s，此前 Γ-only 口径 517.1–541.0 s；
同一二进制上的净代价实测约 +4.8 s / 5,756 行，墙钟差属机器负载、不是 A/B）；
R4 批 2a 后 `366039 + 221`，
批 1 后 `357033 + 9227`，R2 后 `353382 + 12878`，R2 前 `351547 + 14713`）。普通离散标量
覆盖在固定语料上已闭合（R5 验收清单：恒等正项 94,271/0 不匹配、Γ Frobenius
1,895/1,895、w 行 5,756/0 错误，全部满足）；缺口清点的门禁用法是
`census_subduction_gaps <audit.tsv> --require-empty`（要求至少一条 probe 行、每条都被
引擎回答、且无 identity-only 行；R5 审计上打印 `probe_rows=366260 identity_only_rows=0
closed=true` 并 exit 0）；空 scope 的审计（如 `--parent 2 --ordinal 0`）现在报
`empty scope` 并非零退出，不再冒充 `clean`。正式报告见
`docs/subduction-audit.md` 的「R5：普通离散标量覆盖闭合」小节。
注意**不要**在 workspace 根跑不带 `-p` 的 `cargo test --release`：sibling 成员
`Rustb` 当前自身编译失败（`ndarray_lapack.rs:23` E0259、`lib.rs:320` E0080 两个 BLAS
后端同时启用），与本 crate 无关，但会让整条命令以 exit 101 结束、0 个测试执行。
### 2026-08-26 有限域类型化

本轮按 `RUST_TYPE_MODERNIZATION_PLAN.md` 区分三类数据，而不是把所有有限数据库
字段机械地改成 enum：

- 小型稳定语义集合使用 `OperationKind`、`TimeReversalPolicy`、`TensorParity`；
  其中磁操作验证/组合层已改用 unitary/antiunitary 语义访问，原始 `bool` 只保留在
  兼容字段和数据库平行数组边界。
- 大型有界编号使用 `SpaceGroupNumber`、`HallNumber`、`UniNumber` 的 non-zero
  transparent newtype；均支持 `TryFrom<usize>`，非法值不能进入 typed lookup。
- Hall/国际/BNS/OG/k 点/irrep 符号仍是数据库文本，不建立数百或数千 variant 的
  巨型 enum。纯磁群元数据的 BNS/OG 返回值改借用生成表中的 `&'static str`，避免
  每次 `from_uni` 都分配两个 `String`；运行时派生文本仍保持拥有所有权。

兼容期保留整数和 `bool` 入口，它们会在边界验证后委托 typed API。新增代码应优先
使用 `from_hall_number`、`from_uni_number`、`from_space_group_number`、
`from_parallel_kinds` 和 `identify_with_hall_number`。

本轮 release 验证：library `222 passed / 0 failed / 3 ignored`，全部集成测试
（包括 `4479/4479` setting-aware round trip）通过，doctest `26/26`，严格
all-target clippy `-D warnings` 零警告；Rustb `0.7.2` 开启
`intel-mkl-system,cryspglib` 的 release check 通过。

---

## Isotropy subgroup 几何与分导（2026-09-20 起）

目标：给定 (空间群, k 点, 不可约表示, 序参量方向) 返回 isotropy subgroup，
并给出该子群在母群坐标系中的几何（基变换 + 中心点平移），以及母群 irrep 对该
子群的分导信息。数据全部来自 pinned `isotropy_subgroup/iso.zip`
（`data_isotropy.txt` 15239 条、`data_magnetic.txt` 16721 条）。

### 已落地的 API

- `irrep::isotropy::isotropy_subgroup_for_direction(sg, label, convention, direction)`：按
  方向描述串 `"(a,0,0)"`、ISO 方向标签 `"P1"` 或表内序号选取；
  `isotropy_subgroups[_at_k]`、`magnetic_isotropy_subgroups` /
  `magnetic_isotropy_subgroup_for_direction`。
- 几何换算：`subgroup_size`、`parent_primitive_basis`、
  `basis_in_parent_conventional`、`origin_shift_in_parent_conventional`。
- 分导：`IsotropySubgroup::identity_subduction()` /
  `irrep::isotropy::identity_subduction(ordinal)`，即官方 `SHOW FREQUENCY`：
  哪些母群 irrep 的分导表示包含子群恒等表示、重数 `i(G)`、domain 序号。
- 格式化：`format_isotropy_subgroups`、`format_magnetic_isotropy_subgroups`、
  `format_identity_subduction`（均输出母群 conventional 基下的几何）。

### 数据语义（已用官方二进制钉死，勿凭直觉假设）

- **标签查询须显式指定约定（2026-09-21 用户要求）**：普通／磁 isotropy 的
  label 查询现在接受 `LabelConvention::{Cdml,Bc}`，方向选择函数参数为
  `(sg, label, convention, direction)`，无隐式默认。`query::find_irreps`、
  k 点查询及 `SpaceGroup` bridge 同样显式选择。结果通过 `labels()` 同时给出
  `cdml` 与可选 `bc`；格式化子群表显示两者。CDML 的 Γ 前缀是 `GM`，BC
  的输出为 Unicode `Γ`，但**编号必须读实际 BC 表**：213 `X2` = BC `X1`，
  123 `GM2+` = BC `Γ3+`。BC 重名必须保留所有候选／报歧义，可用 k 坐标
  消歧；不能用第一条命中。12 条 `***` 和 3611 条由 ML 生成占位 BC 的
  spinor 没有可靠 BC 对应，不能冒充 BC 支持。标签选择不改变几何坐标帧。
  磁摘要同时输出 k 点及来源 irrep 的两套标签；compound 成分没有独立 BC
  映射时返回 `None`，不能继承整个 compound 行的 BC 标签。
- **k 点分组不可依赖 BC 是否存在**：同一坐标的 scalar/spinor 行必须留在
  同一物理 k 点，CDML 模式全表为 1350 点／8388 行；BC 模式为 1342 点／
  4765 行。独立 DSH 审查复现了按标签可用性分组会拆成 2692 点的问题；
  已按坐标分组修复，`tests/irrep_labels.rs` 的 12 项测试钉住全表分区、
  真正编号对应、重名、缺失映射与双标签输出。
- **书版 basis 锚点**：1988 书 Table 1 p.1-325（扫描 PDF 第366页），
  213 `X2` / `C23` →146 的 basis 是 `(2,-2,0),(0,2,-2),(2,2,2)`，
  origin=0；两处横线是负号。9.6.1 程序打印的六方基与书中满足
  `a_iso=b_book, b_iso=a_book, c_iso=-c_book`。详见
  `docs/isotropy-data-semantics.md` §2.1，测试钉住两种 convention，勿把 OCR
  丢失负号后的 `(2,2,0),(0,2,2),(2,2,2)` 当作书中常规胞。

- `isotropy_basis` / `isotropy_origin` 表达在**母群 primitive 胞**帧中，不是书里
  打印的 conventional 帧：官方程序打印子群的 ITA conventional 基。
  #16 P222 → #22 F222 的例子：机器 `(0,1,1),(1,0,1),(1,1,0)`（det 2），
  官方 `(2,0,0),(0,2,0),(0,0,2)`（det 8 = Z_F·size）。
- `Size = |det basis|`（**不乘**母群 centering 数）；`|det Basis_官方| =
  Z(子群)·Size/Z(母群)`。
- `isotropy_origin` 每条 4 整数 `(x,y,z,d)` = `(x/d,y/d,z/d)`，分母 ∈
  {1,2,3,4,6,8,12,16,24}；#167 R-3c 的 `(0,1/2,0)` 在六方 conventional 基下是
  `(-1/6,1/6,1/6)`，与官方输出一致。
- **origin 约定已钉死（对抗性审查第二轮，2026-09-20，主线程独立复现）**：
  官方 Origin 列不是"另一个位置"，而是**同一存储 origin 在程序当前 ITA setting
  下的表达式**。`SET I` 切换 origin choice；出厂默认是"所有空间群 choice 2"，
  而 pinned 数据表记录在混合 setting 下（230 个母群中 189 个是 choice 1，
  SG 227/228 一类是 choice 2），这个差值就是整表的 18.6%。
  决定性复现：`SET I ALL OR 1` 后 SG 139 `M1-` `P1` 打印 `(1,1,1)`
  = 存储 `(2,2,2)·P` 逐位相同；默认打印 `(1/4,1/4,1/4)`。
  `SET I ALL OR 2` ≡ 默认（15035/15035）；OR1 下全表 13978/15035 逐位相同
  （92.97%）、14040/15035 模母群格相同（93.38%），189/230 母群完全一致。
  `SHOW ELEMENTS` 证明该列是 setting 标签而非位置（默认与 OR1 打印**模 L 相同的
  同一组操作**，而 Origin 移动 `(3/4,3/4,3/4) ∉ L_parent`）。已排除
  `w·B_printed`、domain/arm、`*_old` 三种假设。
  残余：约 995 条 / 41 个母群来自单斜/三方的 **cell/axis choice**（SG 227/228 的
  545 条可用 `SET I 227/228 OR 2` 关闭，其余约 450 条未关闭）。
  契约：`origin_shift_in_parent_conventional` = **记录 setting** 下的值
  = 官方 `SET I ALL OR 1` 的打印。
- 分导表（`isotropy_subduce_*`）的 `isotropy_subduce_subgroup` 列已解开：它是
  1-based isotropy 记录序号，指向记录的 `direction` 就是官方 `SHOW FREQ DIR` 的
  Dir 列（94271/94271 落在对应 irrep 区间内，30/30 抽样逐字符一致）；API 暴露为
  `IdentitySubduction::direction_label`。双值（spinor）分导 `isotropy_w_subduce_*`
  （5756 条 / 1006 条记录）此前被整族丢弃，现由
  `other_wave_vector_subduction()` 暴露（回归：SG 225 `W5` 方向 `S60` → 9 条同 k 条目 +
  `3 DT5, 3 SM3, 3 SM4`；这些是同一母群 SG 在**别的波矢**（`DT`/`SM` 线）上的单值
  irrep，**不是 spinor**——用户复核并用 SG 225 的 k 列表 + `D(C₂)² = +I` 证实）。
- 分导表只给“母群 irrep 包含子群恒等表示”的频率，**不给**完整分导分解
  （例如 Γ3+ ↓ P4/m 的全部 irrep）。官方 `iso` 也没有该功能：`SHOW FREQUENCY`
  配 `DISPLAY IRREP` 给的是 **Wyckoff 位置**的诱导点群 irrep（手册 §SHOW
  FREQUENCY 原文），`SHOW COMPATIBILITY` 是 k 点兼容关系，`VALUE SUBGROUP` /
  `VALUE FREQUENCY` 只是对 `DISPLAY ISOTROPY` 的过滤器。`data_little.txt` 的
  `little_subduce_*` 结构已解开（索引空间 = 10294 个紧凑 little irrep；块大小是
  每 SG 常数；每块最后一行恒为 `[(dim,1)]`），但载荷只有 `(frequency, pg_irrep)`
  对、**没有任何 SG/basis/origin/direction 键**，与 4777 个母群 irrep 的交集为空，
  也没有任何官方命令打印它 → 无法与具体 isotropy 子群关联，完整分导必须自行计算
  （配方见下文"完整分导的实施配方"）。
- 磁 isotropy 表按**非磁母群的同一个 4777 个 irrep**索引，输出 UNI 1–1651；
  它不接受磁群 corep 作为输入，也没有分导表。

### 验证 gate

`python3 scripts/verify_isotropy_oracle.py`（先用
`unzip -o isotropy_subgroup/iso.zip -d isotropy_subgroup/` 解出 `iso` 二进制与
数据文件；脚本自行设置 `ISODATA`）用随包 `iso` 9.6.1 对 22 组
(SG, irrep)、覆盖 6 种 centering（A/C/F/I/P/R；B 面心不出现在标准 ITA
setting）的记录逐行比对子群号、方向标签、Size、`|det Basis|` 关系与 origin。
脚本现在显式运行 **`SET I ALL OR 1`**（见上一节 origin 约定），并且：
origin 比较是**强制逐位相同**（差一个母群格矢量会直接 FAIL，用户复核发现旧版把这种
情况只当诊断计数、exit 仍为 0）；新增**方向描述串比对**（拉 `SHOW DIRECTION VECTOR`
的官方列，逐行与生成表的 `direction` 比较，规范化 `;`↔`,` 与空白）。当前
`oracle rows checked: 48`、`descriptor strings checked: 26`，全部通过、无豁免。
SG177 `L1` 覆盖非立方 `C2` 与复分隔符；向量标签缺失、多余或重复时失败。
这仍只是 48 行抽样（0.31%）；全表 18.6% 的默认 setting 差异已解释（见上一节），残余约 450 条
单斜/三方 cell/axis choice 未关闭。

生成器的字节可复现性记录（可复查）：在干净树上
`python3 scripts/generate_irrep_data.py` 重新生成
`src/irrep/generated_data.rs`，其 md5 必须等于
`fbe341a9cfb1bd815632e812daae950d`（2026-09-21 清理 `w_subduce` 遗留 spinor 注释后的
当前值）。此次仅同步修正生成器与生成文件的 5 处文档注释，已比较确认所有非注释行
与 `acb8f7b` 完全相同，未重跑完整生成器。`acb8f7b` 的值是
`863c76358cf713724967d5667d1d0dfe`，当次重新生成只改 1080 条 `direction:` 行；
更早的值为 `4bbd6db9858117d346d8c93b81bcfbf9`（BNS 修复后）与
`f994cf4874440118ef2f872b4f1e021b`（原始）。

### 2026-09-21 复核与永久回归测试

- 复现并修复新 descriptor 门禁的漏检：方向向量输出为空、缺失或多余标签时此前
  可返回 exit 0；重复标签会被字典静默覆盖。现在全部拒绝。
- 新增 `scripts/test_verify_isotropy_oracle.py` 的 9 个离线测试；先确认缺失/重复标签
  与分隔符比较测试在旧实现失败，再修复到全部通过。origin 加母群格矢也必须失败。
- Rust 新增方向别名与嵌入测试：SG225 `GM4-` 的 `C1/C2` 都是 #8 Cm，但基矩阵不同；
  SG177 `L1 C2` 必须是 #21；空白、`;`/`,` 别名保留分量次序，旧错误分量串必须拒绝。
  其它波矢分导测试改为钉完整 formatter 输出段，并补越界负例。
- 清理 `other_wave_vector_subduction` 函数、生成器与生成文件中遗留的 spinor 注释；
  明确 `DT`/`SM` 前缀只能给波矢族，不能恢复参数化波矢的数值。

### 对抗性审查（2026-09-20）发现与修复

四个独立 reviewer（数据语义 / Rust API / 生成管线 / 声明审计）只读复核，全部
发现均已在主线程复现后处理：

1. **P0：磁 isotropy 方向标签取错数组**。生成器用 `mag_iso_orderparam_pointer`
   （指向 163000 条 `mag_iso_orderparam`）去索引 per-record 的
   `mag_iso_orderparam_label`（16721 条），造成 12112 条落到 `"dir<code>"` 兜底、
   合计 15724/16721 条标签错误，并让 `magnetic_isotropy_subgroup_for_direction`
   选中错误方向的子群。已改为按记录直接取标签（该数组 0 空值、每个 irrep 内
   0 重复），并加两条门禁：per-record 长度校验 + 禁止合成标签；回归
   `magnetic_direction_selection_uses_the_per_record_label`（SG 9 `L1`：`P1`→UNI 48，
   `P3`/`C1`→UNI 3，基矢各异）与 `magnetic_direction_labels_are_unique_within_each_irrep`。
2. **P1：origin 契约过强**（第一轮结论，第二轮已反转为"约定已钉死"）：第一轮曾把
   `w_prim·P` 与官方默认输出的差异记为"未钉死约定"，第二轮用 `SET I ALL OR 1`
   证明差异就是 ITA **origin choice setting**，文档与 oracle gate 均已按新结论重写
   （见上一节）。第一轮"逐记录变化、非每 SG 常数"的措辞是错的：默认 setting 下
   它正是每 SG/每子群组常数，等于对应的 ITA setting 变换。
3. **P1：`subgroup_size` 溢出**：第一轮把 i32 行列式改成 **i64** 并不充分——i64
   本身对极端 i32 输入也会溢出（见证 `diag(2^21,2^21,2^22)`，真值 `2^64`：release
   返回伪 `SingularSubgroupBasis{det:0}`、debug panic）。第二轮改为 **i128** 行列式，
   `SubgroupSizeOverflow { determinant: i128 }` 现在携带真实行列式，并加回归
   `subgroup_size_is_total_for_extreme_bases`（含 `i32::MIN` 与极大奇异基）。
   同类加固：`k_vectors_agree` 对 `d = 0` 返回 false；
   `origin_shift_in_parent_conventional` 对 `d ≤ 0` 返回 `InvalidOrigin`；
   `format_*` 不再用 `unwrap_or(零)` 吞掉换算错误。
4. **P1/P2：分导表不完整**：`isotropy_subduce_subgroup` 即 Dir 列锚点（已暴露为
   `IdentitySubduction::direction_label`）；双值 `isotropy_w_subduce_*`
   （5756 条 / 1006 条记录）此前整族缺失，现由 `other_wave_vector_subduction()` 提供
   （语义见下：它们是**别的波矢**上的单值 irrep，不是 spinor）。
   （回归 SG 225 `W5` `S60`：9 标量 + `3 DT5, 3 SM3, 3 SM4`）。
5. **生成器门禁加固**：子群基行列式集合 {1,2,3,4,6,8,16,32}、origin 最简分数、
   分导条目的 parent SG 一致性（94271 条全部满足）、ISO→IRREPS 索引翻译改为
   双射 + (SG, 标签) 恒等校验、pointer 表与 per-record 数组的长度校验。
6. **文档纠错**：`SHOW FREQUENCY` 并非可运行命令（官方为 `SHOW FREQ [DIR]`）；
   oracle 覆盖为 6 种 centering（B 面心不在标准 setting 中）；`direction_label`
   前缀不是 `i(G)` 的简写；`isotropy.rs` 的 `origin_shift()` 改为返回 `Option`。

### 对抗性审查第二轮（2026-09-21）发现与修复

第二轮四个 reviewer（磁标签与分导 / origin 与文档 / 声明与测试质量 / 全表内部
一致性）针对第一轮修复本身复核。主线程逐条复现后处理：

1. **P1：`subgroup_size` 的 i64 行列式仍会溢出**（见上第 3 条）→ 改 i128 + 回归。
2. **origin 约定钉死**（见上第 2 条）→ 文档/oracle/Rust doc 全部改写；
   `scripts/verify_isotropy_oracle.py` 增加 `SET I ALL OR 1`、删除唯一 allowlist，
   42/42 origin 逐位相同。
3. **声明精度**：commit message 里"21 个既有数组全部逐字节不变"不成立——
   `MAGNETIC_ISOTROPY_SUBGROUPS` 正是 P0 修复对象（字段级：`direction` 变
   15724/16721，其余字段 0 变化）；正确表述是"20/21 不变，1 个为修复而变"。
4. **测试质量**：`ordinals_address_their_own_records` 与 `:267` 的比较是
   `T[i]==T[i]` 恒真；`double_valued_subduction_tables_tile` 只比长度；
   若干测试只断言 `!is_empty()`/范围。已改为**钉住具体值**：新增
   `pinned_ordinals_address_the_expected_records`（SG 16/139/221 的 ordinal 与子群号
   对照 `data_isotropy.txt`）、双值分导逐项比对 `IRREP_W_LABELS`/`..._SPACE_GROUP`、
   HNF 比较复现官方打印的 `diag(2,2,2)`、formatter 断言整行文本、
   `subgroup_size` 极端基回归。
5. **缺失的负例**：`SubgroupIndexOutOfRange`/`InvalidOrigin`/`SingularSubgroupBasis`/
   `SubgroupSizeOverflow` 此前无 variant 断言，现全部 `matches!` 断言（含 payload）；
   `DirectionAmbiguous` 在 pinned 数据下**不可达**（0 重复标签/描述串），文档已注明，
   并新增直接驱动共享选择器 `select_unique` 的单元测试，使该分支被真实执行。
6. **`IsotropyDirection::Descriptor` 的来源**（第三轮已修正，见下）：`dim = 3` 的
   `P1/P2/P3/C1/C2/S1` 现在直接取官方 `SHOW DIRECTION VECTOR` 的字符串；
   `P2/P3` 原先映射成 `(0,a,0)`/`(a,a,0)` 是错的（用户复核：221 `GM4+` 的
   `(a,a,0)` 应为 #12 C2/m、`(a,a,a)` 应为 #148 R-3），`C2` 还要按晶系分成
   立方 `(a,a,b)` 与三方/六方 `(a;b;a)`。`dim = 2` 与 `dim ≥ 4` 仍是 cryspglib
   内部记法（官方字符串按 irrep 变化，无法用 `(dim, free, label)` 表复现）。
   匹配时规范化 `;`↔`,` 与空白；磁记录只有 ISO 标签，`Descriptor` 在其上恒返回
   `DirectionNotFound`，均有回归固定。
7. **交付命令**：workspace 根不带 `-p` 的 `cargo test --release` 会因 sibling
   member `Rustb` 自身编译失败而 exit 101、0 测试执行；基线命令一律用
   `-p cryspglib`（见文件开头）。

### 对抗性审查第二轮补充（2026-09-21 晚）

第一轮 reviewer 的后续复核又发现/澄清了以下几条，均已复现处理：

1. **P0：`mag_bns_label` 词法误解析**（`parse_labels` 同时抓两种引号，把
   `"P-1'"`、`"Ia'-3'd'"` 里的撇号当成单引号定界符）→ 该节解析出 2314 个 token
   而不是 1651，索引整体位移，**15546/16721 条磁记录携带错误 BNS 符号**
   （UNI 6 打出 `'" "P_S1        " "P-1         " "P-11'` 而不是 `P-1'`）。
   已改为"双引号优先"的单一 alternation，并加长度门禁（必须 1651）、
   单词 token 门禁（无引号/空白）与**钉值回归**（UNI 3/6/1001/1651 →
   `P_S1` / `P-1'` / `P4/m'mm` / `Ia'-3'd'`）。重新生成后只有 `bns_label` 行变化，
   新 md5 见上一节；其它 20 个数组逐字节不变。
2. **`irrep_label_pg` 其实存在且精确**（4777 项，与 `irrep_label` 平行；仅在 Γ 块
   的 1313 条非空，与 `smodes_sample.out` 一致）。本文档早先写的"点群标签表缺失"
   是错的；准确的限制是：它按 (母群 SG, 母群 irrep) 索引，**无法**给
   `little_subduce_pg_irrep` 这类任意点群序号命名。旧 reader 会把它误解析成
   4793 项（同样被（1）修复），但该节目前无消费者，故没有 shipped 数组受影响。
3. **"C 心 primitive 基取向错误"是假阳性**：reviewer 用**primitive** 换算结果去比
   官方打印的**conventional** 基。正确关系是 `W·P_parent == P_sub·B_printed`
   （`P_sub` 在左，因为 `P_sub` 的行是打印基的组合系数；只有对称的 F 矩阵才与
   右乘一致）。修正后 A/C/F/I/P/R 六类全部通过；`verify_isotropy_oracle.py` 现在
   增加了**格相等**检查（把打印胞乘上子群 centring 后与换算基比较），体积/行列式
   检查看不出的转置错误会被它抓住；`parent_primitive_basis` 的 7 个矩阵也在 Rust
   测试里逐个钉住，并断言 `|det P| = 1/Z`。
4. **分导锚点不是"同一 irrep"**：94271/94271 锚点属于同一**母群 SG**，但其中
   15238 条指向**同一 SG 的另一个 irrep**（compound/高对称 irrep 合法共享子群），
   只有 79033/94271 落在同一 irrep 内；生成器门禁与测试都按"同一 SG"表述。
5. **磁 isotropy 表的空洞与陷阱**（16721 条）：230 个 Type-II（grey）UNI **完全
   没有记录**，所以 `magnetic_isotropy_subgroups()` 对它们只能返回空；
   1482/16721 条磁记录的 `direction` 在同母群 irrep 的常表里**不存在**
   （例如 UNI 3 `M1` 的 `C1`），因此不能按方向标签做磁↔常表 join；
   可 join 的 15239 条里只有 8887 条 basis 矩阵逐项相同，其余 6352 条是**同一格的
   unimodular 换基**（`|det|` 15239/15239 相同），按矩阵相等 join 会产生假不匹配。
6. **112 个母群 irrep（195 条记录）使用官方二进制不接受的旧 ML 拼写**
   （SG23 `W1W1` vs 紧凑 `W1WA1`，SG82 `P1P1` vs `P1PA1`）：`VALUE IRREP W1W1`
   打印空表，改用 `little_irr_full_label` 的紧凑拼写才有 4 行且与存储数据一致。
   `IrrepRecord::ml` 因此不保证是官方可接受的标签（文档已注明；oracle gate 的
   21 组用例不含它们）。
7. **`little_subduce_*` 的结构已经解开，但仍不可用**：索引空间是
   `little_irr_full_label` 的 **10294 个紧凑 little irrep**（不是 4777 个母群
   irrep，两者交集为空 0/5517）；`little_subduce_irr_pointer[i]` 给出该 irrep 块
   的 1-based 起始行；**块大小是每个空间群的常数**（SG221→14、SG225→12、
   SG230→8、SG1→1 …）；**每个块的最后一行恒为 `[(dim,1)]`**（dim =
   `little_irr_full_dim`，即 C1 恒等表示的分解）。载荷只有 (frequency, pg_irrep)
   对，**没有任何 SG/basis/origin/direction 键**，官方也没有任何命令打印它
   （`SHOW COMPATIBILITY/STAR/MODES/KDEGREE` 都不打印载荷），因此它无法与某个
   isotropy 子群关联 → 完整分导必须自行计算。

### 完整分导（母群 irrep → 子群全部 irrep + 重数）的实施配方

逐步执行以 [完整实现任务卡](docs/full-irrep-subduction-plan.md) 为准：该计划补充了
严格 data-Hall 来源、typed character 空间、精确分母、嵌入规范与磁母群输入约定。
下面的折叠 k 简式不能替代已验证仿射变换 `x_G = T x_H + o` 所给出的 `k_H = T^T k_G`。

数据里**没有**这张表（见上条第 7 点与 §4），必须自算。用户复核后确认第一版配方
不充分，修正如下（每一步都要有 oracle 或全表门禁）：

1. **母群操作必须取 ISO/data-Hall 帧**：`SymmetryOps::from_sg(sg)` 返回的是**第一个
   Hall setting**，不保证与 ISOTROPY 数据帧一致；要经
   `crate::irrep::generated_data::SG_DATA_HALL[sg]` 走 `canonical_hall_ops` 一类路径，
   并像 irrep/corep 现网代码那样做 Hall↔ISO 的字符重排。
2. **子群 H 在母群帧中的嵌入不能只靠 (W, origin)**：221 `GM3+` 的 `P1`→#123 与
   `C1`→#47 都是 `W = I`、`origin = 0`，但操作数分别为 16 与 8；`isotropy_basis` /
   `isotropy_origin` 只给格与原点，**不给点群部分**。必须把目标子群自己的 ISO 操作
   （按 `sg_H` 的 data-Hall）经 (W, origin) 变换进母群帧，再用**完整操作集包含 +
   SG 识别**验证嵌入（官方 `SHOW ELEMENTS`，需先 `VALUE DIRECTION <lab>`，可作 oracle）。
3. **setting 变换要自己扩展**：`irrep::wigner::find_setting_transform` 只在有限范围的
   unimodular 换基里搜索、且恒等基成功即提前返回，既不能承担 `det W ≠ 1` 的超胞嵌入，
   也不做标签规范化；要么扩展成"一般有理基 + 任意原点，候选必须通过完整 Seitz 集
   验证"，要么直接在母群帧内构造嵌入（第 2 步）。
4. **折叠 k 与字符**：`k_H = P_H⁻¹ W P_G k_G`（`P_* = parent_primitive_basis(*)`，全部
   有理数运算），在 `query::irreps_of(sg_H)` 里用 `k_vectors_agree` 找折叠 k；
   重数 `n_α = (1/|H_k|) Σ_{h∈H_k} χ_Δ(h) conj(χ_α(h))`。注意 `W = I` 且 Size = 1 时
   `k_H = k_G` 只说明 k 相同，不代表方向/子群相同。
5. **方向输入不要依赖 descriptor**：`dim = 2` 与 `dim ≥ 4` 的描述串是 cryspglib 内部
   记法（见下一节），引擎应接受 ISO 标签/记录序号，或在引擎内部自己算不变量子空间。
6. **现成回归 oracle**：`isotropy_subduce_*` 的 94271 条恒等分导必须与算出的"子群
   恒等表示重数"逐条一致（最强 gate）；另加 Frobenius 恒等式
   `Σ_G i(G)·dim(G)/k_G = |P_parent|/|P_sub|`（1895 条 Γ 记录精确成立，compound 标签
   按 ML 分量数 `k_G` 折算，否则 3543 行会被重复计数）；再以用户指定的
   **221 `GM4+` 凝聚、查询 `GM3+`** 作为首个端到端验收例。
7. **多臂分阶段、磁共表示随后**：任务 8a 已用归档 CIR 完整矩阵核对普通标量
   full-star 求值与折叠几何；任务 8b 接入普通标量母群重数，8c 扩展 compound 与
   realification 的 k/-k。磁表没有分导列，
   不能把普通群字符检查当作磁共表示的验收。

### 完整分导的任务 1-6 落地状态（2026-09-21）

按 `docs/full-irrep-subduction-plan.md` 逐任务推进，每个任务一次提交、显式文件列表：

- 任务 1 `56bc4ba`：`docs/subduction-conventions.md`（坐标/表示/来源/精度契约，含手算例）。
- 任务 2 `6a81a91`：`scripts/verify_isotropy_operations.py` + 10 用例 / 70 操作 fixture
  （`tests/data/isotropy/operations.{json,txt}`）+ 离线测试。
- 约定修正 `f5d67cd`：官方打印与 `ipoint_op` 的旋转是**行作用** `x' = x M`，引擎是列作用
  `x' = R x`，解码必须转置；判别证据是 SG 167 `GM3+` P1 → #15（唯一转置不闭合的记录）。
- 任务 3 `a9425ae`：`src/irrep/subduction.rs` 精确有理仿射/格层（T/o、L_G/L_H、
  `(L^T)^-1` 坐标映射、严格 `SG_DATA_HALL` 来源，230 SG 的 4425 个操作都在 1/12 网格上）。
- 任务 4 `bae3edb`：`SubgroupEmbedding`；冻结元数据键是 **(parent, subgroup, U, δ)**——
  只按子群号建键会让另一个母群“验证通过但把 irrep 标签配错”，这次由 stored
  identity-subduction 频率交叉检查抓出来。`δ` 的例子是 #126 需要 (1/4,1/4,1/4)
  （isotropy 记录与 Hall 表用了不同 ITA origin choice）。
- 任务 5 `50f18c3`：第一个完整 Γ 分解 `subduce_irrep(&h, probe_ml)`；
  黄金用例 221 `GM4+` P1 → #83，`GM3+` ↓ = `GM1+ ×1 + GM2+ ×1`（2 = 1+1）。
- 任务 6：compound 行按 `CompoundMetadata` 语义展开成复不可约成分
  （`DistinctComponentSum` → 两个 CIR 成分；`ConjugateRealification` → seed 与其共轭，
  各自独立重数），Gram/维数和/逐操作重建/来源去重都按复不可约语义检查。
  例：221 `GM4+`（3 维）↓ #83 = `GM1+ ×1` + compound 行 `GM3+GM4+` 的两个成分各 ×1。
  **复核修正**：原先的 `check_assembly` 用 `compound_selected_arm_view()` 的
  `block_trace` 去比对由同一对 constituent 组装的字符之和，是循环论证，已删除
  （连同只为它存在的 `InconsistentCompoundRow`）。独立证据改为
  `tests/compound_subduction_regressions.rs` 的物理模型：SG 83 `GM3±GM4±` 的
  `(Rxx+Ryy)` / `det(R)·(Rxx+Ryy)` 迹与 SG 23 `W1W1` 的平移本征值 −i/+i。

**Γ 全表清点（任务 6 验收要求）**：`frobenius_reciprocity_matches_the_stored_identity_subduction`
任务 8c 扩充 fixture 后给出
`Γ 记录 1895 | 冻结子群命中 243 | 已钉住 14 | 多候选歧义 199 | 搜索空间外 30 | 交叉检查错误 0`。
历史数字 1895 的准确含义是**Γ 凝聚记录条数**，不是“恒等式已验证的条数”；
任务 8c 当时只对 14 条被 oracle fixture 钉住的记录验证了 stored `i(G)` 与 Frobenius
`Σ_D dim(D)·mult(trivial_H, D|H) = [G_k : H_k]`，其余 229 条显式报
`AmbiguousEmbedding` 或 `NoValidEmbedding`，不猜。任务 9 负责从 oracle 生成全表
逐记录 setting 元数据（含一般 unimodular/shear 候选）。该测试保留旧子群范围作为
回归；当前真正全表的分母及已完成条数以任务 9 审计为准（见下文）。

### 分导任务 8a：完整星适配器（2026-09-21）

- `src/irrep/subduction_star.rs`（`irrep::subduction::star`）：普通标量的完整星诱导
  字符求值、完整 transporter 校验、子群倒格同点合并与子群 star 分组。DSH 实现，
  Codex 独立验证并集成；compound/spinor 仍显式拒绝。
- 全 4105 条普通标量记录已核对星完整性和 `χ(E) = selected_dim × arms = record.dim`。
  这不是全表分解验收，也不是全表非恒等操作的字符核对。
- 独立源矩阵 gate：`scripts/generate_subduction_star_fixtures.py` 从 checksum-pinned
  CIR 完整矩阵取迹（不调用诱导算法）；10 个记录、308 个操作及各自四种格平移，
  `tests/subduction_star_source.rs` 共 1232 次字符比较。另保留原有 59/538 恒等项 gate。
- 普通母群的小群分解和完整星重建见任务 8b，compound 母群及 realification 的
  k/-k 见任务 8c。现有
  `subduce_irrep_with_embedding` 对多臂仍返回 `UnsupportedMultiArmStar`。
  准确范围及复现方式见 `docs/subduction-conventions.md` §10。

### 分导任务 8b：普通标量完整星分解（2026-09-21）

- `irrep::subduction::star::decompose::subduce_full_star_with_embedding` 返回每个子群
  star 的精确 q、源行 k、star size、小表示维数、重数和真实 CIR 来源号。
  8b 支持普通母群及普通/`DistinctComponentSum` 子群目标；8c 扩展 compound 与
  `ConjugateRealification`。spinor、磁共表示仍显式拒绝。
- 对每个子群星搜索有数据的代表臂，只把折叠到该 q 的母群臂在 `H_q` 上求迹，
  复用字符内积求解器；随后用子群自身的行和 Hall 操作诱导所有目标，逐操作重建
  母群完整星限制。检查 `Σ multiplicity × little_dim × star_size`，缺数据不部分返回。
- Codex 独立源矩阵验收：13 个完整分解钉值、92 个嵌入操作上的原始矩阵迹。
  包括 221 → #12 的 `X5+` 含 `V1+ ×2`，以及 Size=2 的 139 → #126，
  `X1+` → 二维 `M1`、`N1+` → 二维 `R1`（star size 2）。
- 五个指定上下文共有 161 个普通探针全部成功：99 个与旧单臂入口一致、62 个多臂；
  79 个 spinor/compound 探针明确不在该清点的支持范围。负例覆盖错配上下文、
  删除 star/q/arm 与缺数据；SG 167 `F1+` 钉住必须搜索第二个代表点的分支。
- 扩展 stored-frequency gate：59 个冻结嵌入、2060 次普通探针对照（458 个正项、
  1602 个零项），其中 1522 次为非 Γ 探针。15 个缺数据组合明确钉住：
  ordinal 13345/13346/13351 的 `W1`–`W5`，折叠 q 不在 #8 的离散表中；
  不计入成功分解。原有 59/538 Γ 对照保留。
- 这仍不是任务 9 的逐记录 setting 覆盖或全表 94271 条恒等项验收。
  详细契约见 `docs/subduction-conventions.md` §11。

### 分导任务 8c：compound 完整星及 k/-k（2026-09-21）

- DSH 负责实现，Codex 负责来源审计、独立矩阵 fixture、集成验收与提交。
  `star::scalar_star::ScalarStar` 按冻结来源展开复成分，保留 CIR 身份和共轭标记；
  `OrdinaryStar` 继续只接受普通记录。共轭作用于完整求值（含 Bloch 相位），折叠时
  重合臂保留各自成分身份。完整星分导入口复用同一 Gram/重数/重建求解器。
- 子群 realification 成分用完整 Seitz 操作搬到共同 q。仅对同一来源配对、单位
  范数且逐操作相同的 seed/共轭合并；母群始终保留两份。#19 `R1R1` 自限制是
  二维 CIR 559 重数 2；#45 `W1W1`/`W2W2` 是小维数 1、星大小 2、重数 2；
  #23 `W1W1` 是 k/-k 两个星，各重数 1。167 `GM3+` P1 → #15，`T1T2` → `M1 ×2`。
- Codex 复核收紧等价门禁：内积接近 1 不足以合并，必须逐操作相同；Gram 对角元
  的误差阈值与共享求解器一致。永久反例 `near_unit_overlap_does_not_replace_pointwise_character_equality`
  固定了内积误差约 2.5e-9、逐项误差约 1e-4 时仍须拒绝的情形。
- 返回 `parent_source_identity()`；`parent_irnumber()` 对普通记录为 `Some(id)`，
  compound 为 `None`。`stored_k()` 指复成分有效 k，允许是源行的 -k。
- `generate_subduction_compound_fixtures.py` 从 checksum-pinned CIR 原始完整矩阵
  取迹；17 来源、12 compound 的永久测试包含 928 次逐复成分、464 次物理和、
  6 个分解钉值和 28 次完整重建。#23 中心化平移的 -i/+i 分别钉住，防止总和
  抵消掩盖相位反号。
- 九个固定上下文逐探针清点：216 个普通、24 个 compound 完整分解成功，无缺失；
  157 个 spinor 未支持且未计为成功。四个自身嵌入的 78 个标量探针还逐项核对
  自限制保持来源身份及正确重数。
- 全 672 条来源/臂表达式审计：519 distinct，112 异星 realification，41 同星
  realification。41 条同星来源另以原始完整字符及有限平移相位类作 1484 次共轭
  等价检查；这不等于全部 672 条非恒等字符的生产实现都已核对。
- 四个官方自限制嵌入 (19,19)、(23,23)、(45,45)、(83,83) 使用已核实的 I/零原点；
  操作 oracle 为 14 用例 / 90 代表。无通用 identity setting 绕过；#23 `W1W1` → #22
  官方不打印操作行，未擅自冻结该嵌入。
- 新增 stored-frequency gate 在 69 个冻结嵌入中比较 78 次 compound 恒等项，均为
  零项，64 次非 Γ，无缺失。普通 59/2060、Γ 59/538 的既有 gate 保留。
  下一步是任务 9 的逐记录 setting 与全表验收；磁、spinor、离散表缺失的 k 仍未实现。
  详细契约及覆盖边界见 `docs/subduction-conventions.md` §12。
- 本轮验收：release lib `380 passed / 4 ignored`、integration `117 passed`、doctest
  `27 passed`；严格 all-target clippy 通过（workspace 既有 manifest 警告仍在）。
  Python 离线 `42 + 2` 测试、几何 oracle `48 行 / 26 描述串`、操作 oracle
  `14 用例 / 90 代表`、两套 CIR fixture 重生成一致性检查全部通过。

### 分导任务 9 第二轮：embedding 全覆盖（2026-09-21 深夜）

第一轮结束时 95 条记录被引擎拒绝、1,698 条 hard_failure。第二轮把它们压到
**embedding 15,239/15,239（0 拒绝）、hard_failures 771**。两处根因：

1. **引擎 bug（本轮最重要）**：`SubgroupEmbedding` 用 `W·P_parent` 当子群平移格，
   而它实际校验的仿射映射是打印基 `B = P_sub^-1·U^-1·W·P_parent`。两者只有在 `U`
   幺模时相同；第一轮为少量单斜记录冻结了**分数** `U`，于是这些记录用错误的格去约化
   陪集代表元、把明明复现官方胞的约定判成失败。改为「格 = 候选自身映射下子群格的像」
   `U^-1·W·P_parent` 后：拒绝 95 → 20、**engine error 760 → 0**、hard_failures
   1,698 → 934。幺模 `U` 下这是同一个格，所以既有结论不变。
2. **child shift 的第二条推导路线**：`derive_shift_both.py` 同时尝试两种帧差，各自
   独立送引擎校验——`-(B^T)^-1 (o_OR1 - o_OR2)`（ITA origin choice，覆盖 2,133 条）
   与 `(B^T)^-1 (o_printed - o_stored)`（记录帧差，额外 172 条，正是单斜与紧凑标签
   的残余）。接受 2,305/2,327；其余用引擎校验过的搜索值，19 条显式 override。
   结果 embedding 15,238/15,239，最后一条（ordinal 283）用第二条路线的一次
   4-候选读数也通过（`(B^T)^-1(o_p - o_s)` 正号），全表 15,239/15,239。

全表审计：存储恒等正项 93,720 通过 / 391 不匹配 / 0 不可用；Γ Frobenius
1,895/1,895；absent_positive 380；embedding 15,239/15,239；仍缺 14,713 条
（折叠后的子群 k 不在随包离散表里）与 5,756 条 w 条目缺 k 参数。

**剩余 771 条已定位为「不是 setting 问题」**：`examples/trace_embedding.rs` 打印
单条记录的格、变换与全部映射陪集代表元；对 ordinal 12471（SG 221 `X3+` `P2` → #125，
stored 频率 1、引擎 0）**16 个映射代表元与官方 `SHOW ELEMENTS` 搬进母群帧后模母群格
逐项完全相同**，且 16 个旋转互不相同。所以嵌入是对的，分歧在子导块的
**恒等重数求值**（`parent_character_of` / `solve_character_block`）。所有失败 ordinal
的 `size > 1`（2:105、4:55、8:20、32:16、6:2），size = 1 的 Γ 记录全部通过
Frobenius 1,895/1,895，指向超胞/折叠 k 路径上「代表元带非零格平移时的 Bloch 相位」。

**决定性判据（下一轮入口）**：198 条失败 ordinal 中有 **178 条是在自己的凝聚 irrep 上
失败的**——存储表说凝聚 irrep 含子群恒等表示 1 次，引擎算 0。这一条不需要 oracle
就能判定是 bug：某方向之所以以 D 为凝聚 irrep，正是因为 D 的分导包含子群恒等表示。
所以问题在 `subduce_full_star_with_embedding`（完整星适配器），不在冻结表；下一轮
应在该适配器内先加一条**永久门禁**直接断言这个条件，而不是只与存储频率比对。

第三轮把这条线索推到底，结论需要修正上面的猜测（勿再引用"就是适配器 bug"）：

- 新增诊断 `examples/{trace_subduction,dump_character_row,dump_sg_rows,trivial_content,
  scan_character_norm}.rs`，全部只读、幂等、可离线复算。
- **折叠约定与存储表一致**：ordinal 58（SG 5 `V1`→#1）折叠出 `GM1` 与 `X1` 两个子群
  k 点，二者相差子群自身倒格矢；存储表也只记 1（记在 `GM1`），不是折叠求和。所以
  "按子群列表 k 点展开"是双方共同约定，审计的读法没错。
- ordinal 12471 上引擎**自洽**：`reconstruction` 逐项误差 2.4e-16，`<χ,χ>` 与
  Σmult² 一致（2 = 2），两边的 Frobenius 总量都等于 index 12；分歧只在**同一个星里
  哪些 irrep 带恒等成分**（引擎 `{X1-,X2-,M1+}` vs 存储 `{X3+,X4+,M4+}`）。
- 该记录的存储行带 `domain` 号 1 与 4（X4+ 是 domain 4），审计把所有 domain 的行
  混在一起比，这部分是**域（共轭子群）混比**；但 domain-1 子集本身也仍不一致，
  所以不能只用域解释。
- `scan_character_norm` 报 3,030 条 `<χ,χ> != Σmult²`；这不是"字符非法"，而是
  展开的子群 k 点粒度造成的（同一子群 irrep 被拆到多个子群列表 k 点上），
  折叠后才成立——已写进该 example 的文档，别把它当 bug 门禁使用。

**第四轮（2026-09-21 深夜）把 hard_failures 从 771 压到 60**，靠的不是改适配器，而是
三处"帧"的问题：

1. `SubgroupEmbedding` 的 `subgroup_lattice` 字段原先一直存 `W·P_parent`，而校验用的是
   候选自身映射推出的格；`U` 非幺模时两者不同。已改为存候选的格。
   （此前只把 `validate_candidate` 的参数换掉了，字段没换——这是个漏改。）
2. **每条记录都必须落在官方打印的 origin 上**。`delta = (B^T)^-1(o_printed − o_stored)`
   此前只为"引擎拒绝过"的记录推导；但两个位置都可能是合法子群，引擎的校验区分不了，
   冻结了非官方的那个就会把恒等成分挪到星里别的 irrep 上。新增
   `derive_shift_recorded.py`（**不需要 oracle**，只用 census 数据）对全部 1,057 条
   origin 不符的记录推导，引擎接受 523 条。最小见证 ordinal 27（SG 3 `A2`→#3）：
   `delta = 0` 时引擎落在 `GM2`、恒等成分 0；加上 recorded-frame 位移后落在 `GM1`、1 ✓。
3. **子群 Hall 行的 ITA origin choice 也要主动推导**，即使 `delta = 0` 能通过校验。
   对审计仍点名的 107 条重新推导两条路线，得 103 条被接受（97 origin-choice、
   6 recorded-frame）。最小见证 ordinal 1197（SG 48 `R1+`→#70）：`delta = 0` 时引擎报
   `GM1-`，官方是 `R1+`。

审计演进：恒等正项通过 93,720 → **94,081**、不匹配 391 → **30**、absent_positive
380 → **30**、hard_failures 771 → **60**；embedding 15,239/15,239、Γ Frobenius
1,895/1,895 不变。

**剩余 60 行 = 16 条记录**（SG 5/12/15/67/68 与 13090/13106），它们的存储 origin 与
打印 origin 相差**母群 cell choice**；`SET I <sg> CELL n` 会改变这些母群的 direction
集合，记录不再一一对应，需要另找途径解析母群 setting。

**第五轮（2026-09-21/22）把全表审计做到 `VERDICT clean`**：embedding 15,239/15,239、
存储恒等正项 **94,111 通过 / 0 不匹配 / 0 假阳性**、Γ Frobenius 1,895/1,895、
`hard_failures=0`，提交为 `fe2fd05`。三处修正：`SubgroupEmbedding.subgroup_lattice`
改存候选自身映射推出的格（此前字段没跟着 `validate_candidate` 一起改）、
`derive_shift_recorded.py` 对全部 1,057 条 origin 不符记录（不只引擎拒绝过的）推导
记录帧位移、以及对审计点名的 107 条重新推导子群 Hall 行的 ITA origin choice。
剩余 60 行 = 16 条记录（SG 5/12/15/67/68 与 13090/13106）由后续轮次解决。

**第六轮（2026-09-22）：恒等内容第二条精确路径，普通恒等分导表范围内闭合。**

审计仍报 14,713 条 probe `uncomputed_missing_data`（另有 160 条属于存储正项），
原因是**折叠出的某个子群星没有随包离散 k 数据**；`trace_subduction` 新增的
折叠星转储（失败时打印每个子群星的全部 q、模子群倒格的余数、是否 Γ，以及子群
表的 k 点）显示：ordinal 10027（SG 196 `W1` `P2` → #24）的探针 `W1` 折叠出 3 个子群
星，其中 2 个（q = (-2,-1/2,0) 与 (0,-1,1/2)）不在 #24 的离散表里，**第 3 个 q =
(1,0,-1) 正是子群 Γ 点**，恒等重数 1，与存储频率 1 一致。

于是新增引擎入口（`src/irrep/subduction_star_decompose.rs`）：

- `trivial_content_with_embedding(subgroup, embedding, probe) -> TrivialContent
  { total, by_label, gamma_stars, skipped_stars }`：只回答**恒等重数**。证明要点：
  子群格平移 `t` 在任何 `q` 表示上作用为 `exp(-2πi q·t)`，恒等表示作用为 1，故共有
  不可约成分要求 `q = 0` 模子群倒格（含 centering 消光）；因此非 Γ 折叠星对恒等
  重数的贡献恒为 0，跳过它们**精确**而非近似。Γ 块仍走完整分解同一套 `build_block`
  与冻结 child origin。`total`（按冻结 CIR 来源号）与 `by_label` 必须一致，否则
  `TargetSourceMismatch`；子群没有唯一恒等 Γ 行时 `MissingChildTrivialIrrep`，绝不
  返回 0（`every_space_group_has_one_trivial_gamma_row` 对 230 个 SG 钉住该行存在）。
- 完整入口 `subduce_full_star_with_embedding` 的契约不变：缺子群数据仍报
  `MissingChildStarData`、绝不部分返回，`TotalDimensionMismatch` 仍要求块覆盖整个
  母群星。

审计把探针结果分成 `full_success` 与 `identity_only` 两类，**两类都与存储表逐条比较**。
全表运行 452 s、`--require-complete` 退出 0：

| 项目 | 第六轮结果 |
|---|---|
| embedding | 15,239 / 15,239 |
| probe 结果 | 351,547 完整 + 14,713 恒等-only = 366,260 全部有精确结果；0 缺数据 / 0 错误 / 0 embedding 不可用 |
| 存储恒等正项 | **94,271 / 94,271 通过**；0 不匹配、0 假阳性（160 条由此前的 missing 变为恒等-only 通过） |
| 未存储项 | 271,989 全为 0（引擎 114,770 + 几何 157,219） |
| Γ Frobenius | 1,895 / 1,895 |
| 生产自检 | 维数/整数重数/重建/CIR 来源不匹配全部 0 |
| `hard_failures` | 0 |

永久回归：`tests/subduction_identity_regressions.rs` 的
`identity_only_content_answers_probes_without_full_child_data`（SG 196 四元组
(1,1,1,2) 与 L1 的无 Γ 星情形）与
`identity_only_content_agrees_with_the_full_decomposition_and_covers_the_pinned_set`
（59 个冻结上下文：2,060 个 probe 上两条路径**逐条相等**，另 15 个 pinned 缺数据
probe 由恒等-only 精确回答）；单元测试另钉住 230 个 SG 的恒等 Γ 行与 SG 221 全探针
一致性。

**第七轮（2026-09-22）：小群特征标解码的进展与未决问题（尚未提交可用的解码器）。**

为了真正算出那 5,756 个频率，本轮开始解 `data_little.txt` 的特征标/矩阵段。已确认的
结构（可直接复算）：

- `little_ops` = 每 (SG, k 槽) 12 个操作 × 4 整数（操作码 + 3 个平移），
  298080 = 6210 × 48；每槽实际操作数在 `little_ops_count`（6210）。
- 矩阵数据是**两级指针**：`little_irr_full_matrices_irr_pointer`（10300，每个 little
  irrep 一项，1-based，指向下一张表）→ `little_irr_full_matrices_pointer`（124000，
  每个 (irrep, 操作) 一项，1-based，指向数据）→ `little_irr_full_matrices`
  （2,220,000 个整数）。SG 2 的实例：irrep idx9 `GM1+` → 操作偏移 [11,12] →
  数据值 [1,2]；idx10 `GM1-` → [13,14] → [1,1]；idx11 `Z1+` → [15,16] → [2,1]。
- **未决**：(a) 值的编码不是简单的 ±1（同一批数据里还出现 3..8，直方图 2:8501、
  1:6472、3:3247、4:1172、5..8 各 152），需找出「值 → 根/矩阵元」的映射；
  (b) 指针与 irrep 的下标对齐存在系统性 off-by-one：按 `ip[i]..ip[i+1]` 取，
  与 shipped `CHARACTERS` 的**多重集**比较只有 SG1 6/8、SG2 5/16 命中；整体后移
  一个 irrep 则 SG1 5/8、SG2 8/16，说明块内 irrep 次序与标签表次序不完全一致；
  (c) 操作次序（`little_ops` 的 12 槽顺序 vs shipped 行的 PIR 次序）未对齐，
  所以现在只能比多重集，不能比逐项。**在这些对齐问题解决前不要用这套解码去
  宣称任何 w 频率**；审计的 `--require-w-complete` 门禁继续生效。

对照来源：`src/irrep/generated_data.rs` 的 `CHARACTERS` + `_char_start`/`_char_count`
（SG 2：`GM1+ = [1,1]`、`GM1- = [1,-1]`、`Z1± = [1,±1]`，与官方表一致，可作独立 oracle）。

**第八轮（2026-09-22）：排除了「次序错位」假设，把问题收敛到值编码本身。**

本轮把上一轮的三条未决项各自查了一遍，结论如下（都可复算）：

1. **块内 irrep 次序与标签表次序一致，不是错位**。逐个核对 (SG, k) 块：SG 2 k1 的
   12 槽数组 `little_irr_label` = `'1+'`,`'1-'` ↔ `little_irr_full_label` =
   `'GM1+'`,`'GM1-'`；SG 1 k3 = `'1'` ↔ `'X1'` ✓。`little_irr_order` /
   `little_irr_old`（10300）不是置换（前者是恒等，后者只是把不在旧表的条目置 0，
   如 SG 1 的 `GP1`），`little_irr_old_map`（4777）只是「旧表 → 新表」的映射。
   因此上一轮「后移一个 irrep 命中率更高」只是巧合，**不能再用位置平移去找对齐**。
2. **`little_irr_full_matrices` 不是字符表**。SG 2 的两个 Γ irrep 解码为
   `GM1+ = [1,2]`、`GM1- = [1,1]`，而 k2（Z）的两个是 `Z1+ = [2,1]`、
   `Z1- = [1,2]` —— **两个不同的 irrep（`Z1+`、`Z1-`）解出同一个多重集 {1,2}**，
   但它们与 shipped `CHARACTERS` 的 {+1,+1} / {+1,-1} 不同 ⇒ 数组里的 1/2
   不是 ±1 字符，而是**编码**（矩阵表索引或根码），必须配合 `little_table` /
   `little_irr_table` / `little_irr_real*` 才能还原。
   SG 1 的旁证：k 点 X1、R1 解出 `[2]`，而 shipped 字符是 `[+1]`；同一个
   aP 块里 Z/U/V/Y/T 解出 `[1]` —— 差异的确切含义仍未定。
3. **`little_table_pointer` 不是偏移表**（6210 项，取值只有 0/1，是「有无表」标志），
   `little_table`（22400）的布局需要单独解码；`little_irr_table_pointer` 是稀疏表
   （10300 中仅 1512 非零，块大小 16..432），两者都不是现成可用的字符来源。

因此下一轮的入口是明确的：先解 `little_table` 与 `little_irr_table` 的布局，
用它把 `little_irr_full_matrices` 的编码值还原成根/矩阵元，再用 shipped
`CHARACTERS`（4,777 条主表 irrep）做逐项 oracle；**在此之前不得用该数组宣称任何
w 频率**，审计的 `--require-w-complete` 门禁继续生效。

**第九轮（2026-09-22）：绕开特征标，先钉死「几何臂」这条路线。**

新增只读诊断 `examples/w_arm_count.rs`（`w_arm_count <ordinal> <label> <vx> <vy>
<vz> [<den>]`）：取该记录的冻结 embedding，把直线方向 v 在母群点群下生成 12 个臂、
逐个折叠 `q = T^T v'` 并用**子群自身**的倒格判定是否落在 Γ，同时打印该记录的存储
频率。三条结论：

1. **帧已确定**：`little_k` 的方向在母群 **conventional** 倒格基里，必须先转成
   母群 **primitive** 分数坐标再折叠。ordinal 13824（SG 225 → #1）conventional
   读法 12/12 臂全落在 Γ，primitive 读法才是非退化的；所有用 conventional 直接
   折叠的计数都必须丢弃。

> **更正（2026-09-23，R6.1 实测；本条与第十二轮一起看，勿再引用上面的"必须转成
> primitive"）**：第十一轮已把 12 臂的根因定位为**约化格用错**（conventional 旋转
> 配 primitive 帧的格），第十二轮修好后两个帧读法都给出 3 个臂。现网实现（R6.1
> `subduce_line_at_parameter`）**全程在母群 conventional 倒格坐标下**：
> `direction`、pinned `little_k`（SG 196 `X1 = (0,1,0)`、`L1 = (1,1,1)/2`）与冻结
> little 群操作都是 conventional，`fold_wave_vector` 直接作用在 `t·direction` 上，
> 没有任何 primitive 换算。**再更正（2026-09-23 晚，R6.2 monodromy 步）**：R6.1 曾把
> `k` 约化进 `Lattice::new(exact_primitive_basis(parent)).reciprocal()`（对 pinned
> `t = 1/4` 零位移），这一步**已被撤销**——冻结表是 `k = Γ` 处的 `D`，参数进 Bloch
> 因子，约化等于换一条带；参数步的正确语义是 monodromy 像
> `decompose(α, t + n) == decompose(M_{nv}(α), t)`。细节见
> `docs/subduction-conventions.md` §16 与 `docs/subduction-r6-plan.md` §4。
2. **锚点：child = #1（P1）时频率 = 源的 full-star 维数**。ordinal 13824 的存储行是
   `6 x DT1..DT4`、`12 x DT5, SM1..SM4`，与 little 表的 dim 6/12 逐项一致；这正是
   「P1 上恒等表示重数 = 维数」的必然结果，可作为公式的基准点。
3. **频率不是裸臂数**。SG 196（point group 23，|T| = 12）的 ⟨110⟩ 线在 primitive
   帧下 4 个臂落在子群 Γ，而存储频率是 **1**（ordinal 10030 → #18，DT1/DT2/SM1
   都是 1）；ordinal 10033 → #16 的 DT1 存储 2、SM1 存储 1。所以折叠后的臂还必须
   按**子群自身的点群**（模子群倒格）并类：4 个臂若同属一个子群轨道就贡献 1
   （10030 ✓），分成两个轨道就贡献 2（10033 ✓）。下一步就是把这个轨道计数和小群
   表示重数 m 一起实现，并用 5,756 行全表核对；在此之前仍不宣称任何频率。

**第十轮（2026-09-22）：子群轨道计数原型，2/4 抽样命中，缺口正是小群重数 m。**

`w_arm_count` 现在还会：把直线方向在母群点群下的像按「同一条线（差 ±）」去重成臂集合，
对落在子群 Γ 的臂再用**子群自身的点群**（`embedding.representatives()` 的旋转）做轨道
并类，打印 `arms | folding to child Gamma | H-orbits of those`。实测：

| 记录 | 子群 | 存储频率 | prim 帧（臂/落 Γ/轨道） |
|---|---|---|---|
| 10030 DT1 | #18 | **1** | 12 / 4 / **1** ✓ |
| 10030 SM1 | #18 | **1** | 12 / 4 / **1** ✓ |
| 10033 DT1 | #16 | **2** | 12 / 4 / **1** ✗（差因子 2） |
| 10032 DT2 | #18 | **2** | 12 / 4 / **1** ✗（差因子 2） |
| 13824 SM1 | #1 | **12** | 12 / 12 / **12** ✓ |

结论：轨道计数在 child = #18 与 child = P1 上正确，但在 #16/#18 的部分记录上系统性地
少一个因子 2 —— 即「每个轨道的小群表示重数 m」（Mackey 双陪集公式里
`mult(trivial_{H ∩ sG_k s⁻¹}, W^s)`）不能一律取 1。

**第十一轮（2026-09-22）：用维数守恒抓住臂集合本身的错误。**

给 `w_arm_count` 加上「按母群倒格 + ± 去重」后（`line_key`），臂数仍是 **12**
（说明那 12 条线确实互不等价 mod 母群倒格），但这条与**维数守恒**矛盾：
`full-star dim = 星大小 × 小群维数`，SG 196 的 `DT1` dim = 6 ⇒ 星大小 ∈ {1,2,3,6}
⇒ 不可能是 12。根因是**帧混用**：母群点群旋转来自 `symmetry_operations_of`（母群
**conventional** 基），而直线方向是 prim 帧的 (1/2,1,1/2)，两者直接相乘是错的。
修法只有两条，二选一：

* 全部在 **primitive 帧**做：旋转先相似变换 `R_prim = P^{-T} R_conv P^T`，臂按
  `Lattice::new(P).reciprocal()` 约化；
* 或全部在 **conventional 帧**做：旋转直接用，臂按母群 conventional 倒格（= Z³ 加
  centering 消光）约化，折叠前再把臂转成 prim。

**第十二轮（2026-09-22）：帧修好，公式结构钉死，只剩小群重数 m。**

按第十一轮的方案修帧：两个读法各用**自己的**约化格 —— conventional 帧用
`Lattice::new(P).reciprocal()`（P = 母群 primitive 基在 conventional 坐标下），
primitive 帧用 `Lattice::integer()`（prim 分数坐标下晶格就是 Z³）。结果两个读法的
臂数都变成 **3**（3 | dim 6 ✓，自检通过；第十一轮的 12 臂是约化格用错导致的）：

| 记录 | 子群 | 存储频率 | prim 帧：臂 / 落 Γ / H 轨道 |
|---|---|---|---|
| 10030 DT1 / SM1 | #18 | 1 | 3 / 1 / 1 |
| 10033 SM1 | #16 | 1 | 3 / 1 / 1 |
| 10031 DT1, 10034 DT1 | #18 | 1 | 3 / 1 / 1 |
| 10033 DT1, 10032 DT2 | #16 / #18 | **2** | 3 / 1 / **1** |
| 13824 SM1 | #1 | **12** | 3 / 3 / 3 |

**结构因此确定**（Mackey 双陪集）：

```text
frequency = Σ_{折叠到子群 Γ 的母群臂的 H-轨道}  m_orbit,
m = mult(trivial_{H ∩ sG_k s⁻¹}, W)
```

* P1 锚点自洽：3 个臂 × m = dim(W) = 4 ⇒ **3 × 4 = 12 = 存储频率** ✓（也用
  `dim = 臂数 × 小群维数` 反过来钉住 little dim：DT1 6/3 = 2、SM1 12/3 = 4 ✓）。
* #18 的 DT1/SM1：1 轨道 × m = 1 ⇒ m = 1 ✓。
* 10033 DT1 / 10032 DT2：1 轨道但存储 2 ⇒ **m = 2**（该直线小群表示在
  `H ∩ G_k` 上含恒等表示两次）。

所以现在**唯一的未知量就是 m**；几何部分（臂集合、落 Γ 判定、H 轨道、帧与约化格）
已经全部对齐，且每次计数都可先用 `dim / 臂数` 是否整除来自检。m 的求法两条路：
(i) 完成 little 表特征标解码后直接算 `mult(trivial, W|_{H∩G_k})`；
(ii) 若这些直线小群表示都是某个 1 维表示的单式诱导（monomial），m 可由陪集结构
直接数出来 —— 这条更省事，值得先试。

**第十三轮（2026-09-22）：`little_subduce_*` 的载荷被解出一半，且给出了新的 m 路线。**

对 SG 196 的直线 irrep 直接读 `little_subduce_*`（`little_subduce_irr_pointer[i]` →
`little_subduce_pointer` → `little_subduce_frequency` / `little_subduce_pg_irrep`）：

| irrep | full_dim | (pg_irrep, frequency) | Σ freq·dim(pg) |
|---|---|---|---|
| DT1 | 6 | (1,1) (2,1) (3,1) | 1+2+3 = **6** ✓ |
| DT2 | 6 | (3,2) | 2·3 = **6** ✓ |
| SM1 | 12 | (1,1) (2,1) (3,3) | 1+2+9 = **12** ✓ |

即载荷是**母群 full-star 表示按母群点群 irrep 的分解**（点群 23 的 pg 序号 1/2/3 =
A(1 维)/E(2 维)/T(3 维)），并且满足
`Σ frequency × dim(pg_irrep) == little_irr_full_dim` 这条**可检查的不变量** ✓。
这条路线比解码 2.22M 个整数矩阵编码更省：有了 V（full-star 表示）按点群 irrep 的
分解，再用点群特征标（标准、可自造）与嵌入里 H 的点群，就能算
`mult(trivial_H, V|_H)`，其中 W 的贡献可由诱导关系从分解倒推。

**第十四轮（2026-09-22）：中间层对齐，块结构门禁通过。**

按上一轮的入口逐行走了 `little_subduce`：`little_subduce_irr_pointer[i]` 给出 irrep i
在**行表**（`little_subduce_pointer` / `little_subduce_count`，各 47000 项，索引口径
是「每**行**一项」而不是每 irrep 一项）中的起始行，一个 irrep 占
**blocksize(SG) 行**（SG 196 = 8 行；DT1/DT2/SM1 的连续指针差都是 8 ✓），每行再
指向 105000 项的 (`little_subduce_pg_irrep`, `little_subduce_frequency`) 载荷。

**修正第三轮以来的一处读法**：块的最后一行不是「`[(dim,1)]`」，而是
**`[(1, full_dim)]`** —— 即 pg 序号 1（各子群上下文里的恒等/一维表示）配重数
= `little_irr_full_dim`。证据：SG 196 `DT1` 的最后一行 `[(1,6)]`、`DT2` `[(1,6)]`、
`SM1` `[(1,12)]` ✓。

**门禁**：对每个能解析出块的 little irrep，检查「最后一行 == [(1, full_dim)]」——
**3929 条通过、5 条不匹配**（那 5 条是 SG 1 前几个 irrep，指针是 0 哨兵、
行表读成空 ✓），0 条缺失 ✓。即中间层的索引口径已经对齐，可以放心地按
「irrep → blocksize 行 → 每行 (pg_irrep, frequency) 分解」来读。

每行的点群上下文不同（首行/末行用母群点群维数时 Σ freq·dim 才等于 full_dim：
DT1 首行 A+E+T = 6 ✓、DT2 首行 2T = 6 ✓），所以倒推 m 时**必须先确定行与子群
上下文的对应**，这仍是下一步。

**第十五轮（2026-09-22）：`little_subduce` 的行语义定型 —— 它很可能就是 w 频率的来源。**

把第十四轮的行数据与第十二轮的几何结果对起来看，得到一条自洽的模型：

> 每行 = 该 little irrep（full-star 表示 V）在**某个子群点群上下文**下的分解
> `(pg_irrep, frequency)`，其中 `pg_irrep = 1` 是该上下文里的一维/恒等表示；
> 于是 **w 频率 = Σ over「折叠到子群 Γ 的臂的 H-轨道」of（该臂上下文那一行的
> pg_irrep=1 的频率）**。

证据（都可复算）：

* SG 196 `DT1` 的 8 行里，pg=1 的频率分别是 1,1,1,1,2,2,4,6；而 SG 196 `DT1` 的
  32 条存储 w 频率取值集合是 **{1,2,3,4,6}** ✓ —— 4 和 6 就是某两行本身的值，
  3 = 1 + 2（两个轨道落在不同上下文的两行上）✓，这与「按轨道求和」完全吻合；
* 第十二轮已经证明几何侧只有 1 个 H-轨道（10030 → 1 ✓、10033/10032 → 2 ✓），
  即模型只需从**有限个行**里按上下文挑一个值（或跨轨道求和），不存在连续自由度；
* 行的上下文可以由**已知的 full-group 分解**反过来标定：DT1 的首行给出
  V = A + E + T（母群点群 23 的标准 irrep），把 A+E+T 限制到每个子群点群类型
  （C1/C2/C3/D2/T …）用**标准点群特征标表**就能算出该子群应有的分解，
  再与 8 行逐一比对即可把「行 ↔ 子群点群类型」钉死。

**第十六轮（2026-09-22）：把 8 行逐行摊开，行 ↔ 上下文只差最后一步。**

SG 196 的 `GM1`（指针 0 = 哨兵，块读出来是垃圾，**不能**用它做例子）/`DT1`/`DT2`/`SM1`
八行全表（`Σf·dim` 用母群点群 23 的维数 A=1,E=2,T=3）：

| 行 | DT1 | DT2 | SM1 | Σf·dim vs full_dim |
|---|---|---|---|---|
| 1 | (1,1)(2,1)(3,1) | (3,2) | (1,1)(2,1)(3,3) | 6/6, 6/6, 12/12 ✓ |
| 2 | 同 1 | 同 1 | 同 1 | ✓ |
| 3 | 同 1 | 同 1 | 同 1 | ✓ |
| 4 | 同 1 | 同 1 | 同 1 | ✓ |
| 5 | (1,2)(2,2) | (1,2)(2,2) | (1,4)(2,4) | 6/6, 6/6, 12/12 ✓ |
| 6 | (1,4)(2,2) | (1,2)(2,4) | (1,6)(2,6) | 8/6, 10/6, 18/12 ✗ |
| 7 | 同 6 | 同 6 | 同 6 | ✗ |
| 8 | (1,6) | (1,6) | (1,12) | 6/6, 6/6, 12/12 ✓（末行标记） |

三条可复算的结论：

1. **行 = 上下文**：1–4 行在三个 irrep 上逐字相同（同一上下文重复 4 次），5 行彼此
   同型，6–7 行同型，8 行是标记 —— 即 blocksize 8 = 7 个上下文 + 1 个标记。
2. **每行用自己上下文的点群维数**：1–5、8 行用母群维数 (1,2,3) 时
   `Σ freq·dim = full_dim` **全部成立** ✓；6、7 行不成立（8/6、10/6、18/12），
   但若该上下文的一维表示维数是 (1,1)（C2/Ci/D2 类）则 6/6、12/12 ✓ 成立 ——
   所以「行 ↔ 上下文点群」的判定标准就是**这行在哪个维数表下配平**，这是一条
   纯算术门禁，不需要特征标表就能先筛出候选。
3. **块内对齐要按 irrep 的 pointer 走**：SG 196 `GM1` 的 `little_subduce_irr_pointer`
   是 0 哨兵，按 `ptr-1` 取会读到错位数据（上面第一版读出的 GM1 行即为反例），
   任何按 irrep 取块的代码都必须显式跳过 0。

**第十七轮（2026-09-22）：w 行的语义、k 域、官方 oracle 全部落地；只剩 little 群特征标。**

本轮不再猜行语义，改用官方程序本身把这条轨道钉死（细节见
`docs/isotropy-data-semantics.md` §4 与 `docs/subduction-audit.md`）：

1. **语义确认**：对 `(母群 SG, irrep)` 运行 `iso` 的 `DISPLAY ISOTROPY` +
   `SHOW FREQUENCY`，每个方向一行，频率表列出**所有（任意 k 的）**包含该子群恒等
   表示的 irrep 及重数 —— 它正是 pinned `isotropy_subduce_*` ∪
   `isotropy_w_subduce_*` 的并集（SG 196 W1 的 C5/C7/C11 行逐条对上）。命令细节：
   `SC 1000`（默认宽度会把长频率表折行，续行可能长得像一行数据，判定必须靠缩进）、
   `SET I ALL OR 1`。
2. **k 域帧修正（推翻第九轮结论）**：`little_k` 的方向在母群 **primitive 倒格基**
   里，官方 `DISPLAY KPOINT` 打印 **conventional** 帧；SG 196 pinned `DT=(1,0,1)`
   ↔ 官方 `DT (0,2a,0)`（F 心倒格基矩阵），`SM=(1,1,2)` ↔ `(2a,2a,0)`。73/73 源
   都是参数化 k 域（线/面/一般位置），**k 参数不缺**。
3. **little 表结构对齐**：`little_k_dim` = 自由参数个数、`little_ops_count` = little
   群阶、`little_irr_dim`（6210×12 缓冲）= 各 little irrep 维数、`little_irr_full_dim`
   = 物理 irrep 维数 = 星大小 × little 维数（compound 条目合并 k 等价 little irrep，
   如 SG 196 `LD1LE1` = 2×4 = 8；`little_irr_old_map[i]` 给出母群 irrep 的紧凑序号，
   112 条只是旧 ML 拼写）。`little_subduce_*` 只在**有自由参数的 k 域**上有块（所有
   k 点的 irrep 指针都是 0），最后一行恒为 `[(1, full_dim)]`（并非早期写的
   `[(dim,1)]`）。**载荷给不出 w 频率**：SG 196 `DT1` 的 8 行 pg=1 值是
   `1,1,1,1,2,2,4,6`，而官方对同一线算出的子群频率集合是 `{1,2,3,4,6}`（`3` 不在
   行值里），且行没有 SG/basis/origin/direction 键 —— 第十五、十六轮的
   「行值 = w 频率」模型作废。
4. **新门禁**：`scripts/verify_w_subduction_oracle.py`（离线回归
   `scripts/test_verify_w_subduction_oracle.py` 14 项）按 `(子群号, Dir 标签)`
   **双向**比较官方频率表与 pinned 两张表。实测 **28 组 / 1,150 条记录 /
   oracle 5,756 条 w 行 = pinned 5,756 条 w 行 / 0 不匹配**，其中 144 条是
   「oracle 无 w 条目」的负向核对。
5. **旁证**：对参数化 k 域请求 `DISPLAY ISOTROPY` 会让程序现场算该 little irrep 的
   isotropy 表并缓存为 `i<紧凑序号><参数>.iso`；文件里每个子群的方向矩阵**行数 =
   恒等分导重数**（`4D1` 4 行、`6D1` 6 行，与 pinned `#1` 的 4/6 一致），而
   Frequency 列本身对参数化 k 留空。另解出可用的元素写法：
   `LABEL ELEMENT INTERNATIONAL` + `X Y Z` / `-X -Y -Z`（配 `SHOW CHARACTER`）。
6. **状态**：引擎仍不能算这 5,756 行（缺 little 群特征标；`little_irr_full_matrices`
   2.22M 整数编码未解），`--require-w-complete` 继续退出 2；发布必须按
   `docs/subduction-audit.md` 的两条轨道声明覆盖。下一轮：从官方 oracle 提取
   73 个 little rep 的特征标（或在 pinned little 表里解出矩阵编码），把 w 频率接入
   引擎，让 `--require-w-complete` 也能全表退出 0。

**第十八轮（2026-09-22）：73 个 little rep 的特征标用官方数据解出（65/73 唯一确定）。**

不解 `little_irr_full_matrices`，改用兼容关系：对母群取 Γ 各 irrep 的
`SHOW COMPATIBILITY`（限定到该线，如 SG 196 `GM4: DT1 DT2 DT2`）与这些 Γ irrep
在每个 little 群操作上的 `SHOW CHARACTER`（写法 `LABEL ELEMENT INTERNATIONAL` +
`VALUE ELEMENT X Y Z`）。k = Γ 上线的 little irrep 无 Bloch 相位，于是每个操作 R
给出精确有理方程 `Σ_i n_Γ·mult(Γ→i)·D_i(R) = χ_Γ(R)`（`n_Γ` = compound 行 ML
分量数）。线的各源**联合求解**，每个源是否可定用**对偶系统**判定（源特征标是分量
线性泛函，落在行空间即有唯一值 —— compound `DT3DT4` 因此可用）。

新增 `scripts/freeze_w_little_characters.py` + `scripts/test_freeze_w_little_characters.py`
（13 项离线回归；解析 `SHOW ELEMENTS` 的 ITA 串、k 矢量参数化、兼容表、共享行的
element/character 列、精确消元与对偶判定）。实测 **73 源中 65 个唯一确定、0 残差**，
`--json` 落在 `target/task9/w_little_characters.json`（每源含方向、little 群操作
的旋转/平移/特征标与所用方程）。剩 8 个是 SG 202/203/209/210 的 `DT3`/`DT4`：
它们的 Γ 兼容表把两者以相同重数混合，只能定和；**已验证**补同线 X 点（α = 1/2）
可分开（SG 202：`X3+→DT3`、`X2-→DT3`、`X2+→DT4`、`X1+→DT1`、`X4+/X1-→DT2`），
下一轮把线上其它特殊点方程并入（点的特征标乘 Bloch 相位 `exp(-2πi α v·t)`），
再做引擎侧 Mackey/特征标求和，让 `--require-w-complete` 能全表退出 0。

**第十九轮（2026-09-22）：线上补点被「星污染」挡住，脚本加硬门禁拒绝假数据。**

把 DT 线上的 X 点（α = 1/2）方程（兼容表 + 特征标 + Bloch 相位
`exp(-2πi α v·t)`，复数消元 + 对偶判定）实现进 `freeze_w_little_characters.py`
后发现根因：**星大小 > 1 的 k 点上 `SHOW CHARACTER` 打印的是完整 irrep 的特征标**
（SG 202 `X3+` 维数 3），而兼容行是 **little irrep** 层面的关系 —— 两者只在星大小
为 1（即 Γ）时相等。直接把 X 方程代入会解出 `D(E) = 3` 之类的非法值。脚本因此加
门禁「恒等特征标 = `full_dim / 星大小`」，把这类解判为失败：结果仍是
**65/73 唯一确定、8 个如实报未定、0 假数据**（重复报告也已去重）。剩余两条可行
路线：`data_images.txt` 的 image（点群表示）数据库，或 pinned little 矩阵段的解码。

**第二十轮（2026-09-22）：冻结 65 个源的特征标进 crate，并量化缺口。**

`freeze_w_little_characters.py` 新增 `--rust`，生成
`src/irrep/w_little_characters_data.rs`（65 个表：父群、标签、k 域、方向、little 维数、
每个操作的 ITA 串 + 旋转 + 平移 + 特征标；另附 8 个未定源的清单），
`src/irrep/mod.rs` 以 `#[doc(hidden)] pub mod` 接入；新增集成回归
`tests/w_little_characters.rs`（4 项）：65/8 的规模与互斥、每表首操作必须是恒等且
`χ(E) = dim`、`|χ| ≤ dim`、SG 196 `DT1 = [1,1]`、`DT2 = [1,-1]`、`SM1 = [1]` 与
`DT1 ≠ DT2`、以及各立方母群的标签集合（含 202/203/209/210 只剩
`DT1/DT2/SM1/SM2`）。

缺口量化：5,756 条 w 行中 **348 条（194 条记录，6.0%）**引用那 8 个未定源，其余
**5,408 条（93.99%）**的源已有冻结特征标，等引擎侧 Mackey/特征标求和接入。

验收：release lib `389 passed / 4 ignored`、全部 integration（含新 4 项）、
doctest `27 passed`、严格 all-target clippy 零警告。

**第二十一至二十五轮（2026-09-22）：Mackey 原型、公式定型、数据侧凝固。**

- 第二十一轮：Python 原型（`target/task9/explore/proto_freq.py`，未入库）跑通公式骨架，
  `6D1`（P1 子群）三源全中（`DT1=6, DT2=6, SM1=12 = dim V'`），超胞情形偏高。
- 第二十二轮：修正 little 群成员判据（只约束旋转 `Rv = v`）并写完整有限群投影：
  `mult = 1/(|P_H|·n) Σ_R Σ_{T∈L_H/L_parent} χ_{V'}((R,t_R)(E,T))`；`6D1` 锚点自洽
  （`n=6`、`Σ_T χ = 72` ⇒ `72/6 = 12`）。
- 第二十三轮：证明「对 `T` 求平均」就是引擎已有的**折叠到子群 Γ 判定**，
  因此 Rust 侧最小改动 = 复用 `trivial_content_with_embedding` 的臂枚举/折叠/块组装，
  只换臂字符来源（冻结 little 表 + Bloch 相位）。
- 第二十四轮：反例约束——用官方 `SHOW BASIS` 的子群基矢自写折叠判定会给出 12 而非
  pinned 4（臂集合与帧/中心化约定），**禁止另写折叠判定**。
- 第二十五轮：新增 `scripts/test_frozen_w_little_characters.py`（3 项，无需 cargo/iso），
  从 Python 侧钉住生成文件 `src/irrep/w_little_characters_data.rs`（65/8 形状、
  `χ(E)=dim`、`|χ|≤dim`、SG 196 `DT1=[1,1]`、`DT2=[1,-1]`、`SM1=[1]`），
  与 `tests/w_little_characters.rs` 互为镜像；五个 Python 离线套件全绿。

当轮复跑的三条 live gate（可复算）：w 行 oracle `28 组 / 1,150 记录 /
5,756 oracle w 行 = 5,756 pinned / 0 不匹配`；几何 oracle `62 行 / 26 描述串 /
62 origin 全精确`；w 结构门禁 `checks_failed=0` 且打印
`frozen_characters: rows_with_frozen_table=5408 rows_blocked=348`。

仍缺：引擎侧把 w 行算出来（5,408 行有冻结表；348 行卡在 SG 202/203/209/210 的
`DT3`/`DT4`），之后 `--require-w-complete` 才能全表退出 0。

**第二十六轮（2026-09-22）：全表审计复跑，判词不变。**

`cargo run --release -p cryspglib --example audit_irrep_subduction --
--require-complete --output <abs path>`（446.7 s，exit 0）复现：

```
identity_rows=94271 passed=94271 mismatch=0 unresolved=0
probes_total=366260 probe_partition: full_success=351547 identity_only=14713 missing=0 error=0
absent_zero=271989 absent_positive=0 frobenius: records=1895 passed=1895 mismatch=0
production_checks: dimension/integrality/reconstruction/target_source 全部 0
other_wave_vector: records=1006 rows=5756 source_resolved=5756 computed=0
w_scope: rows=5756 computed=0 uncomputed=5756 reason=k_vectors_and_character_rows_absent_from_the_irrep_table
hard_failures=0 accounting_violations=0 census_mismatch=0
VERDICT complete scope=global
```

注意 `--output` 的相对路径按 **crate 目录**解析（`cryspglib/`），从 workspace 根运行时
要么给绝对路径，要么先把 `target/task9` 建在 crate 下。

**第三十/三十一轮（2026-09-22）：审计的 `w_scope` 行带上冻结/受阻拆分。**

审计对每条 w 行解析源之后，再查该源的 little 群特征标是否在
`w_little_characters_data` 里（新计数器 `w_character_frozen` / `w_character_blocked`），
并打印进 `w_scope`。全表复跑（`--require-complete`，exit 0）实测：

```
other_wave_vector: records=1006 rows=5756 source_resolved=5756 source_mismatch=0 computed=0
w_scope: rows=5756 computed=0 uncomputed=5756 character_tables_frozen=5408
         character_tables_blocked=348 reason=... gate=--require-w-complete
hard_failures=0 accounting_violations=0 census_mismatch=0
VERDICT complete scope=global
```

与 Python 门禁 `frozen_characters: rows_with_frozen_table=5408 rows_blocked=348` 完全一致
（局部抽查：`--parent 196` → 106/0、`--parent 202` → 216/100）。19 个测试二进制全过、
严格 clippy 零警告。

**范围之外的剩余问题**：`isotropy_w_subduce_*` 的 5,756 行（1,006 条记录）引用 73 个
“别的波矢”irrep；pinned `data_irreps.txt` 对它们只有
`irrep_w_label/_space_group/_dimension/_type` 四张表，**既无 k 矢量也无特征标行**，
所以从该表无法计算。**归档的 `data_little.txt` 里 73/73 个源都在**
（`little_irr_full_label` + `little_irr_space_group` + `little_irr_full_dim` 与
`irrep_w_dimension` 逐项相符，例：SG 225 的 `DT1/2/3/4` dim 6、`DT5` dim 12、
`SM1–4` dim 12），而且本轮把 `little_k` 解码出来了：14 个 Bravais 格 × 27 个 k 槽
（6210 = 230×27）× 16 整数 = 4 组 `(x,y,z,d)`，即**基点 + 至多三个自由方向**
（aP 块与 `data_space.txt` 的 k 点逐值相符：Z=(0,0,1)/2 … T=(0,1,1)/2；GP 三个
方向 (1,0,0),(0,1,0),(0,0,1)）。据此 73/73 个 w 源**全部是参数化直线**
`k = Γ + t·v`、各一个自由参数（cF 的 `DT=(1,0,1)`、`SM=(1,1,2)`；cI 的
`DT=(1,-1,1)`、`SM=(0,0,1)`），所以不存在单一数值 k 可以折叠——这正是任务卡
第 5 条「参数化波矢」的情形。剩下的工作是解码这些直线上的小群特征标，
再按线对照 5,756 个存储频率。新增
`scripts/check_other_wave_vector_rows.py`（+ 15 个
离线测试）把这件事变成可执行检查：w 段必须**恰好**是那四张表（多出 k/矩阵段即失败）、
数组长度与 1006/5756 相符、稀疏 pointer 的非零值集合等于带 w 记录的 1-based 起始
偏移集合、源 SG 等于记录的母群 SG、频率 ∈ [1, dim]，以及**73/73 个 w 源都在
参数化直线上**（`w_wave_vectors: sources=73 resolved=73 free_parameters=[1]
base_points=['0'] directions=['(1,0,1)/1', '(1,1,2)/1']`；若某个源变成固定 k，
门禁立刻失败并提示「它已经可计算」）。审计也把每行的解析结果
（`parent_sg_match` / `frozen_source` / `k_parameters=absent_from_the_irrep_table`）
写进 TSV，并新增 `--require-w-complete` 作为这条独立问题的门禁（全表运行时退出 2，
摘要打印 `w_scope: rows=5756 ... uncomputed=5756`）；`--require-complete` 只门禁
普通恒等分导表，其判词为 `VERDICT complete scope=global`。

### 分导任务 9 第四十一轮（2026-09-22）：w 源 little 特征标 73/73 冻结完成

`src/irrep/w_little_characters_data.rs` 现在覆盖**全部 73 个参数化 k 源**
（`W_LITTLE_CHARACTERS_UNRESOLVED` 为空），因此 5,756 条 w 行的频率数据齐备，
只剩引擎侧求值。两条来源：

- **65 个源**：Γ 兼容行联合求解（精确有理对偶系统，已有）；
- **8 个源**（SG 202/203/209/210 的 `DT3`/`DT4`，348 行）：Γ 只能定 `DT3+DT4`
  （对偶系统给出 `(2,-2,0,0)`），拆分用**小群配对路线**（`cogroup_pair_route`）：
  pinned 源次序即小群标准表。SG 202/203 的小群是 `C2v`，`DT3=(1,-1,1,-1)`、
  `DT4=(1,-1,-1,1)`；SG 209/210 的小群是 `C4`，未定对是共轭对
  `DT3=(1,-1,i,-i)`、`DT4=(1,-1,-i,i)`。路线有三重证据：对偶和、每母群 Γ 自定的
  `A1`/`A2` 次序校验、以及（SG 203/209/210）线上 X 点（α=1/2）兼容表 + Bloch
  相位给出的**独立同值**读数。`tests/w_little_characters.rs` 另加
  `archived_cir_characters_confirm_the_sg202_dt_pairing`：用归档 CIR 字符在 X 点
  扣除 `exp(-2πi k_X·t)` 后逐操作复现 SG 202 的四张表（8 条兼容关系 × 4 旋转）。
- 因为 `C4` 对是共轭对，`LittleOperation::character` 由 `i32` 改为精确
  `[实部, 虚部]` 整数对（其余表虚部为 0）；生成器 `--rust` 仍逐字节可复现
  （新 md5 `32cc5ac46d6994a384b22f65a318d3f3`，exit 0、73/73 无失败）。

覆盖门禁随之更新：`scripts/check_other_wave_vector_rows.py` 的
`UNRESOLVED_SOURCES` 置空，实测打印
`frozen_characters: rows_with_frozen_table=5756 rows_blocked=0 unresolved_sources=[]`；
Python 离线套件 9+16+14+17+4 全绿，Rust `w_little_characters` 6 项、
lib `389 passed / 4 ignored`、doctest 27、严格 all-target clippy 零警告。

**可证伪预测（下一轮引擎求值时必须复现）**：SG 202 有 6 条 pinned 记录的
`DT3`/`DT4` 频率不同、SG 209 有 4 条（SG 203/210 全同），配对次序若错，这 10 条
记录会立刻暴露。

### 分导任务 9 第一轮全表冻结（2026-09-21 晚，覆盖已满但一致性未过）

本轮把冻结表从 75 条扩到**全部 15,239 条记录**，两条被冻结的约定都来自官方程序、
并由引擎自己的校验决定去留（`examples/probe_subduction_settings.rs` →
`SubgroupEmbedding::probe_embedding`，绝不靠重新实现校验来宣称通过）：

- `U = W·P_parent·(P_sub·B_oracle)^-1`，以精确有理数 `分子/分母` 存储。少量单斜记录
  只有通过**分数**换基才能到达官方子群胞（`Mat3I` 装不下），因此
  `FrozenEmbeddingSetting` 增加分母字段，`probe_embedding` 同步加参数。
- `child_shift = -(B^T)^-1 (o_OR1 - o_OR2)`：官方程序两种 ITA origin choice 下**同一
  记录**的打印 origin 之差（母群帧）映射进子群帧。抽样 24 条 origin-choice-2 母群
  记录上，只有该读法让全部 24 条通过引擎校验（其余三种转置/符号读法分别只覆盖
  12/11/7 条）；用它替换"先搜到就收"后，Γ 恒等项不匹配从 1,159 降到 434、
  absent_positive 从 998 降到 422、embedding 失败从 267 降到 95。**先验推导优先于
  搜索**是这一轮最重要的方法论结论。
- 195 条官方空表不是缺数据，而是**旧 ML 拼写**：`VALUE IRREP W1W1` 打印空表，
  紧凑 `little_irr_full_label` 拼写 `W1WA1` 才有表。映射逐记录证明（要求打印表与
  存储行在行数/方向标签/子群号/size 上完全一致），112 个母群 irrep、195 条全部
  解析成功，其中 72 条同时 origin 精确。

生产审计（全表）：embedding 15,144 成功 / 95 被拒；标量 probe 348,932 完整、
14,713 缺子群 k 数据、760 engine error；存储恒等正项 93,350 通过 / 434 不匹配 /
245 不可用；Γ Frobenius **1,895/1,895**；absent_positive 422；5,756 条其它波矢仍缺
k 参数。`VERDICT inconsistent hard_failures=1698` —— 覆盖已接近满，**一致性尚未通过**。

Γ Frobenius 覆盖从 14 条扩到 243 条后暴露出**测试自身的 compound 记账错误**：
compound 行是两个复不可约成分之和，`行维数 × 行重数` 是两个和的乘积、会把交叉项
重复计数（ordinal 2978 因此报 6 ≠ 4）。按文档既有的 `k_G` 折算（除以成分数）后
16 个假失败全部消失；这不是放宽门禁，而是修掉一个一直存在的重复计数。

**剩余瓶颈（下一轮入口）**：95 条 `FrozenEmbeddingRejected` 集中在单斜 SG 3–15
（其 isotropy 表记录在 `SET I <sg> AXIS c` 一类的 cell/axis choice 下，而程序的
默认是 unique axis b），因此**必须先逐母群解析 recorded setting**，再做同样的推导。
`scripts/task9/census_settings.py` 是这条扫描的草稿（尚未接入主流线）；
`scripts/task9/README.md` 记录完整管线、复现命令与当前数字。

### 分导任务 9：全表审计与逐记录 setting（2026-09-21，覆盖尚未闭合）

- DSH 实现采集器、生产 API 审计和元数据生成器，另一个 DSH 只读对抗复核；
  Codex 独立跑全表、复现问题、修正门禁、核对坐标与标签、最终集成。
- `examples/audit_irrep_subduction.rs` 遍历全部 15,239 记录和 366,260 个标量 probe，
  正项 94,271、未列项 271,989，逐行 TSV 无重复或漏行。每个可嵌入 probe 都调用
  完整星 API；几何零项不能跳过计算。ordinal 13345 的 W1–W5 缺数据必须使
  `--require-complete` 返回 2；黄金 ordinal 12400 必须实际分解全部 40 个源表示。
- 当前：75 embedding 成功、12,884 歧义、2,280 无有效 setting；2,453 完整分解、
  19 缺数据、363,788 因 embedding 未计算。494 正项、1,959 零项、19/1,895 条
  Γ Frobenius 已验证，错误 0；其余 93,777 正项未计算，5,756 个 w 条目缺 k 参数。
- `generate_subduction_settings.py` 从官方基矢精确反算 U，并核验完整子群操作集与
  child origin 来源；按 ordinal 冻结到 `subduction_settings_data.rs`。原 69 条结果
  保持，新增 427、984、1942、2102、15125、15131 六条（含三条 shear）。
  #43 交换轴保持群操作集却交换 GM3/GM4；源字符 ±1 和端到端结果共同固定标签。
  新六条的 120 个 probe 中 116 完整；缺失集合为 15125/15131 的 P1P2、P3。
- `audit_subduction_settings.py` 完成 4,777 官方查询：13,861 候选、238 基矢不符、
  945 其余 origin 不符、195 官方空表。候选含 95 条非 signed-permutation U；
  **候选并非已支持 embedding**。完整来源、分母、重跑命令见 `docs/subduction-audit.md`。
- 复核修正已入永久测试：采集 ordinal 从错误的 1-based 改为与 Rust 一致的
  0-based；程序及全部运行数据从 pinned ZIP 私有提取，禁止使用未校验的本地解压；
  `SG_DATA_HALL` 必须吻合冻结 ISO--IR 来源；Γ 异常不能只计数而不影响退出码。
- 任务 9 尚未达到普通表覆盖闭合；下一步是扩大有来源的逐记录元数据，并处理
  各类 setting、官方空表和离散子群 k 数据缺口，不能直接转入“全表已通过”的声明。

### 分导任务 7 状态（2026-09-21）

- 任务 7（k 折叠与非 Γ 相位）已落地：精确 `k_H = T^T k_G` + 子群倒格等价类匹配
  （保留 centring 消光）、单臂 star 限制（`UnsupportedMultiArmStar`）、缺数据报
  `MissingIrrepData`、非 Γ 端到端用例（16 `R1`→#22 的 X/Y/Z、221 `GM4+` P1→#83 的
  R1+、167 `GM3+` P1→#15 的 T3）。
- 关键语义（新钉死）：shipped 角色行**自带代表元的 Bloch 相位**
  `χ(t+L) = χ(t)·exp(+2πi k·L)`——见证是 SG 139 `P1`（k=(1/2,1/2,1/2)）恒等操作
  在 t=0 为 1、在 I 心平移 (1/2,1/2,1/2) 为 −i；配对必须「旋转 + 平移模格 + 相位
  修正」，且多代表元修正后必须一致（符号错会不一致）。已写成永久测试
  `shipped_rows_carry_the_bloch_phase_of_their_representatives`。
- 子群侧帧歧义（shipped 行在子群 Hall setting，嵌入映射记录 setting，可能差冻结
  原点平移，如 #126 的 (1/4,1/4,1/4)）现在**确定性地**撤销冻结 `child_shift`
  （`shift_operations(active, -δ)`），不再"在零与 `-δ` 两种读法里取第一个通过
  完整检查的"；拉回时也不先对子群格约化，保留的平移由 `character_of` 的
  「旋转＋平移模 `L_H`＋Bloch 相位修正」配对解释。
- 代表元格缺陷修复（复核 P1）：`representatives()` 必须由**映射后的原始操作**对
  `L_H` 去重，而不是先把操作对 `L_G` 约化再去重。SG 139 `M1-` P1 → #126 的
  反演 `(-I | 5/2,5/2,5/2)` 对 `L_G`（I 心）为零平移、对 `L_H` 为
  `(1/2,1/2,1/2)`。旧实现仍返回 16 个代表元，但其中 8 个平移类错误，
  随后分导报 `OperationNotInCharacterRow`。
  `operations()` 仍保存对 `L_G` 约化的母群成员视图。
- 抽样覆盖（任务 7 测试里实际检查的四个 (母群,子群) 对：16 `R1` P1、
  221 `GM4+` P1、221 `GM4+` P2、139 `M1-` P1）的全部标量探针（含 Γ）：
  折叠成功 92、多臂 57、
  缺数据 0、其它错误 0；其中 SG 139 该对贡献 folded 20（全部 Γ/M 单臂探针）
  与 17 个真多臂。旧记录的"160/164"不出自任何当前被 pinned 的检查（应是更早的
  一次性扫描），不要引用；Γ 侧当前清点见上文任务 8c 扩充后的结果，另有独立的
  stored-frequency gate `subduction_identity_regressions`（59 条记录 / 538 次比较）
  仍全绿。
- SG 139 的非 Γ 期望值已钉住：`M1-` → `GM1+`、`M1+` → `GM1-`、`M2+` → `GM2-`、
  `M2-` → `GM2+`，而 Γ 的 `GM1+` → `GM1+`；反演代表元按 `L_H` 为
  `(1/2,1/2,1/2)`（`tests/subduction_regressions.rs`）。
- 回拉平移的相位回归：16 `R2` P1 → #22，探针 `X1` → `T3`；过早对子群格
  归约会错误返回 `T2`，且内部重建仍然通过。官方输出已核对该嵌入的
  `B = 2I`、`origin = (1/2,1/2,0)`，永久测试位于 `subduction_identity_regressions`。

### 顺带清理

- 删除 `src/irrep/settings_data.rs` 与 `scripts/extract_sg_settings.py`：该表
  用 stride 3 误读 4 整数的 origin（205/230 个 SG 因此拿到非零垃圾整数，例如
  SG14 `[0,0,3]`、SG230 `[-3,4,-7]`），且其来源（每个 SG 首个 irrep 的首条
  isotropy 记录）按正确 stride 解码后恒为 identity/零，属既错又空的表。
  `IrrepRecord::sg_setting` 与 corep.rs 中三处 debug 输出的 “bilbao 修正” 一并
  删除：那三处都在 `#[cfg(test)] mod tests` 的 `diagnose_*` 测试里且不含任何
  断言，因此测试结果与生产行为不变；只有诊断打印在 1e-16 量级上与旧输出不同
  （旧修正用的垃圾整数在 mod 1 下等价于格矢量，但 `((t-k)%1+1)%1` 与
  `(t%1+1)%1` 不是逐位相同）。

---

## 磁 symmetry 全覆盖实时账本（2026-07-31 起）

用户当前优先目标：先覆盖并修正全部 1–1651 UNI 的磁对称性，再继续上层
corep/summary 产品化。每次全扫、根因确认和修复后都必须更新本节；不能只在
对话中报告。

### 当前最终状态（更新至 2026-08-30）

磁 symmetry/corep 主线、Rust-native API 收口、有限域类型化、全仓库 rustfmt、
角色科学计数法修复、exact scalar Hall phase materialization，以及严格复数
magnetic summary 均已实现。相关历史基线依次为 `ba2d997`、`969a89c`、`daf04eb`。
后续开发和回归应以下面这组最新结论为基线，而不是再沿用早期“部分磁群不支持”
或“只预览 6 个特征标”的判断。

| 层级 | 当前结果 |
|---|---|
| 磁数据库与群代数 | `UNI 1..=1651` 全覆盖；数据库内 `4479/4479` 个 UNI–Hall setting 均通过严格群闭包、逆元、恒等元、陪集及类型一致性检查。 |
| setting 识别与消歧 | 给定 parent/family Hall 时 `4479/4479` 精确回环；仅凭操作自动识别时有 `4461` 个唯一结果和 `18` 个显式 `MagneticUniAmbiguous`，歧义只涉及 `{275,282}`、`{277,284}` 两组，`UNI 283` 唯一。程序不得猜选候选，必须用 parent Hall/setting 上下文消歧。 |
| ISOTROPY/Hall 嵌入 | `1651/1651` 个 unitary subgroup、detected Hall 与 data Hall setting 已完成一致嵌入。 |
| 高对称点与 corep | 用户可按 UNI、BNS 或磁操作输入磁群，取得高对称点列表；选定高对称点后可得到 fixed-`k` magnetic little-group coreps、维数、Wigner 类型和复特征标。全库审计共覆盖 `10,390` 个高对称点、`52,793` 个按正式来源去重的 coreps。 |
| 正式特征标表 | 已提供“每个磁操作一列”和“每个共轭类一列”两种 Markdown 正式表格；不再截断到前 6 个特征标，并附操作/列标签图例。入口为 `format_magnetic_character_table` 与 `format_magnetic_character_table_by_class`。 |
| 目标磁群回归 | `BNS 128.406` 与 `BNS 52.318` 已不再返回“计算不支持”；`128.406@Z` 稳定给出维数 `2,2,2,4` 的四个 coreps，正式操作表包含 `g1..g16` 全部 16 列。 |
| CIR 数据生成 | CIR 解析器支持复合反幺正矩阵：`11,202` 个原始 coreps 中复合反幺正项 `672` 个、拒绝 `0`；`8,388` 个可映射到磁数据库的 coreps 中未映射 `0`。 |
| 验证 | 全 `1651` UNI release summary 审计：成功 `1651`、失败 `0`、`10,390` k 点、`52,793` coreps、π 型放大噪声 `0`；release all-targets 为 lib `291 passed / 4 ignored`、integration `62 passed`，doc-tests `26 passed`。 |

必须保留以下语义边界：

- 上述 `18` 个 operation-only 歧义是缺少 setting 上下文时的真实不可判定性，
  不能简单归类为“官方识别错误”；有 parent/family Hall 后都能唯一确定。
- 当前 summary API 的对象是选定 `k` 点的 magnetic little group corep，不等同于
  full-star 共表示；若将来增加 full-star API，必须使用独立名称和输出语义。
- 个别 Type-A corep 在缺少可构造的 intertwiner/matrix 时，反幺正列会明确显示
  `antiunitary-pending(...)`，不能伪造为已完成的物理特征标；本轮指定的
  `128.406`、`52.318` 回归表不受此问题影响。

### 2026-08-12 Rustb 可复用磁操作层

为 Rustb 的 Hamiltonian 对称性检查与强制对称化新增
`src/operation_group.rs`，公共 Rust-native API 为：

- `ValidatedMagneticOperationSet::try_from_symmetry_ops`：验证非空、有限平移、
  `det(W)=±1`、模晶格唯一性、非加撇恒等元、双侧逆元和完整乘法闭包；错误携带
  operation/product witness，不使用 sentinel 或 panic。
- `ValidatedMagneticOperationSet::identify`：从磁操作自身的空间投影推导 family
  Hall，再做 setting-aware UNI/BNS/OG 识别；调用方给出的 structural-supergroup
  Hall 只记录 provenance，绝不能冒充降低后磁群的 family Hall。
- `axial_spin_half_lift`：把笛卡尔轴矢量旋转提升为 spin-1/2 quaternion，供 Rustb
  构造 `U(W)` 与反幺正 `U(W)iσ_yK`。

`MagneticGroupIdentification` 同时返回 UNI/Litvin/BNS/OG/type、识别 Hall、派生
family Hall、structural provenance Hall，以及完整 setting transform。必须保留
这些字段，不能再折叠成仅有 UNI 的便捷返回。

边界语义：该层只验证/命名调用方给出的完整有限磁操作群，不理解 TB 轨道、
Wannier gauge 或 Hamiltonian。Rustb 负责从 Atom 结构生成候选、验证 localized
basis corepresentation、计算 H 的幸存群或 Reynolds 投影；cryspglib 只负责严格群
代数与命名。完整 release 回归为 `210 passed / 0 failed / 3 ignored`，全部集成测试
与 `26/26` doctests 通过；严格 all-target release clippy 为零警告。

### 2026-08-09 operation-only API 安全化

- `MagneticSpaceGroupType::classify()` 现在返回
  `Result<MagneticSpaceGroupType, SymError>`，识别失败与
  `MagneticUniAmbiguous` 会原样传播，不再伪装成 `UNI=0 / NonMagnetic`。
- 新接口在进入识别算法前检查操作数组非空以及 rotations、translations、
  time-reversals 长度一致；非法输入返回 `SymError::InvalidInput`，不发生索引
  panic。
- C 风格 `spg_get_magnetic_spacegroup_type_from_symmetry()` 已删除；公共入口只保留
  Rust-native `MagneticSpaceGroupType::classify() -> Result<_, SymError>`，不存在
  `UNI=0` sentinel 兼容旁路。
- release 验证：operation-only/structure 集成测试 `13/13` 通过，完整测试套件
  `205 passed / 0 failed / 3 ignored`，doc-tests `27 passed / 0 failed`。

### 2026-08-09 全仓库 Rust/API 安全审查 backlog

在 `classify()` 修复和 release 验证完成后，使用三个并行只读审查分别覆盖公共
API、磁/空间群内核、irrep/corep，并由主线程回查高优先级源码。本节是实时清单；
只有明确标注“已修复”的项目才算完成。

#### P0：可能返回看似有效但实际错误的科学结果

- **已修复**：`Crystal::magnetic_dataset()` 与其 crate-private 识别实现不再在
  `MagneticUniMatchFailed` 时用操作数比例猜测磁类型并返回 `Ok(UNI=0)`；所有磁群
  识别错误现在原样传播，并有稳定的错误传播回归测试。
- **已修复**：磁结构识别入口现在拒绝空结构、positions/types 不等长
  以及长度不等于原子数的 `Some(moments)`，统一返回
  `SymError::InvalidInput`；不再静默当成非磁结构或进入索引 panic。
- **已修复**：`MagneticSpaceGroupType::from_uni()` 现在返回 `Result`；`0`、
  `>1651`（包括 `usize::MAX`）统一返回 `SymError::InvalidInput`，不再伪装成
  `UNI=0 / NonMagnetic`。旧 C 风格 sentinel 兼容函数已删除。
- **已修复**：`wigner_classify()` / `wigner_classify_cir()` 不再把空 unitary
  little group 归为 Type-C，也不再跳过字符缺失、越界索引、错误的 time-reversal
  角色或缺失 Seitz 平方匹配；这些情况统一返回
  `WignerClassificationError`。已补充严格错误回归和有效 Type-A/B/C 量子化测试。

#### P1：公共或数据相关输入可触发 panic/异常分配

- **已修复**：crate-private Hall 识别实现现在拒绝空操作和
  rotations/translations 不等长，返回 `SymError::InvalidInput`；不再发生越界
  panic 或静默丢弃多余 translations。
- **已修复**：普通 `Crystal` 分析现在在 `to_cell()` 边界拒绝空结构以及公开字段
  positions/types/moments 长度失配，统一返回 `SymError::InvalidInput`；低层
  `get_index_with_least_atoms()` 和原胞纯平移入口也显式处理空集合，不再读取
  `mapping[0]` 或发生 `usize` 下溢。
- **已修复**：`SettingTransform::transform_rotation()` 对奇异或数值上不可逆的
  basis 返回 `None`，并由 translation/Seitz 变换继续传播；不再在公开可构造的
  `SettingTransform` 上触发 `expect()` panic。
- **已修复**：`get_changed_pure_translations()` 现在先拒绝零值/非有限行列式、
  非整数或异常大的平移重数，再做有界预分配；负 determinant 与正 determinant
  对称处理，且 `|det|=1` 只有整数矩阵才走快速路径，避免分数 basis 静默漏掉
  晶格平移像。
- **已修复（POSCAR）**：原子计数现在逐 token 严格解析为 `usize`，用
  `checked_add` 求和，并在任何容量分配前按实际坐标行拒绝负数、畸形、溢出、
  空结构、超大或截断输入；不再发生 release 整数回绕、容量溢出或 OOM。
- **已修复（k-mesh）**：Rust 风格高层 API 与 crate-private k 点/网格内核
  统一用 `Result` 拒绝零/负 mesh、非 0/1 shift、checked
  product 超限、输出 slice 过短、BZ map 过短和奇异 reciprocal lattice；地址翻倍
  改用有符号扩展与 Euclidean reduction，`i32::MIN` 不再溢出。分配型网格限制为
  最多 `1,000,000` 点，错误分别为 `InvalidInput` / `ArraySizeShortage`，不再以
  panic、OOM、空结果或错误索引表示失败。
- **已修复（Wigner public helpers）**：
  `wigner_direct_anti_coset()` 改为 `Result`，严格校验 anti-operation 下标、完整
  CIR 字符表、空 coset 和缺失的 square match；spinor direct-anti 入口新增
  operation/character/spin-table 下标与长度验证，并把奇异 setting transform 从
  `expect` 改为 `DirectAntiFailure`。`wigner_classify_spinor()` 也在进入 direct 或
  legacy fallback 前统一验证 spin table 平行数组、`n_lg_ops`、字符表、u16 spin
  index、`a0_idx` 以及 unitary/antiunitary operation roles，legacy 不再能以错误
  下标 panic。`build_corep_chars()` 现在也拒绝越界 magnetic/op-map/H/partner
  映射和截短 Type-A 字符表；三套 Type-A antiunitary helper 在访问前验证
  `a0_idx`、antiunitary role、little-group indices 和矩阵块乘法。
  `debug_unwrapped_square()` 与 `reorder_cir_chars()` 也改为 `Result`，拒绝角色错误、
  越界/溢出 map、奇数或非有限 CIR 字符，不再 panic 或静默补零。该轮审计列出的
  public Wigner operation/index slice 风险已全部关闭。全量 release 初测曾发现严格
  `build_corep_chars()` 把 full-H `op_map` 直接用于 spinor little-group-local 字符表；
  现已在组表前显式执行 `H → global spin op → local character` 域转换，既恢复 UNI
  `21/1066/1510` 的合法结果，也保留所有越界与缺失映射错误。

#### P2：需要计划化处理的 API/idiomatic Rust 债务

- `Crystal` 字段全部公开可变，构造器建立的 positions/types/moments 等长不变量可
  被外部绕过；应考虑私有字段和验证过的 setter。
- **已修复**：`magnetic_irrep_summary_from_ops(uni, ops)` 在读取 H/元数据前验证
  完整无序 magnetic Seitz multiset：rotation/time-reversal 精确匹配，translation
  按模晶格以 `1/12` 和 `1e-5` 容差量化；错误 UNI、缺失、重复、错误 priming、
  非有限/非数据库分数平移和非 first-Hall setting 返回
  `OperationsInconsistentWithUni`。严格的 first-Hall 坐标契约能够区分 UNI 277/284
  的数据库操作集；此前 operation-only 分类器所报告的歧义来自允许 setting 变换后
  的等价性，不能套用到这个 frame-specific API。
- **已修复**：`query::symmetry_operations_of()`、`corep::symmetry_operations_of()`、
  `get_parent_operations()` 和 `canonical_hall_ops()` 均以 `Result` 报告无效 SG 或
  数据库失败，不再返回伪造的空操作集；`matrices_reordered()` 也以
  `MatrixReorderError` 拒绝无法建立的操作映射，不再把 PIR 原顺序冒充 H_ops 顺序。
  字符表格式化器会把操作读取失败写成明确诊断文本。对应 release 回归测试覆盖
  无效 SG、有效操作数/顺序，以及 SG 139 P 点成功与不可映射两条矩阵路径。
- **已修复 Rust-native API 与 clippy 严格门禁**：`generated_data.rs` 此前被 `irrep/mod.rs` 与
  `types.rs` 重复编译，只有后者带生成代码 lint policy；现改为单一模块加 re-export，
  `cargo clippy -p cryspglib --all-targets --release` 从 `16,572` 个
  `approx_constant` error 降为零。随后删除根模块全部公开 `spg_*`/`spgat_*`
  wrapper、`Spglib*` aliases、`SPGLIB_*` constants 与 sentinel 返回路径，将仍需的
  C-port 内核降为 crate-private；Wigner 多参数接口收口为 `KVector`、
  `WignerGroupContext` 与 `SpinorWignerInput`。循环、slice copy、无效初始化、死代码、
  feature-only 变量等警告均已逐项修正，没有使用 blanket lint allow。当前严格命令
  `cargo clippy -p cryspglib --all-targets --release -- -D warnings` 通过，项目警告为零。
  最后一轮使用只读 v4 Flash 审查剩余高参数函数，确认 `WyckoffOutput`、
  `BravaisExpansionOutput`、`SiteEquivalenceContext`、`HallMatchContext` 与
  `MagneticOperationSearch` 的聚合边界；所有修改和验证仍由主线程完成。
- **仍待处理（非 clippy）**：仓库历史源码尚未统一 rustfmt，
  `cargo fmt -p cryspglib -- --check` 会报告大范围既有格式差异；本轮没有为追求格式
  一致性制造全仓机械 diff。该项不影响上述严格 clippy、release tests 或数值审计。

### 远端与起始点

- 2026-07-31 已把本地 `main` 的 161 个提交推到 `origin/main`。
- 本轮起始提交：`4b3f208`。

### 2026-07-31 初始基线

已运行：

```bash
cargo test --package cryspglib test_all_magnetic_sgs_have_valid_operations -- --nocapture
cargo test --package cryspglib diagnose_spglib_standard_setting_transform -- --nocapture
```

结果：

- 数据库操作可读取：`1651 / 1651`。
- `standard_setting_transform` 返回结果：`1651 / 1651`。
- 两条 unitary-SG 识别路径结果一致：`1619 / 1651`，尚有 **32** 个不一致。
- 变换后操作与 detected Hall 完全相等：`1597 / 1651`，尚有 **54** 个不一致。
- 变换后操作与 ISOTROPY data Hall 完全相等：`1450 / 1651`，尚有 **201** 个不一致。

重要：旧测试 `test_all_magnetic_sgs_have_valid_operations` 只检查数据库非空、
旋转行列式和 `ok > 1600`。unitary subgroup 识别失败会被静默跳过，因此它的
“1651/1651 OK”不能作为磁 symmetry 正确性的验收结果。

### 2026-07-31 数据库/群代数严格 gate

新增 `tests/magnetic_symmetry_coverage.rs`，不再只取每个 UNI 的第一个 Hall
setting，也不允许静默跳过。已严格扫描：

- UNI 总数：`1651 / 1651`。
- `(UNI, Hall)` 总数：`4479 / 4479`。
- metadata：UNI 索引、BNS、OG、Litvin 编号均完整且唯一。
- 原始 Seitz 操作：旋转行列式、`1/12` 平移量化、唯一性、单位元、闭包、
  逆元和 `time_reversal` XOR 全部通过。
- Type I/II/III/IV：unitary/antiunitary 阶数、纯时间反演/反平移和 coset
  结构全部通过。
- Type I–III 忽略 time reversal 后与 parent Hall Seitz 集合完全相等；
  Type IV 的 H 使用 doubled magnetic cell，平移集合不一定等于 family Hall，
  因此严格检查其旋转多重集、阶数和反平移扩张关系，全部通过。

本次确认了一个重要语义边界：Type IV 的 BNS 首号及 Hall mapping 描述 family
space group；幺正子群 H 在 doubled magnetic cell 中可能有不同的国际空间群号。
例如 BNS `37.184`、`37.186` 的 H 不能通过与 SG 37 Hall 平移逐项相等来验收。
这不是数据库错误，H 的 SG/Hall 必须在下一层独立识别。

### 2026-07-31 round-trip 初始基线

新增 ignored 诊断 `diagnose_first_hall_database_round_trips`。它从每个数据库磁群的
完整点操作构造不变正定度量和相容晶格，再调用生产路径
`identify_with_parent_hall`，避免用不相容的单位立方晶格制造假失败。

首个 Hall setting 的结果：

- 返回原 UNI 且磁类型正确：`1053 / 1651`。
- `MagneticFallbackReferenceFailed`：`22`。
- `MagneticUniMatchFailed`：`88`。
- 返回错误 UNI、但类型相同：`56`。
- 返回错误 UNI、且类型错误：`432`。

已定位的第一项真实根因：`reduce_to_primitive_magsym` 把非零 anti-translation
当成普通晶格平移消去，并把操作的 time reversal 与该“平移”的 time reversal
做 XOR。这样最简单的 Type-IV BNS `1.3` 会丢失反平移并被识别成 Type-I
BNS `1.1`。

### 2026-07-31 Type-IV 根因修复

已逐行对照官方 spglib v2.5.0（commit `e4531bb`）的
`src/magnetic_spacegroup.c`，确认 Rust 端的预先磁原胞约化不是官方算法的一部分。
FSG/XSG 必须各自在 reference-group 搜索中按普通、非反幺正纯平移约化；不能把
anti-translation 当晶格平移并 XOR 掉 time reversal。Type III/IV 应从
antiunitary coset representative 的线性部分判定：

- `(I|t)'`（通常 `t != 0`）是 Type IV；
- 其余反幺正代表元是 Type III。

删除错误的 `reduce_to_primitive_magsym` 预处理、恢复上述判定后，首 Hall setting
round-trip 提升为：

- 返回原 UNI 且磁类型正确：`1536 / 1651`（原 `1053 / 1651`）。
- `MagneticUniMatchFailed`：`36`（原 `88`）。
- 返回错误 UNI、但类型相同：`79`（原 `56`）。
- 错误磁类型：`0`（原 `432`）。
- fallback reference 失败：`0`（原 `22`）。

结构入口也用同一官方 C API 作了独立 oracle 核对：

- BCC AFM `[111]` 含 `(I|1/2,1/2,1/2)'`，正确结果是 Type IV、
  UNI `1338`、BNS `167.108`，不是旧测试中的 Type III / UNI `1331`。
- FCC FM `[001]` 保留中心化并转到 I-centered tetragonal setting，正确结果是
  Type III、UNI `1197`、BNS `139.537`，不是旧测试中的 primitive
  tetragonal UNI `1005`。

剩余 `115` 个首 Hall round-trip 问题已全部限制在“相同磁类型内的 UNI/setting
匹配”。

### 2026-07-31 官方 oracle 与 setting 手性修复

已在 `/tmp` 独立构建官方 spglib v2.5.0，并用完全相同的 1651 UNI 操作和不变
正定度量逐项调用官方识别 API。官方基线为：

- 精确返回原 UNI：`1648 / 1651`。
- UNI `282`（BNS `37.184`）返回 UNI `275`；
- UNI `283`（BNS `37.185`）识别失败；
- UNI `284`（BNS `37.186`）返回 UNI `277`。

同时机器比较官方 C 数据与 Rust 生成数据：

- 76,683 个编码磁操作逐项完全相等；
- Hall mapping 和 UNI mapping 完全相等。

因此额外偏差不在磁数据库，而在普通空间群 setting 标准化。随后恢复了两处官方
语义：

1. UNI 候选必须等阶并做完整磁 Seitz 集合相等比较，不能接受 subset；
2. `pointgroup::laue_one_axis` 找到四方/三方/六方常规轴后必须检查基变换的
   行列式；若为负，交换前两轴得到右手基。Rust 移植此前在此检查前提前返回，
   会把 enantiomorphic Hall setting 互换，例如 BNS `76.*` 被识别成 `78.*`。

右手化修复后首 Hall round-trip 为：

- 返回原 UNI 且磁类型正确：`1613 / 1651`（修复前 `1536 / 1651`）。
- `MagneticUniMatchFailed`：`36`。
- 返回错误 UNI、但类型相同：`2`（仅官方 oracle 同样混淆的 UNI 282、284）。
- 错误磁类型、fallback 失败、panic：均为 `0`。

完整集合比较一度暴露出结构入口仍依赖旧 subset 匹配：BCC AFM `[111]` 从 24 个
输入操作变换到 rhombohedral Hall 460 时，本应因 `det(T)=1/3` 恢复 3 个纯平移、
合成 72 个操作，Rust 却只生成 24 个。根因是 `magnetic_spacegroup.rs` 的私有
`mat_dmod1` 没有官方 `ZERO_PREC` 容差，把 `-1e-16` 映成接近 `1` 而不是 `0`，
使平移去重计数失败；随后非官方弱 fallback 又静默退回 1 个平移。现已统一使用
`mathfunc::mat_dmod1`，并在计数不符时严格失败，不再产生可被 subset 掩盖的残缺群。
恢复严格等阶/全集比较后，`tests/magnetic_integration.rs` 的 11 个结构入口全部通过，
包括 BCC AFM `[111]` 的 UNI 1338 和 FCC FM `[111]` 的 UNI 1331。

### 2026-07-31 替代 setting 数据恢复与 1651 strict gate

官方 debug oracle 证明 UNI `132` 的 reference transform 与 Rust 在修正前完全一致；
差异实际发生在后续 alternative setting correction。机器比较
`alternative_transformations[][18][7]` 后确认：

- 官方 spglib v2.5.0 有 `450` 个非平凡 `(UNI, Hall)` 替代变换行；
- Rust 生成表只保留 `2` 行，共静默漏掉 `448` 行；
- 旧转换器只接受“显式写满 7 个整数”的 C 初始化器，而 C 大量使用
  `{66459, 0}` 这类 partial initializer，缺省元素按 C 语义应补零，不能丢弃。

现已新增 `scripts/sync_msg_alternative_transformations.py`，对 UNI、Hall 和每行
7 个编码分别做维度校验及零填充，并从官方 C 数据恢复完整表。新增 strict gate
`all_alternative_setting_transformations_are_loaded`，逐项覆盖全部 `4479` 个
setting，固定非平凡行数为 `450`，并验证 UNI `132` / Hall `116` 解码得到官方的
轴交换与 `c/4` 原点平移。

恢复后，不带母群提示的生产识别路径从 `1613 / 1651` 提升为官方基线
`1648 / 1651`；此前 36 个 Rust 特有 `MagneticUniMatchFailed` 全部清零。官方余下
结果是 UNI `282→275`、UNI `283` 失败、UNI `284→277`。后续完整等价类审计证明，
不能把三者统一称为“退化度量歧义”，详见下一节。

### 2026-07-31 Type-IV 跨 parent 等价类与显式消歧

使用官方数据库操作在单位度量和非退化正交度量 `diag(1, 1.3, 1.7)` 下复测，官方
v2.5.0 的 `282→275`、`283→失败`、`284→277` 完全不变，因此问题不由
`a=b=c` 的度量退化触发。进一步对全部 `4479` 个 `(UNI, Hall)` setting 做原始
Seitz 集合和 Type-IV 规范化集合分组，得到两个不同层次的结论：

- 原始完整磁 Seitz 集合已有跨 UNI 的逐项完全重复：UNI `275` Hall
  `177/179/181` 分别等于 UNI `282` Hall `182/183/184`；只给操作和同一晶格时，
  这三对不可能唯一确定 BNS parent。
- 对全部 Type-IV setting 做同一规范化后，跨 UNI 等价类只有
  `{275, 282}` 和 `{277, 284}` 两类；没有第三类，也没有散落在其他 UNI 的遗漏。
- UNI `283` 的规范类唯一。官方识别失败是单一 XSG Hall 候选裁剪造成的可修复错误；
  官方对 `282/284` 静默返回 `275/277` 则是在真实等价类中擅自选择一个代表，API
  应报告歧义而不是把代表当成唯一答案。

生产实现现在从数据库自动构造完整 Type-IV 规范类索引，不写 UNI 特例：

1. 无母群提示时，跨 UNI 类返回新的 `MagneticUniAmbiguous`；唯一类继续返回 UNI，
   因而 UNI `283` 的 Hall `182–184` 均可正确恢复。
2. 提供 parent Hall 时，按其非磁母群空间群号筛选规范类，再组合输入和数据库的
   规范化变换，支持一般基变换和任意原点移动，不再局限于 canonical-operation
   快路径。
3. 所有候选仍必须经过完整、等阶、双向磁 Seitz 集合相等验证；不恢复 subset 匹配。

当前正式 gate：

- `all_database_settings_round_trip_with_parent_hint`：全部 `4479 / 4479`
  `(UNI, Hall)` setting 精确返回原 UNI、原 Hall 和原磁类型；
- `automatic_all_setting_round_trips_are_unique_or_explicitly_ambiguous`：无提示路径
  `4461 / 4479` 唯一且精确，另有 `18 / 4479` 明确返回 ambiguity；18 项恰为
  UNI `275/277` 的各 6 个 setting 与 UNI `282/284` 的各 3 个 setting，合计仍严格
  覆盖 `4479 / 4479`，没有失败或静默错配；
- `type_iv_parent_hall_disambiguates_a_changed_basis_and_origin`：任意原点移动和右手
  轴变换后的同一 Type-IV 集合，可由 parent SG 36/37 分别稳定选择 UNI 275/282；
- `type_iv_orthorhombic_metric_recovers_unique_283_and_reports_real_ambiguities`：非退化
  正交度量下 UNI 283 唯一恢复，282/284 显式报告歧义；
- `all_magnetic_database_operations_form_expected_groups`：`1651` UNI、`4479`
  settings 的群代数及 Type I–IV 结构全部通过。

本轮最终验证：

```bash
cargo check --release --package cryspglib
cargo test --release --package cryspglib --test magnetic_symmetry_coverage -- --nocapture
cargo test --release --package cryspglib --test magnetic_integration -- --nocapture
cargo test --release --package cryspglib --tests
```

- 磁 symmetry strict gate：`6 passed / 0 failed`；
- 结构磁矩入口：`11 passed / 0 failed`；
- 全部 test targets：`202 passed / 0 failed / 2 ignored`（其中 lib tests
  `149 passed`，两个 ignored 均为显式诊断项）；
- `cargo check --release` 通过；现有 warning 未在本轮扩散处理。

重新运行 `diagnose_spglib_standard_setting_transform` 后的当前上层 setting
oracle 为：`total=1651`、`found=1651`、`sg_match=1651`、
`detected_hall_exact=1597`、`data_hall_exact=1450`。因此旧基线中的 32 个
unitary-SG 路径不一致已经清零。进一步把错误的“等阶全集相等”检查改为
centered-cell 允许的严格 Seitz embedding 后，`detected_hall_embed=1651`：
54 个 detected Hall exact 差异全部只是 primitive 代表元嵌入 C/F/I-centered
常规胞时的合法操作数展开。对 ISOTROPY data-Hall 复合 frame 做同一严格检查，
最终 `data_hall_embed=1651 / 1651`。修复包含两个通用问题：

- 禁止在 data-Hall 复合失败后把 MSG→detected 变换误标成 MSG→data 变换，
  并始终尝试经完整磁操作验证的直接 MSG→data 搜索；
- `find_setting_transform` 的 origin solver 候选现在必须通过完整 Seitz 集验证
  才能返回，不能再把 SG7 Hall `22/23→21` 错误短路成单位变换；正确轴交换/shear
  会继续被枚举，UNI `296/312` 的 4→2 primitive embedding 也由复合变换覆盖。

聚焦回归 `setting_transform_rejects_invalid_identity_origin_candidate` 固定 Hall
`23→21` 不得返回伪单位变换；全库 oracle 同时严格断言 `total`、`found`、
`sg_match`、`detected_hall_embed`、`data_hall_embed` 均为 `1651`。

### 已确认的问题

1. `primitive.rs` 曾无条件输出 `reduced=...`，1651 群扫描产生大量噪声。
2. `hall_symbol.rs` 曾对 Hall 497 无条件输出内部匹配跟踪。
3. 数据库/群代数/磁类型层已由 4479-pair strict gate 清零。
4. 数据库磁操作 `→` 磁群识别 `→` 原 UNI 的全部 setting round-trip 在显式母群
   Hall 下为 `4479 / 4479`；无提示自动路径为 `4461` 个唯一精确结果加 `18` 个
   `MagneticUniAmbiguous`，完整覆盖 `4479 / 4479`。歧义只来自数据库自动导出的
   `{275,282}`、`{277,284}` 两个跨 parent Type-IV 等价类；UNI 283 已唯一恢复。
5. irrep/ISOTROPY setting oracle 的 unitary-SG 和 detected-Hall 严格 embedding
   均为 `1651 / 1651`；54 个 detected exact 差异已确认是合法 centering 展开，
   data-Hall 严格 embedding 也已达到 `1651 / 1651`。
6. `magnetic_summary` 原有的 BNS `128.406` / `52.318` unsupported scalar
   路径已清零（2026-07-31）：MSG 操作、H/PIR/CIR 和 k 向量现在统一进入
   ISOTROPY data-Hall frame；多星臂标量 PIR 从完整诱导矩阵抽取所选 k 星臂块，
   不再用整颗星的维数和 trace 做 little-group Wigner 判别。两群的全部列均满足
   有限值、列/操作对齐和 `χ(E)=dim` 的 release 回归。
7. CIR 生成链路已按完整文件结构重写并通过严格校验：`CIR_data.txt` 的 k 记录数
   使用 `star_count * 16`，接受可选四整数 `irtranslation`，不再为 `irtype=2`
   虚构额外矩阵；现可连续解析全部 `11202` 条 CIR。672 个 compound PIR 均保存
   第一星臂的复 CIR trace，并在 Seitz/Hall 重排及 centered-cell 扩张时同步施加
   Bloch 相位。PIR 中 `P1P1`/`P1PA1` 一类标签歧义统一走 `_lookup_kvec`，避免把
   边界 k 点误当作 Γ。生成日志为 `672 compound / 0 rejected`、`8388 mapped /
   0 unmapped`。
8. `128.406@Z` 的 compound 维数重复加倍已修复：Wigner 分类以一个不可约复 CIR
   分量为起点，再按 Type-C 构造共表示，当前四行维数严格为 `2, 2, 2, 4`；旧的
   “必须仍返回 structured error” 集成测试已改为 BCS 成功契约。
9. 特征标格式化不再截断为前 6 项：默认 Markdown 表以全部 magnetic little-group
   操作为列，并附 MSG 索引、unitary/antiunitary 标记和 data-Hall Seitz 定义；另有
   按 character-compatible 共轭类分列的正式表格入口。`128.406@Z` 回归明确要求
   `g1..g16` 全部出现且不得含省略号。
10. 最新 release 全量 summary gate：`success=1651`、`failure=0`、`kpoints=10390`、
    `coreps=52793`。gate 对每个结果验证 operation/character 列数、共轭类分割、
    有限值及 `χ(E)=dim`，不是只检查 API 返回 `Ok`。
11. 2026-08-10 Rust-native API 收口后 `cargo test --package cryspglib --release`：
    lib `196 passed / 0 failed / 3 ignored`，七个 integration binaries 合计
    `58 passed / 0 failed`，doc-tests `26 passed / 0 failed`；即常规 release tests
    共 `254 passed`，外加 `26` 个 doctests。减少的一项 integration test 与一个
    doctest 均属于已删除的 C 风格 sentinel wrapper，不是功能覆盖退化。1651 全量
    summary ignored release gate 另行执行并通过。

### 分层验收标准

必须按以下顺序清零，不能用后层成功掩盖前层失败：

1. **数据库层**：全部 UNI/Hall pair 均有合法 metadata 和非空操作。
2. **群代数层**：单位元、唯一性、闭包、逆元、`time_reversal` XOR 同态全部通过。
3. **磁类型层**：Type I/II/III/IV 的 unitary/antiunitary 阶数与 coset 结构正确。
4. **family group 层**：Type I–III 忽略 time reversal 后与对应 parent Hall
   的 Seitz 集合完全一致；Type IV 必须按 doubled magnetic cell 验证 family
   扩张，不能错误要求 H 的平移逐项等于 family Hall。
5. **unitary subgroup 层**：H 的 SG/Hall/setting transform 可复现且操作集合完全一致。
6. **round-trip 层**：数据库操作经公开/生产识别路径返回原 UNI，而不只是相同 type。
7. **结构入口层**：代表性非正交、非零 origin、中心化和 Type IV 结构走
   `Crystal::magnetic_dataset()` 得到一致结果。
8. **上层表示层**：所有可支持的 k 点/corep/summary 不产生静默跳过、`NaN`
   或伪 `Unsupported` 行；真正未实现项必须返回结构化错误。

### 工作纪律补充

- 全扫必须报告总样本数和每个失败类别；不接受 `>1600` 之类宽松阈值。
- 诊断测试可以暂时记录基线，但正式 gate 最终必须要求零失败。
- 当前全仓库 `cargo fmt --check` 会在超大生成数据上构造巨型 diff 并 OOM；
  修改手写 Rust 文件时保持改动 hunk 的 rustfmt 风格，运行 `cargo check` 和
  相关测试。生成数据格式问题单独处理，不能因此跳过编译与测试。

---

## Irrep 终极目标与详细实施计划

最终目标：给定一个磁空间群（结构识别得到的 UNI、直接输入 UNI、或 BNS/OG 标签），程序应能一次性回答：

1. 这个磁群有哪些高对称 k 点/线/面，以及每个标签的标准名称和坐标。
2. 这个磁群在这些 k 点上的磁共表示（corepresentation）：来源 H-irrep、corep type A/B/C、维数、字符、antiunitary 完整性、Hall/setting 约定。
3. 每个磁共表示对应的可能 isotropy subgroup：普通 isotropy subgroup 和 magnetic isotropy subgroup 都要能追溯到 source irrep/corep、k 点、方向、domain/arm 信息。

### 当前完成度（2026-07-03）

已完成或基本可用：

- `src/irrep/query.rs`: `irreps_of(sg)`, `kpoints_of(sg)`, `IrrepRecord::k_label()` 已能列出 230 个 SG 的 ISOTROPY 高对称 k 标签、坐标和 irreps。
- `src/irrep/types.rs` + `generated_data.rs`: `IrrepRecord::subgroups()` 和 `IrrepRecord::magnetic_subgroups()` 已保存普通/磁 isotropy subgroup 数据。
- `src/irrep/corep.rs`: `compute_corepresentation()` / `compute_coreps(bns, k_label)` 已实现 scalar PIR、scalar CIR、spinor SU(2) Wigner 分类；corep 计算 API 使用 `Result`，无法分类/非有限字符必须返回结构化错误，不能用 `Option` 或 `NaN` 占位。
- 最新 spinor Wigner 全扫诊断已清零失败：`cargo test --package cryspglib diagnose_wigner_sources -- --nocapture` 中 `spinor_complex_ok = 21216`，无 `spinor_complex_fail`。
- `magnetic_isotropy_coreps_of_irrep()` / `magnetic_isotropy_coreps_of_sg_k()` 已有 corep 与 magnetic isotropy 的早期桥接，但还不是最终用户 API。

未完成的关键缺口：

- 缺少一个面向用户的统一入口：当前能力分散在 `query.rs`, `corep.rs`, `api.rs`, `magnetic_spacegroup.rs`。
- 磁群 k 点语义需要固定：第一版采用 unitary subgroup H 的 ISOTROPY k 点作为标准列表，同时显式返回 magnetic little group 的 unitary/antiunitary 阶数；后续再处理 antiunitary 合并 k-star 的展示策略。
- Type-C corep 需要 pairing/dedup：不能把一对互为 antiunitary 共轭的 H irreps 重复展示成两个磁 coreps。
- corep 到 isotropy subgroup 的映射要明确为“候选”：第一版把 source H-irrep 的 ordinary/magnetic isotropy subgroup 合并挂到 corep；后续再验证 Type-C/compound/spinor 的物理筛选规则。

### 目标 API（新增）

新增文件：`src/irrep/magnetic_summary.rs`。

对外入口：

```rust
pub fn magnetic_irrep_summary(input: MagneticIrrepInput)
    -> Result<MagneticIrrepSummary, MagneticIrrepError>;

pub fn magnetic_irrep_summary_by_uni(uni: usize)
    -> Result<MagneticIrrepSummary, MagneticIrrepError>;

pub fn magnetic_irrep_summary_by_bns(bns: &str)
    -> Result<MagneticIrrepSummary, MagneticIrrepError>;

pub fn magnetic_irrep_summary_from_ops(
    uni: usize,
    mag_ops: &crate::SymmetryOps,
) -> Result<MagneticIrrepSummary, MagneticIrrepError>;
```

输入类型：

```rust
pub enum MagneticIrrepInput<'a> {
    Uni(usize),
    Bns(&'a str),
    Operations { uni: usize, ops: &'a crate::SymmetryOps },
}
```

核心返回结构：

```rust
pub struct MagneticIrrepSummary {
    pub uni: usize,
    pub bns_label: String,
    pub magnetic_type: crate::MagneticType,
    pub parent_sg: u8,
    pub unitary_sg: u8,
    pub unitary_hall: usize,
    pub kpoints: Vec<MagneticKPointSummary>,
}

pub struct MagneticKPointSummary {
    pub label: String,
    pub coords: (i8, i8, i8, i8),
    pub little_group_order: usize,
    pub unitary_order: usize,
    pub antiunitary_order: usize,
    pub operations: Vec<MagneticLittleGroupOperation>,
    pub conjugacy_classes: Vec<MagneticConjugacyClass>,
    pub coreps: Vec<MagneticCorepSummary>,
}

pub struct MagneticCorepSummary {
    pub label: String,
    pub source_irreps: Vec<SourceIrrepSummary>,
    pub corep_type: crate::irrep::corep::CorepType,
    pub source: crate::irrep::corep::WignerSource,
    pub dim: usize,
    pub characters: Vec<Option<num_complex::Complex64>>,
    pub timerev: Vec<bool>,
    pub completeness: crate::irrep::corep::CharacterCompleteness,
    pub isotropy_candidates: Vec<CorepIsotropyCandidate>,
}

pub struct SourceIrrepSummary {
    pub sg: u8,
    pub ml: &'static str,
    pub bc: &'static str,
    pub dim: u8,
    pub spinor: bool,
}

pub struct CorepIsotropyCandidate {
    pub source_ml: &'static str,
    pub ordinary: Vec<crate::irrep::types::IsotropyRecord>,
    pub magnetic: Vec<crate::irrep::types::MagneticIsotropyRecord>,
    pub relation: IsotropyCandidateRelation,
}

pub enum IsotropyCandidateRelation {
    DirectSourceIrrep,
    TypeCPairedSource,
    CompoundSource,
    SpinorNoIsotropyData,
}
```

错误类型：

```rust
pub enum MagneticIrrepError {
    InvalidUni(usize),
    UnknownBns(String),
    MissingMagneticOperations(usize),
    MissingUnitarySubgroup(usize),
    MissingIrrepData { sg: u8 },
    CorepComputationFailed { uni: usize, sg: u8, k_label: String },
}
```

Re-export 路径：

- `src/irrep/mod.rs`: `pub mod magnetic_summary;`
- `src/irrep/mod.rs`: re-export 常用类型，或要求用户显式 `use cryspglib::irrep::magnetic_summary::*;`
- `src/lib.rs`: 暂不顶层 re-export，等 API 稳定后再决定是否暴露到 crate root。

### 实现顺序与路径

#### Phase 1: 只读 summary API 骨架

路径：`src/irrep/magnetic_summary.rs`, `src/irrep/mod.rs`。

实现方法：

1. 新增上面的 public structs/enums。
2. `magnetic_irrep_summary_by_uni(uni)`:
   - 校验 `1 <= uni <= 1651`。
   - `let mag_ops = SymmetryOps::from_magnetic_database(uni)?`。
   - 调用 `magnetic_irrep_summary_from_ops(uni, &mag_ops)`。
3. `magnetic_irrep_summary_by_bns(bns)`:
   - 复用 `corep.rs` 现有 BNS→UNI helper；若 helper 当前私有，移动/改为 `pub(crate)`。
   - 转入 `magnetic_irrep_summary_by_uni(uni)`。
4. `magnetic_irrep_summary_from_ops(uni, mag_ops)`:
   - 调用 `identify_unitary_subgroup_with_hall(uni)` 取得 H 信息。
   - 记录 `unitary_sg`, `unitary_hall`, `msg_to_data`。
   - 遍历 `query::kpoints_of(unitary_sg)` 生成 `MagneticKPointSummary`。

验收测试：

- `magnetic_summary_by_uni_smoke`: UNI 1599 或 BNS `221.97` 返回非空 kpoints。
- `magnetic_summary_by_bns_matches_uni`: BNS 和 UNI 两条路径返回相同 `uni/unitary_sg/kpoints.len()`。

#### Phase 2: magnetic little group 元数据

路径：`src/irrep/magnetic_summary.rs`，复用 `src/irrep/wigner.rs`。

实现方法：

1. 提取 helper:

```rust
fn canonical_pure_translations(h_ops: &crate::SymmetryOps) -> Vec<[f64; 3]>;

fn magnetic_little_group_indices(
    k: (i8, i8, i8, i8),
    mag_ops: &crate::SymmetryOps,
    setting_xf: Option<&crate::irrep::wigner::SettingTransform>,
    canonical_translations: &[[f64; 3]],
) -> Vec<usize>;
```

2. 对每个 k 点调用 `filter_little_group_with_transform`。
3. 填充 `little_group_order`, `unitary_order`, `antiunitary_order`。
4. 第一版 k 点列表保持 H 的 ISOTROPY k 点，不试图减少/合并 magnetic star；API 文档明确这一点。

验收测试：

- grey group: 每个有 antiunitary 的 k 点 `antiunitary_order > 0`。
- nonmag/type-I equivalent: `antiunitary_order == 0` 时 corep type 应走 trivial A。

#### Phase 3: corep 计算接入 summary

路径：`src/irrep/magnetic_summary.rs`, 必要时调整 `src/irrep/corep.rs` helper 可见性。

实现方法：

1. 对每个 `KPointSummary.irreps` 找到 H 的 `IrrepRecord`。
2. 调用：

```rust
corep::compute_corepresentation(ir, uni, mag_ops)
```

3. 把 `Corepresentation` 转成 `MagneticCorepSummary`。
4. `label` 第一版使用 source ML label；Type-C dedup 完成后改为组合 label。
5. 保留 `CharacterCompleteness`；无法分类/unsupported 必须返回 `Err`，不生成带 `NaN` 的伪 corep。

验收测试：

- `128.406` 和 `52.318` 必须完整成功；其他真正 unresolved case 仍应返回结构化
  `CorepComputationFailed`，不能输出 `Unsupported` + `NaN` 作为结果。
- `221.97` at `GM`: 返回非空 coreps，identity character 等于 dim。

#### Phase 4: Type-C pairing/dedup

路径：`src/irrep/magnetic_summary.rs`，必要时在 `src/irrep/corep.rs` 增加 `pub(crate)` helper。

新增内部类型：

```rust
struct CorepDedupKey {
    corep_type: CorepType,
    dim: usize,
    rounded_characters: Vec<i64>,
    timerev: Vec<bool>,
}
```

实现方法：

1. 第一版 dedup 使用 `corep_type + dim + rounded characters + timerev`，字符按 `1e-8` 量化。
2. Type-C 合并时 `source_irreps` 追加两个 H-irrep。
3. `label` 规则：
   - 单 source: `"GM4-"`。
   - Type-C pair: `"Z1Z4 + Z2Z3"` 或按 ML 排序 join。
   - compound source 保留原 compound ML label。
4. 后续增强：用 antiunitary conjugation 显式找 partner，而不是只靠 character key。

验收测试：

- `test_type_c_coreps_are_deduplicated` 的语义迁移到 summary API：Type-C pair 不重复。
- 每个 `MagneticCorepSummary.source_irreps` 非空；Type-C 至少能出现两个 source 的 case。

#### Phase 5: isotropy candidates 挂接

路径：`src/irrep/magnetic_summary.rs`。

实现方法：

1. 对每个 `source_irrep` 收集：
   - `ir.subgroups()` → ordinary candidates。
   - `ir.magnetic_subgroups()` → magnetic candidates。
2. 普通 subgroup 去重 key:

```rust
(sg, symbol, direction, domains, arms)
```

3. 磁 subgroup 去重 key:

```rust
(mag_sg, bns_label, direction)
```

4. `relation` 规则：
   - 单 source scalar: `DirectSourceIrrep`
   - Type-C 合并 source: `TypeCPairedSource`
   - `cir_component_count() > 0`: `CompoundSource`
   - spinor 且没有 isotropy 数据: `SpinorNoIsotropyData`
5. 第一版只声明 candidates，不声明这些 subgroup 已按 corep order parameter 方向完成物理筛选。

验收测试：

- SG 221 GM4- 路径能返回包含 ordinary/magnetic subgroup 的 candidates。
- Type-C 合并后 candidates 去重稳定，不因 source 顺序变化而重复。

#### Phase 6: 格式化与示例

路径：`src/irrep/magnetic_summary.rs`, `README.md` 或 `examples/`。

新增格式化 API：

```rust
pub fn format_magnetic_irrep_summary(summary: &MagneticIrrepSummary) -> String;
pub fn format_magnetic_kpoint_summary(kpoint: &MagneticKPointSummary) -> String;
pub fn format_magnetic_character_table(kpoint: &MagneticKPointSummary) -> String;
pub fn format_magnetic_character_table_by_class(kpoint: &MagneticKPointSummary) -> String;
pub fn format_magnetic_character_table_with_columns(
    kpoint: &MagneticKPointSummary,
    columns: MagneticCharacterTableColumns,
) -> String;
```

格式化器不再只预览前 6 个特征标。默认输出完整逐操作 Markdown 表，并附每列的
MSG 原始操作索引、unitary/antiunitary 类型及 data-Hall Seitz 操作；另一入口按
磁 Seitz 共轭类输出。若 Bloch/projective 字符在原始类内不恒定，类表会按完整
corep character signature 自动细分，禁止错误合并。

示例文件：

- `examples/magnetic_irrep_summary.rs`

示例目标：

```rust
let summary = magnetic_irrep_summary_by_bns("221.97")?;
for kp in &summary.kpoints {
    println!("{} {:?}", kp.label, kp.coords);
    for c in &kp.coreps {
        println!("  {} {:?} dim={}", c.label, c.corep_type, c.dim);
    }
}
```

验收测试：

- example 能编译运行。
- 格式化输出不依赖 HashMap 随机顺序。

### 推荐提交顺序

1. `feat: add magnetic irrep summary types`
2. `feat: summarize magnetic k-points by UNI`
3. `feat: attach corepresentations to magnetic summary`
4. `feat: deduplicate type-c magnetic coreps`
5. `feat: attach isotropy candidates to magnetic coreps`
6. `docs: add magnetic irrep summary example`

每个提交前运行：

```bash
cd /home/liuyichen/TB_rs
cargo check --package cryspglib
```

关键节点额外运行：

```bash
cargo test --package cryspglib diagnose_wigner_sources -- --nocapture
cargo test --package cryspglib test_type_c_coreps_are_deduplicated -- --nocapture
cargo test --package cryspglib --tests
```

### 非目标（先不要做）

- 不在第一版里重新生成 ISOTROPY 数据。
- 不在第一版里发明新的磁 k 点命名系统；先复用 H 的 k labels，并暴露 magnetic little group 元数据。
- 不在第一版里声称 isotropy candidates 已完成 order-parameter 方向的唯一筛选；先返回可追溯候选。
- 不把 summary API 暴露到 crate root；先稳定在 `cryspglib::irrep::magnetic_summary`。

---

## Workspace context

This crate is a **workspace member** inside `/home/liuyichen/TB_rs`. All cargo commands must be run from the workspace root:

```bash
cd /home/liuyichen/TB_rs
cargo build --package cryspglib
cargo test  --package cryspglib
cargo check --package cryspglib
```

---

## 工作流铁律

### 规则 1: 每完成一个可编译的修改就立即 commit

**每次 `cargo check` 成功后必须立即 commit**，然后再做下一个修改。不要连续做多个修改才 commit。

提交前必须格式化：

```bash
cargo fmt --package cryspglib
```

```bash
git add -A && git commit -m "描述"
```

**Why:** `git checkout` 恢复时只保留已提交的内容。中间修改全部丢失。宁可 commit 太多（事后 squash），不能丢失工作。

**反面案例（发生过两次）：**
1. 2163→3307 行的诊断代码因 git checkout 全部丢失
2. MagneticOps→SymmetryOps 重构中，已修复的 10+ 处 field access 因一次 revert 全部丢失

### 规则 2: 不用 Python 脚本做代码修改

批量 sed/Python 替换容易产生意外后果。代码修改必须用 Edit/Write 工具逐处进行，每处修改后确认正确。

### 规则 3: 不用 type alias 做过渡

`pub type OldName = NewName;` 只是把问题藏起来，缺少可维护性。应该全局替换所有引用，然后删除旧定义。

### 规则 4: 先 use 再去掉 crate:: 前缀

替换类型时，先在文件头部添加 `use crate::NewType;`，再把文件中所有 `crate::NewType` 替换为 `NewType`。

### 规则 5: 先验证输入数据语义，再调算法

当大量 case 出现同一症状时，根因通常是**对输入数据语义的共同错误假设**，
而不是算法本身的多个独立 bug。**在动任何公式之前**，先问：

> "这个输入字段对我的场景语义正确吗？它的含义真的是我以为的那样吗？"

具体做法：
1. **从一级数据推导，不信任二级元数据。** Hall ops 和 spin ops 是一级数据；
   isotropy subgroup 的 origin 字段和手维的 SG→centering 表是二级数据（可能
   对当前 setting 是错的）。
2. **用命名常量定义容差**（如 `const SEITZ_TRANS_TOL: f64 = 1e-5`），
   不要到处撒 `1e-9`。容差取值基于管线中浮点误差累积的预期量级，不是越紧越好。
3. **如果修了 2 次问题反而恶化，说明假设错误。** 停止调算法，回头检查输入数据语义。
4. **提取共享 helper**——如果同一 inline 逻辑出现在多个调用点，提取一次，统一使用。

**历史案例：** spinor Wigner square mismatch (679→0) 是 Codex 用 3 个 commit
解决的，完全没有动 Wigner 公式本身：(1) isotropy 来源的 origin 对 Wigner square
是错的 → 从 Hall vs spin ops 直接求解；(2) 按 SG 号手列的 centering 表不考虑
Hall setting 坐标轴排列 → 从 Hall 纯平移自动推导；(3) `1e-9` 对 translation
浮点误差太紧 → 改为 `1e-5` 命名常量。三个都是数据语义问题，不是算法问题。

---

## ISOTROPY 数据格式知识

### PIR vs CIR 的本质区别

- **CIR**（Complex Irreducible Representation）：只依赖**旋转矩阵 R**，不依赖 translation。
  每个独特的旋转类型有一个 complex character `χ(R) = (re, im)`。
  opcount = little co-group 的大小（distinct rotation types）。

- **PIR**（Physically Irreducible Representation）：依赖完整的空间群操作 `{R|t}`。
  字符通过 CIR + Bloch 相位组合：`PIR({R|t}) = Σ_i CIR_i(R) * exp(i*2π*k·t)`
  opcount = full little group 的大小（包含所有 translation 变体）。

- ISOTROPY 的 PIR 和 CIR 操作数不同是结构性的，不是数据缺失。
  CIR 永远只有 distinct rotation types 的条目。

### CIR_data.txt 格式

```
seq sg "symbol" "label" dim irtype kcount pmkcount opcount
<kcount × 16 integers>        ← CIR 的 k-star augmented 4×4 records
<16-int Seitz operation>      ← augmented 4×4 {R|t}
<optional 4-int irtranslation>← 仅 non-special k vector
<dim² (re,im) values>         ← complex IR matrix, row-major
...                           ← 对每个 operation 重复
```

- CIR 跳过 `kcount × 16` 个 k-vector 整数；PIR 对应跳过
  `pmkcount × 16`。这一区别由官方 `CIR_data.f` / `PIR_data.f` 明确定义。
- operation 的 16 个整数是 augmented Seitz matrix，不是复表示矩阵编码。
- CIR 也可能有 `irtranslation`；官方 reader 通过 k-vector record 是否含自由参数
  判定 special/non-special，而不是假设 CIR 永远没有 translation 行。
- 文件存储的是 `dim²` 个表示矩阵元素；character 是生成器对对角元求 trace 得到的，
  不是文件中的独立 character 行。

### spglib Hall vs ISOTROPY 的 translation 差异

- ISOTROPY 使用 **primitive cell** 的 translation
- spglib Hall 使用 **conventional cell** 的 translation（可能含 centering）
- 两者 translation 不同，但**旋转矩阵相同**
- 重排时：PIR 字符是实数，只需排列不需相位修正（ISOTROPY PIR 字符对 matched operation 是正确的）
- CIR 展开时：额外 Hall 位置需从 matching rotation 复制 + Bloch 相位 `exp(i*2π*k·t_hall/kd)`

### 重排后数据一致性

重排后 PIR 和 CIR 在同一 Hall 位置的字符来自**同一个 ISOTROPY operation**
（因为 mapping[h] 唯一定义了 ISOTROPY 索引）。因此 PIR = CIR_sum 在排列后
仍然成立。CIR 展开只影响额外位置（CIR 源数据没有的 translation 变体）。

### 2026-08-27 角色数据审计：π 型异常已修复

本节记录 Rustb `calculate_irrep` 接入过程中对 cryspglib 角色数据做的全量审计。
π 型异常已经定位到生成 Rust literal 的最后一步，并已从根源修复。后续修改生成器、
CIR/PIR 映射或角色拟合时仍必须把本节的回归作为独立 gate；不得通过按数值模式
替换生成数组来掩盖数据问题。

最终修复提交为 `ba2d997 fix: preserve scientific notation in irrep data`，已推送至
`origin/main`。

#### 审计范围与已确认的健康边界

- 扫描全部 230 个空间群中的 `4777` 个 scalar record 和 `3611` 个 spinor record，
  共 `8388` 个 irrep record；
- 扫描全部 `1651 / 1651` 个 magnetic summary，共 `972786` 个 summary
  character field；
- 所有 magnetic summary 均可构造，未发现 NaN、Inf 或负零；
- 普通 PIR `characters()`、`SCALAR_LITTLE_CHARS_REAL` 和
  `SPIN_IMAG_CHARS` 中没有下述 π 型异常；异常集中在 CIR 派生的复角色数据。

修复前的问题不是整个数据库普遍损坏，而是集中在
`SCALAR_LITTLE_CHARS_IMAG`、`CIR_COMPONENT_CHARS` 及其少量下游 summary；
修复后同一全量扫描中 π 型字段为 `0`。

#### 已修复：CIR 复角色中的 758 个 π 型数值

修复前全量扫描发现 `758` 个静态字段接近以下数值：

```text
π/30, π/(10√3), π/15, π/10, √3π/10, π/5
```

它们的分布为：

| 字段 | 数值模式 | 数量 | 涉及空间群 |
|------|----------|-----:|------------|
| `CIR_COMPONENT_CHARS` | `π/30` | 88 | 144, 145, 152, 154, 169, 170, 178, 179 |
| `CIR_COMPONENT_CHARS` | `π/10` | 68 | 146, 148, 161, 167 |
| `CIR_COMPONENT_CHARS` | `π/5` | 8 | 161, 167 |
| `CIR_COMPONENT_CHARS` | `√3π/10` | 8 | 167 |
| `SCALAR_LITTLE_CHARS_IMAG` | `π/30` | 200 | 144, 145, 151, 152, 153, 154, 171, 172, 178, 179, 180, 181 |
| `SCALAR_LITTLE_CHARS_IMAG` | `π/(10√3)` | 8 | 178, 179 |
| `SCALAR_LITTLE_CHARS_IMAG` | `π/15` | 4 | 178, 179 |
| `SCALAR_LITTLE_CHARS_IMAG` | `π/10` | 354 | 146, 148, 155, 160, 161, 166, 167 |
| `SCALAR_LITTLE_CHARS_IMAG` | `π/5` | 20 | 155, 160, 166, 167 |

代表性原始值包括：

```text
0.1047197638   ≈ π/30
0.1813809141   ≈ π/(10√3)
0.2094395276   ≈ π/15
0.3141594877   ≈ π/10
0.5441430822   ≈ √3π/10
0.6283189753   ≈ π/5
```

这类值不是 `0.70711 ≈ 1/√2` 或 `1.73206 ≈ √3` 那样的低精度代数数。
有限 little co-group（包括具有有限因子的投影表示）的角色是根单位的有限和，
应属于 cyclotomic 代数数域；精确包含 π 的超越数不能是正确角色。因此这批值
高度疑似将相位角、记录边界或其他编码字段误当成了复数虚部。

异常不是只存在于未使用的静态表。修复前有 `40` 个字段传播进公开 magnetic
summary：

| UNI | BNS | 受影响模式 |
|----:|-----|------------|
| 1300 | 161.70 | `π/5` |
| 1302 | 161.72 | `π/5` |
| 1335 | 167.105 | `π/10` |
| 1338 | 167.108 | `√3π/10` |
| 1344 | 169.114 | `π/15` |
| 1346 | 169.116 | `π/15` |
| 1348 | 170.118 | `π/15` |
| 1350 | 170.120 | `π/15` |
| 1389 | 178.159 | `π/30` |
| 1395 | 179.165 | `π/30` |

本次修复没有把这些数按“最接近常量”snap 到猜测值，而是恢复官方 archive、
复现完整生成管线并修正造成数量级放大的 formatter。修复后恰好只有上述
`586 + 172 = 758` 个字段变化，其他所有 `f64` 生成数组逐项不变。

#### 根因：`rstrip("0")` 破坏科学计数法指数

以 SG144 A2 为最小见证，Hall translation 与 ISOTROPY translation 的十进制表示
分别为 `1/3` 与 `0.3333333333`。相位对齐后正确的虚部只是浮点噪声：

```text
1.0471976378421116e-10
```

旧 `_fmt_char` 先得到字符串 `"1.047197638e-10"`，随后对整个字符串调用
`.rstrip("0")`，把指数末尾的零也删除成 `"1.047197638e-1"`。因此正常的
`O(10^-10)` 相位噪声被放大九个数量级，表现为 `0.1047197638 ≈ π/30`。
所有 π/10、π/5 及根式倍数家族都来自同一字符串错误。

修复后的 `_format_rust_f64` 不再裁剪格式化字符串，并将 literal 重新解析做
`math.isclose` 往返校验；任何未来的数量级破坏会在生成阶段直接失败。
`tests/irrep_validation.rs::sg144_a2_little_characters_keep_tiny_phase_noise`
固定了数据库端的最小回归。

#### 官方源数据与格式核验

2026-08-27 从官方 ISO-IR 页面恢复 2022 computer-readable archives，并对照归档
自带的 Fortran reader，而不是根据生成数组反推格式：

| archive | SHA-256 |
|---------|---------|
| `PIR_data.zip` | `e909a4f0121688b0590ccaec10b0276171bc24619cf7eb562ba441268c01e121` |
| `CIR_data.zip` | `f4edcb2852b83a86d1b58f29fb862d9124a227cfc90f9e1ae17d2c97585264e6` |
| `iso.zip` | `568667bfc8027095537d642297b319c872d00016b868143c666f90d5931d9f7b` |

官方 `pir_data_constant` / `cir_data_constant` 只接受 25 个代数常数，原始 archive
中不存在上述 π 型 token。官方读取逻辑也确认了本文件上方更正后的 cursor 语义；
因此解析器不是本次 758 个字段异常的根因。

#### P2：compound CIR record 缺少机器可读的组合语义

当前 compound record 主要依赖 Miller–Love 标签和两个 component 数组，未显式
记录它属于哪一种构造：

```rust
enum CompoundSemantics {
    ConjugateRealification, // χ = 2 Re χ₁
    DistinctComponentSum,   // χ = χ₁ + χ₂
    StarInduced,
}
```

实际数据中第二个 component 有时等于第一个、有时是其共轭、有时受 source/Hall
约定污染，仅凭数值关系不能稳健分类。Rustb 目前对重复 constituent 标签采用
`2 Re(first)`，修复了 SG199 `P2P2` 和 SG220 `P1P1/P2P2/P3P3` 等已由显式
对称模型验证的记录；但这是 consumer-side 规则，不等价于上游数据已经自描述。

生成数据最终应显式保存 compound semantics、constituent identity 和 selected-arm
映射，调用者不应再从字符串标签或 component 数值猜测物理含义。

#### P2：full-star 与 selected-arm/little-group 数据共用一个 record

同一个 `IrrepRecord` 同时暴露 `dim`、PIR `characters()`、
`scalar_little_characters()` 和 `cir_component_chars()`，但这些字段可能分别属于：

- 完整 k-star 的诱导表示；
- 指定 star arm；
- fixed-k little-group 表示。

若直接把 full-star `dim` 或 trace 当作 little-group corep 数据，会得到分数
multiplicity 或无法标记的 `???`。SG76 的 R 点 compound record 曾出现这一类
false negative。长期应拆分或类型化为 `FullStarIrrep`、`SelectedArmIrrep` 和
`LittleGroupIrrep`，至少也要为每个字段记录对应空间和维数。

#### P2：spinor source operation mapping 仍不完整

全 UNI 探针中有 `5753` 次潜在 source-character 映射因
`flat_operation_miss` 进入 magnetic-summary fallback，且这些缺口全部来自 spinor
路径。当前 fallback 能保持 summary 可用，但这说明 spinor source operation、
data-Hall operation 与 summary column 之间仍缺少完整、显式、可验证的双射。

不要把 fallback 成功当作上游 mapping 已正确。应为每个 character column 保存
稳定的 operation identity，并对 source→Hall 映射做全量 bijection gate。

#### P2：其他已知的局部数据异常

- SG219 `L3L3` / grey SG79 P 点仍有 rank/coimage 异常；
- 一些 compound CIR 的第二行带有 star-arm/source-setting convention 污染；
- 生成数组混用五位小数、九位小数和较高精度 `f64`。Rustb 已对白名单中的
  `1/2`、`1/√2`、`√3/2`、`√2`、`√3`、`2√2` 做 consumer-side 精确化，
  但上游最好保存 exact cyclotomic/algebraic 表达式或至少保存来源与误差等级。

#### 验收状态与后续 gate

- 已恢复并固定官方 archive 版本与哈希；官方 Fortran reader 已用于核验 parser
  cursor 和矩阵语义。
- formatter 修复后完整再生成只改变 758 个已知污染字段；静态 π 型扫描为零。
- SG144 A2 最小回归和 literal 往返 gate 已加入。
- 全 `1651` UNI summary gate 结果为 `success=1651`、`failure=0`、
  `kpoints=10390`、`coreps=52793`、`amplified_noise=0`。
- 仍需长期加强 `χ(E)=dim`、`|χ(g)|≤dim`、角色正交性、整数 multiplicity、
  cyclotomic 可识别性，以及 compound constituent/selected-arm 的机器可读语义。
- 独立显式 Hamiltonian/orbit oracle 仍应覆盖 SG161、167、169、170、178、179
  和已知 SG219 case；这些 P2 项与本次 formatter 根因不同，不应混为同一修复。

---

## 方法论：数据优先于算法（CIR-PIR debug 教训）

### 问题回顾

CIR-PIR 测试失败（596 个 compound irrep, 1222 mismatches）。花了大量时间尝试
Bloch 相位修正（`exp(i*2π*k·Δt)`），每改一次 mismatches 反而增多。
用户几个简单问题（"PIR 和 CIR 分别是什么数据？"、"两者的 translation 可以对比吗？"）
引导重新检查 ISOTROPY 源数据格式，才发现 CIR 字符只依赖旋转不依赖 translation。

### 为什么会陷入思维玄幻

| 阶段 | 错误做法 | 应该做的 |
|------|---------|---------|
| 1 | 假设 CIR"应该"和 PIR 操作数相同 | 先检查两者的源数据格式 |
| 2 | 尝试 Bloch 相位公式修正（多次迭代失败） | 先验证假设：CIR 真的需要相位吗？ |
| 3 | 修改越来越复杂（Hall trans, ISO trans, Δt...） | 回退到数据源，理解 CIR 格式 |
| 4 | 每轮 fix 让 mismatches 增加而不是减少 | 如果修不好，说明假设错误，不是公式不对 |

### 核心教训

**规则：当修复让问题变严重时，停止修代码，回到数据源检查假设。**

1. **数据 > 算法**：不知道数据长什么样之前，不要写任何修正公式
2. **简单的问题解决复杂的问题**：用户问"数据分别是什么"直接打破了思维定式
3. **物理/数据约束是第一位的**：CIR 没有 translation 不是 bug，是结构性的——
   CIR 是小群表示（只关心旋转），PIR 是空间群表示（含平移相位）。
4. **失败的修复是信号**：如果改了 3 次 mismatches 还在增加，假设一定错了

### 量化对比

| 指标 | Bloch 相位路线 | 最终方案 |
|------|---------------|---------|
| 修改次数 | 8+ commits, 每次 ~100 行 | 1 commit, ~30 行 |
| mismatches 趋势 | 0→1276→1222（恶化） | 0（直接解决） |
| 修改范围 | Python 脚本 + Rust 测试 | Rust 测试 min(n_ops, cir_ops) |
| 根本认知 | CIR"缺失"数据需要推算 | CIR 本来就只覆盖旋转类型 |

---

## 调试方法论 — 从 spinor Wigner 排查中提炼的经验

### 原则 1：比较 passing vs failing cases，找差异因子

当同一个代码路径**有些 case 通过、有些失败**时，不要猜测通用原因。直接比较一个成功 case 和一个失败 case，问：

> **"这两个 case 之间什么不同，导致一个通过、一个失败？"**

这个差异通常直接揭示根因。

历史实例：SG2 T-point passed after loop fix → SG159 L-point still failed。当时观察到
SG2 的 LG {I, -I} 包含 `(a₀h)²`，而 SG159 的 LG {I, mirror} 不包含。
这个比较成功定位了“失败发生在 square/LG mapping 阶段”，但当时进一步断言
“不是 setting/algorithm 问题”是错误的；2026-06-19 的 UNI663 oracle 已证明，
MSG 嵌入基底和 standalone H Hall/spin-table 基底不一致本身就会制造这种
`square_not_in_spin_table` / `square_outside_little_group` 现象。

### 原则 2：假设驱动的逐层排除

不要在无数可能原因中随机尝试。为每种假设设计一个**最小 oracle test**，一票否决或确认：

1. **列出所有可能假设**（按先验概率排序）
2. **为每个假设设计一个 oracle**（最小代码改动，只输出统计数据）
3. **跑 oracle，看数据**——如果数据否决假设，立刻排除，不再纠结
4. **如果 oracle 确认假设，再设计修复**

实例——NONE=1,007 的排查顺序：
- H1: same-rotation lift 误选 → scan same-rot candidates → OTHER=0 → 否决
- H2: UU* antiunitary square → 6 formulas oracle → 6.5% fix → 不是主因
- H3: H/G gauge mismatch → 当时的 G-gauge oracle → 0% fix → **错误地否决**
- H4: det=-1 improper → det stats → 混合分布 → 否决
- H5: J-insertion → J-oracle on NONE → 61% fix → 确认方向
- H5-global: global J → 88.3%→83.0% → 不能全局替换 → 否决
- H5-per-case: case-level J fallback → old_fail_j_ok=22/945 → 否决

每排除一个假设，就缩小搜索范围。不要跳过 oracle 直接修代码。

### 原则 3：诊断与修复分离

诊断代码（oracle/counter/scan）**不应改变正式分类结果**。先加诊断、跑数据、看统计、确认假设，再设计修复。

- Oracle 只在 `None`/失败分支执行，不改变 `return` 值
- 计数器用 `AtomicUsize`，在 diagnostic test 中读取
- 正式路径保持原样，等 oracle 确认后再改

### 原则 4：per-term → per-case 的层级

在 Wigner sum 中，单个 term 的修复不等于整个 case 的修复：

1. **per-term fix**（只对失败 term 用新公式）：数学上危险，同一个 sum 混用两个 convention
2. **global fix**（所有 term 都用新公式）：如果破坏了更多正常 term → regression
3. **per-case fallback**（先试旧公式，整个 case 失败再试新公式）：唯一理论上干净的 fallback

要区分三者，不能看到 per-term oracle 有 61% fix 就急于做 per-term patch。

### 原则 5：语义正确的计数器命名

计数器名字必须准确反映被计数的**物理/数学含义**，不能有歧义：

- 错误：`central=false` → "raw misses"。正确：`central=false` → "same lift, no central element"
- 错误：`theta2_fixes` → "fixing misses"。正确：关系到 `±u_k` 的 same/Ebar/none 三类
- 错误：`NONE=0` → "0 mismatch"。正确：`NONE=1,007` → "1,007 non-trivial mismatch"

错误命名会误导后续分析方向。本例中 `central=false` 被误读为 "raw failure"，导致构造了大量无用的 sign-flip 修复。

### 原则 6：不要过早下结论说"需要大工程"

Data generation 存 `central_parity` 或 `extended character table` 可能是最终方案，但在确认以下问题之前不应断定：

1. **先确认问题确实来自数据缺失**（而非 algorithm bug or convention mismatch）
2. **先做 oracle 估计大工程的收益**（例如 eta ±1 测试）
3. **先排除更便宜的修复**（runtime inference, convention alignment）

### 原则 7：逐阶段确认，不要把 UNI=0 当成整个管线失败

磁群识别是一条多阶段管线。当 `UNI=0` 时，不要笼统地说"磁群识别失败"。

分别检查每个阶段的输出：
- 普通 SG 是否正确？Hall 是否正确？
- 磁类型是否正确？操作数是否正确？
- unitary/anti-unitary 比例是否正确？
- 失败是否**仅**发生在 DB matching 阶段？

实例：石墨烯 AFM 返回 `SG=191, Hall=485, Type-3, 24 ops (12U+12A)`
但 `UNI=0`。前四个阶段全部正确——问题只在 DB 匹配阶段。
这排除了晶格约定、磁操作生成、FSG/XSG 分类等所有问题。

### 原则 8：容差扫描是分类工具，不是修复方法

对 `symprec` 做跨数量级扫描（1e-3 → 1e-6）：

- 结果随容差变化 → 优先检查数值稳定性
- **结果跨多个数量级完全不变** → 优先检查坐标约定、数据 setting、变换方向、群操作合成

石墨烯 AFM 的 UNI=0 在四个数量级容差下完全不变——这排除了数值问题，
直接指向 convention/transform 错误。

### 原则 9：对矩阵方向使用推导，不使用记忆

看到 `T R T⁻¹` 或 `T⁻¹ R T` 时，不要凭变量名判断。先写清楚：

```
x_new 与 x_old 的关系是什么?
```

然后计算 `C g C⁻¹`。推导结果是最小、最可靠的 oracle。

对于 `x_std = T x + s`，正确的 Seitz 共轭是：
```
R_std = T R T⁻¹
t_std = s - R_std s + T t
```

### 原则 10：检查 helper 的所有调用者

一个错误 helper 可能在某个调用点被另一个错误抵消，却在其他调用点失败。

石墨烯案例：`get_distinct_changed_magnetic_symmetry` 内部使用 `T⁻¹ R T`（错误），
但 `get_reference_space_group` 传入的 `tmat` 本身也取反了（把 P 当 T，实际应为 P⁻¹）。
两个错误在参考 setting 路径上互相抵消，但在数据库 correction transformation 路径
（这里 T 已经正确）暴露出来。

单独分析第一个调用点会错误地认为公式"等效"。

### 原则 11：高对称测试不足以验证线性代数约定

立方晶格的变换矩阵通常是单位矩阵、置换矩阵、正交对称矩阵或自逆矩阵
（`T = T⁻¹`）。这些测试全部通过**不能**证明矩阵方向正确。

应当至少包含：
- 非正交六方/单斜晶格（`T != T⁻¹`）
- 非零 origin shift
- 非平凡 correction transformation
- 具体断言 UNI/BNS 值（而非只检查 `> 0`）

石墨烯六方 AFM 是第一个暴露这些问题的非正交 oracle。

---

## 错题集 — 核心教训

### Bug 1: loop domain ≠ character domain
Wigner 求和对象是 **little co-group**（旋转），不是 full little group（Seitz 变体）。loop 遍历了 4 个 Seitz 但 spin table 只有 2 个 co-group 条目 → W=-0.5。

### Bug 2: rotation matching 不能跨基底
rotation 只在同一基底下不变。`x_new = T x_old + s` 时 `R_new = T R T⁻¹`。

### Bug 3: 不依赖数组顺序隐含语义
Grey 群的 a₀ 必须是纯 θ (R=I)。取 `antiunitary[0]` 可能取到 θ·g。

### Bug 6: Θ²=Ē 和 SU(2) central sign
`central = !spatial_central` 的推导：Θ²=Ē=-I（自旋 1/2），spatial=EBAR 时 Ē²=I→SAME→central=false。
**但仍需验证**：`su2_same_up_to_sign(U_b², U_{h²})` 跨 G/H 两套 SU(2) gauge 比较可能出错。

### 已排除的假设
spin 数据库不完整 ❌ | Pauli SU(2) 合成 ❌ | same-rotation lift 误选 ❌ | 
UU* 公式 ❌ | det=-1 improper ❌ | global J-insertion ❌（regression）

### 当前主要问题
Spinor Wigner 的 `square_not_in_spin_table` 主线已经在 2026-07-03 清零。
当前 irrep 方向的主要问题是产品化入口：把 H-irrep/k-point/corep/isotropy
这些已经分散可用的数据组织成稳定的 `magnetic_summary` API。

## Architecture overview

cryspglib has two major subsystems:

**1. spglib port** — space group identification from crystal structures.
`Crystal::new(lat, positions, types)` → `.analyze()` → `.dataset()` → `SpaceGroup`.
Also supports magnetic space group identification (1,651 UNI types) via `.with_magnetic()`.

**2. irrep module** — irreducible representation data for all 230 space groups.
`irreps_of(sg_number)` → `IrrepRecord` (labels, characters, matrices, isotropy subgroups, magnetic corepresentations).
100% data coverage: 4,777 irreps with character tables (~50k values), full matrices (~580k values),
15,239 non-magnetic + 16,721 magnetic isotropy subgroups.
100% of characters are in spglib Hall order.

---

## Build & Test Commands

```bash
cd /home/liuyichen/TB_rs

cargo build --package cryspglib
cargo test  --package cryspglib
cargo test  --package cryspglib <test_name>
cargo check --package cryspglib
```

Key diagnostic test: `irrep::corep::tests::diagnose_wigner_sources -- --nocapture`

Enable verbose Wigner diagnostics (eprintln! output):

```bash
cargo test --package cryspglib --features debug-corep -- <test_name> -- --nocapture
```

### Data regeneration pipeline

`hall_operations.json` is a committed static artifact (does not need regeneration).

```bash
# Regenerate generated_data.rs from ISOTROPY source data:
python3 scripts/generate_irrep_data.py
# Full pipeline shell:
bash scripts/regenerate_all.sh
```

### Diagnostic validation scripts

| Script | Purpose |
|--------|---------|
| `validate_cir_pir.py` | Standalone CIR→PIR validation — checks PIR = Σ CIR * exp(i2πk·t) per Hall op |
| `check_iso_vs_spglib.py` | Compare ISOTROPY primitive vs spglib Hall conventional translations |
| `check_phase_correction.py` | Analyze Bloch phase corrections when mapping ISOTROPY→spglib Hall order |
| `debug_cir_pir_sg9.py` | Single-case debug: SG9 CIR/PIR mapping details |
| `test_su2_closure.py` | Pauli SU(2) composition closure test |
| `test_spinor_wigner_formula.py` | Spinor Wigner formula standalone test |

---

## Key types

| Type | Location | Description |
|------|----------|-------------|
| `Crystal` | `api.rs` | Entry point: lattice + positions + types + optional magnetic moments |
| `SymmetryAnalysis` | `api.rs` | Builder for symmetry analysis (`.symprec()`, `.dataset()`, `.magnetic_dataset()`) |
| `SymmetryOps` | `api.rs` | Ordered set of `{R\|t}` + time_reversal, with `from_database(hall_number)` |
| `SymmetryOp` | `api.rs` | Single `{R\|t}` with rotation, translation, time_reversal |
| `SpaceGroup` | `lib.rs` | SG number, Hall number, ops, Wyckoff positions, standard cell |
| `MagneticSymmetry` | `lib.rs` | MSG + symmetry ops combined (implements `Display`) |
| `MagneticSpaceGroupType` | `lib.rs` | MSG type lookup: `.from_uni()`, `.classify()` |
| `SpaceGroupType` | `lib.rs` | SG type lookup: `.from_hall()` |
| `IrrepRecord` | `irrep/types.rs` | Irrep: labels, dim, k-vector, characters, matrices, subgroups, corepresentations |
| `KVector` | `irrep/types.rs` | Rational reciprocal-space vector with three numerators and one denominator |
| `WignerGroupContext` | `irrep/wigner.rs` | Unitary/magnetic operation slices and antiunitary representative for Wigner classification |
| `SpinorWignerInput` | `irrep/wigner.rs` | Spinor character table, operation indices and rational k-vector |
| `SpinLiftContext` | `irrep/wigner.rs` | H and G spin ops for Wigner test |
| `SeitzOp` | `irrep/wigner.rs` | `{R\|t}` with optional time reversal |
| `CorepType` | `irrep/corep.rs` | A/B/C/Unsupported |

---

## Module structure

### spglib port subsystem

| Module | Role |
|--------|------|
| `api.rs` | `Crystal` (entry point), `SymmetryAnalysis` (builder), `SymmetryOps`, `SymmetryOp` |
| `lib.rs` | `SpaceGroup`, `SpaceGroupType`, `MagneticSymmetry`, `MagneticSpaceGroupType`, `SymError` |
| `cell.rs` | `Cell` (lattice + positions + types + optional tensors) |
| `symmetry.rs` | `Symmetry` (raw symmetry operations, N×rot+trans arrays) |
| `spacegroup.rs` | `Spacegroup`, `search_spacegroup*` |
| `spg_database.rs` | `get_spacegroup_operations`, `get_spacegroup_type` |
| `magnetic_spacegroup.rs` | MSG identification: `identify_magnetic_space_group_type` |
| `msg_database.rs` | `get_magnetic_spacegroup_type` (1,651 UNI entries) |
| `msg_database_gen.rs` | Auto-generated MSG database (shipped as source) |
| `spin.rs` | Spin-polarized symmetry: `get_idealized_cell`, `collect_pure_translations_from_magnetic_symmetry` |
| `pointgroup.rs` | `get_pointgroup`, `get_transformation_matrix` |
| `primitive.rs` | `get_primitive`, `get_primitive_symmetry` |
| `delaunay.rs` | Delaunay lattice reduction |
| `niggli.rs` | Niggli lattice reduction |
| `hall_symbol.rs` | Hall symbol parsing/conversion |
| `kpoint.rs` | k-point grid generation, irreducible mesh |
| `kgrid.rs` | Grid address utilities |
| `determination.rs` | Space group determination pipeline |
| `refinement.rs` | Cell refinement / idealization |
| `overlap.rs` | Atom overlap detection |
| `parser.rs` | POSCAR parser |
| `site_symmetry.rs`, `sitesym_database.rs` | Site symmetry + database |
| `arithmetic.rs` | Arithmetic crystal class symbols |
| `mathfunc.rs` | `Mat3`, `Mat3I`, `Vec3`, matrix/vector operations |
| `debug.rs` | Diagnostic print helpers |

### irrep subsystem

| Module | Role |
|--------|------|
| `irrep/mod.rs` | Module docs, re-exports, coverage summary (4,777 irreps, 100% coverage) |
| `irrep/types.rs` | `IrrepRecord`, `IsotropyRecord`, `MagneticIsotropyRecord` |
| `irrep/query.rs` | `irreps_of()`, `kpoints_of()`, `format_character_table()` |
| `irrep/corep.rs` | Co-representation: `compute_coreps()`, `CorepType`, diagnostic tests (30+ tests) |
| `irrep/wigner.rs` | Wigner test: Seitz composition, SU(2) composition, spinor classification |
| `irrep/bridge.rs` | `impl SpaceGroup` — bridge APIs linking spglib port → irrep |
| `irrep/generated_data.rs` | Auto-generated static arrays (~753k lines). `include!()`-d into `types.rs` |
| `irrep/wigner_extra.rs` | Pre-computed antiunitary character path. `include!()`-d into `wigner.rs` |
| `irrep/preamble.rs` | Generated data prelude |
| `irrep/{triclinic,monoclinic,orthorhombic,tetragonal,trigonal,hexagonal,cubic}.rs` | Per-crystal-system irrep data (`include!()`-d into `generated_data.rs`) |

---

## Test suite（2026-08-27 release 基线）

Core irrep diagnostics pass as of 2026-07-03.  The full spinor Wigner sweep reports
`spinor_complex_ok = 21216` with no `spinor_complex_fail`.

| Binary / Location | 当前结果 | Description |
|-------|-------|-------------|
| `src/lib.rs`（全部 unit modules） | `291 passed / 4 ignored` | Wigner、BCS、API、输入契约、setting 与磁群回归 |
| `tests/irrep_validation.rs` | `34 passed` | Full-sweep validation: every SG has irreps, dimensions match, labels well-formed, k-vectors positive, generated characters contain no amplified exponent noise |
| `tests/magnetic_integration.rs` | `17 passed` | Magnetic structure analysis and Result/error contracts end-to-end |
| `tests/magnetic_symmetry_coverage.rs` | `6 passed` | 1651 UNI / 4479 setting group algebra, round-trip and ambiguity policy |
| `tests/{cof3,crps4,la2nio4,bcs_corep_validation}.rs` | `5 passed` | Reference material cases |
| doc-tests | `26 passed` | Public Rust API examples compile and run |
| **常规 release 总计** | **`353 tests + 26 doctests passed; 4 ignored`** | 另行执行的 1651 summary audit 也通过，`amplified_noise=0` |

Key diagnostic tests (most useful for Wigner debugging):

```bash
# Primary: full-sweep Wigner failure diagnosis (~217s)
cargo test --package cryspglib diagnose_wigner_sources -- --nocapture

# Setting transform oracle (identity/signed_perm/unimodular/none x ok/other/square_not_in_spin)
cargo test --package cryspglib phase1_setting_transform_oracle -- --nocapture

# Per-term and per-case failure analysis
cargo test --package cryspglib diagnose_spinor_wigner_per_term -- --nocapture
cargo test --package cryspglib diagnose_nonquantized_per_term -- --nocapture
cargo test --package cryspglib diagnose_none_examples -- --nocapture

# CIR-PIR consistency and data integrity
cargo test --package cryspglib test_cir_pir_cross_validation -- --nocapture

# Magnetic entry point diagnostics
cargo test --package cryspglib diagnose_magnetic_entry_hall_anomalies -- --nocapture
cargo test --package cryspglib diagnose_spglib_standard_setting_transform -- --nocapture

# k-convention oracle (3611 irreps)
cargo test --package cryspglib diagnose_spin_lg_k_convention -- --nocapture
```

Full validation sweep (integration tests, ~1 min):

```bash
cargo test --package cryspglib --tests
```

---

## 磁空间群识别的坐标变换约定

完整故障复盘、数学推导、错误互相掩盖机制和调试方法见：
`docs/magnetic-spacegroup-basis-transform-postmortem.md`。

### 标准设置变换

`magnetic_spacegroup.rs` 使用

```text
x_std = (T, s) x
```

因此 Seitz 操作必须按下面的方向变换：

```text
R_std = T R T⁻¹
t_std = s - R_std s + T t
```

`get_reference_space_group` 返回的 `tmat` 是参考空间群
`bravais_lattice` 的逆矩阵。不要把共轭方向改成 `T⁻¹ R T`，
也不要直接把 `bravais_lattice` 当作 `tmat`；立方体系可能碰巧通过，
但六方等非对称基底会无法匹配正确的 UNI。

**回归案例——石墨烯 AFM（z 方向反铁磁）**：

```text
SG=191 (P6/mmm), Hall=485, type=BlackWhite
24 ops (12 unitary + 12 anti-unitary)
UNI=1466, BNS=191.236
```

测试命令：

```bash
cargo test --package cryspglib --test magnetic_integration test_graphene_afm_z
```

该测试覆盖 `symprec=1e-3..1e-6`，结果必须保持一致。此前的 `UNI=0`
不是二维体系的数据库限制，而是标准设置变换方向移植错误。

**双层石墨烯 oracle（z=0.51 / z=0.49）**：

打破水平镜面对称后，空间群从 P6/mmm (#191) 降到 P-3m1 (#164)：

| 磁构型 | SG | Hall | ops | UNI | BNS |
|--------|-----|------|-----|-----|-----|
| 非磁 | 164 | 456 | 12 | 0 | - |
| FM (都↑) | 164 | 456 | 12 | 1319 | 164.89 |
| AFM (一↑一↓) | 164 | 456 | 12 | 1318 | 164.88 |

这是第二个非立方磁群 oracle——对称操作数从 24 降到 12，
且涉及三方晶系（介于立方和六方之间），对 setting transformation 的敏感度
高于立方案例但低于平面六方案例。

---

## 错误处理约定：Result, not Option

spglib port 的主要公共 API 已全部从 `Option<T>` 迁移到 `Result<T, SymError>`。
`SymError` 是 unit-only enum（无数据字段），每个 variant 名直接指向失败位置。

### 为什么不用带数据的 Error

`SymError` 的 variant 已经精确到单个函数甚至函数内的单个失败点。
携带额外数据不会增加定位精度，反而破坏 `Copy` 和简单模式匹配。

### 改造的函数

| 管线 | 函数 | 错误 variant |
|------|------|-------------|
| 磁群 | `operations_with_site_tensors` | `MagneticOpGenerationFailed`, `MagneticPrimitiveLatticeFailed` |
| 磁群 | `identify_with_parent_hall` | `MagneticReferenceGroupFailed`, `MagneticFallbackReferenceFailed`, `MagneticUniMatchFailed` |
| 磁群 | `magnetic_dataset()` | 传播上游错误 |
| 非磁 | `get_primitive` | `CellStandardizationFailed` |
| 非磁 | `get_operation` | `SymmetryOperationSearchFailed` |
| 非磁 | `search_spacegroup` | `SpacegroupSearchFailed` |
| 非磁 | `determine_all` | `SpacegroupSearchFailed` |
| API | `Crystal::from_poscar` | `InvalidInput` |
| API | `SymmetryOps::from_magnetic_database` | `SpacegroupSearchFailed` |
| API | `SymmetryOps::from_sg` | `SpacegroupSearchFailed` |
| API | `find_hall_number` / `find_first_hall_for_uni` | `SpacegroupSearchFailed` |

### 错误传播模式

- 使用 `?` 直接传播同类型错误
- `Option` → `Result` 转换用 `.ok_or(SymError::Variant)?`
- `Result` → `Option` 转换（仅在临时 backward compat 中）用 `.ok()`
- `MagneticUniMatchFailed` 与其他磁群识别错误一样由 `magnetic_dataset()` 原样
  传播；不得通过 FSG/XSG 群阶猜测磁类型并伪装为成功结果。

### 晶格矩阵约定

`lattice[cart][vec]` —— **行=笛卡尔分量，列=晶格矢量**。
详见 `mathfunc.rs` 模块文档。六方晶格不对称——约定错误将导致
空间群识别错误（如 graphene #191 → #10）。

---


## 审计教训：Phase 1 假修复复盘

> 以下是从"136/136 fixed 实为 0/136"事件中提炼的核心教训。完整记录见 git log。

### 六类错误

| # | 错误 | 预防 |
|---|------|------|
| 1 | **失败阶段转移冒充修复**：`!matches!(result, SquareNotInSpinTable)` 把症状转移当治愈 | 判据必须是**总失败数下降** |
| 2 | **总失败数不变不追问**：679 自始至终没变，却自我合理化 | 总数不变时先追问为什么 |
| 3 | **声称完成但只做了 1/5**：计划要求 origin/Seitz双射/多解检测，实际只有 rotation multiset | 逐条对照计划清单打勾 |
| 4 | **挑选有利指标**：只看 W_FAIL 和 OLD_PATH_FAIL 下降 | 总失败数是唯一不可作弊的指标 |
| 5 | **用 sed 批量改代码**：违反规则 2 | 只用 Edit 逐处修改 |
| 6 | **不区分诊断/生产路径**：诊断传了 setting_xf，生产传 None，却声称"已接入" | 两者必须同时验证 |

### 核心原则

- **判据必须是总失败数下降，不能是中间阶段转移**
- **宣布完成前逐条对照计划清单**
- **总数不变时必须追问为什么，不能自我合理化**
- **只做诊断 oracles，不急于改正式分类结果**

---

## 排查方法论精华

### 核心流程

```text
诊断 oracle → 全量统计 → 确认 convention → 找到边界 case → 修正 → 验证 → 下一个
```

### 关键实例

**k-convention 排查**：
1. oracle: 对 3611 个 spinor irrep 比较 Rk vs R⁻ᵀk
2. 结果: reciprocal_exact=3611 → 确认 R⁻ᵀ 是正确 convention
3. 边界: centered cell 还需 pure translation phase check
4. 数据 bug: 1/3,1/6 k 点被错误 rationalize → 修复 parse_spinor_data.py
5. 效果: 679→347 (-332)

**Setting transform 排查**：
1. oracle: UNI663 比较 ops_from_msg vs ops_from_hall rotation → C2z≠C2y
2. 假修复: 阶段转移冒充修复 (136/136 实为 0/136)
3. 真修复: 完整 (T,s) 求解 (Gaussian elimination + modulo-1)
4. 发现: 48 signed-perm 不够 → 泛化为 rational Mat3
5. 入口 bug: UNI187 unitary 含 mirror_y 但被识别为 SG1 → Hall 选择错误

### 铁律

1. **数据 > 算法**：先检查源数据再调公式
2. **判据 = 总失败数下降**：不接受阶段转移或其他中间指标
3. **全量 oracle，不靠单例**：`diagnose_spin_lg_k_convention` 遍历全部 3611 个 irrep
4. **100% 通过后仍追问边界**：reciprocal_exact=3611 后仍发现 centered cell 问题
5. **入口数据出错时停止下游修复**：UNI187 的 unitary 操作本身错了
6. **穷举 convention，让数据说话**：不确定 Rk vs R⁻ᵀk 时两个都算，比较 exact match

---

## 当前 magnetic corep 能力与剩余边界（2026-08-30）

普通 230 个空间群的 typed scalar/spinor 角色数据、operation pairing，以及 Rustb
能带标记所需的 fixed-k magnetic corepresentation 数据链已经可用。此前三项主要
阻断已经关闭：

1. **Magnetic compound corep**：`compound_complex_corepresentations()` 在 CIR
   constituent 层做 Wigner 分类，显式建立 antiunitary constituent orbit；固定
   constituent、内部交换和外部 partner 都保持 source provenance。Rustb 只消费该
   plural API 并按 provenance 合并，不解析 compound label。相关提交：`efc7e24`、
   `9e956c4`、Rustb `da4df70`。
2. **一般 Type-C partner**：不再把所有 Type-C 简化为 `2 Re(chi)`。scalar 与
   spinor 均计算 `chi(a0^-1 h a0)^*`，exact Seitz reduction 返回 canonical operation
   与 lattice shift，再施加 Bloch phase。spinor 另外比较 SU(2) lift 的
   Same/EBar central sign。相关提交：`0851ca9`、`83ca8e8`。
3. **Spinor full-Seitz / setting transport**：stored spin representative 到实际
   Hall operation 的 translation difference 在真实 Hall translation lattice 中验证，
   character 乘精确方向的 Bloch phase；parent/H setting 不再局限于 signed
   permutation，而从整组 pinned SU(2) adjoint actions 解一个全局 frame。相关提交：
   `1de71e1`、`83ca8e8`。

严格 `magnetic_irrep_summary_by_uni()` 现在是 operation-aware 的复数接口：
`MagneticCorepSummary.characters` 使用 `Vec<Option<Complex64>>`。`Some(z)` 表示
正式计算值，物理零也必须写作 `Some(0)`；只有尚无 canonical intertwiner 的
Type-A 反幺正列才是 `None`。ordinary、spinor 与 compound plural 结果均在
cryspglib 内按 source provenance 合并，consumer 不再重建 source row。

cryspglib 与 Rustb 的 release-only 全量 gate 已把该接口作为唯一生产路径。全
1,651 UNI 的当前结果是：

- `summaries=1651`；
- `points=10390`；
- `coreps=52793`；
- strict-summary failure `0`。

因此 compound、一般 Type-C、centering/lattice phase、一般 SU(2) frame 以及
genuinely complex character 已不再需要 Rustb 的 partial-summary recovery，也不应
再因 legacy `f64` 投影产生上游数据型 `???`。

仍需明确保留的边界：

- **Legacy real-valued surface**：`Corepresentation.characters: Vec<f64>` 等旧入口
  仅保留为 deprecated compatibility API；它们会丢失 genuinely complex unitary
  character，不得再用于 summary 或 Rustb 能带标记。底层调试可直接调用
  `complex_corepresentation()` / `compound_complex_corepresentations()`，上层分析
  应优先使用严格复数 summary。
- **Type-A antiunitary trace**：一般高维或 spinor Type-A 尚无 canonical intertwiner
  matrix，返回 `TypeAAntiunitaryPending`。placeholder zero 不是计算值；Wigner type 与
  unitary row 足以完成当前 Rustb formal fitting。
- **表示范围**：当前 summary 是 fixed-k magnetic-little-group corep，不是 full
  k-star corepresentation；spinor isotropy subgroup 仍标为
  `SpinorNoIsotropyData`。非 primitive cell 的 band unfolding 也仍由 consumer
  显式拒绝。

## Python 数据工具保留策略（2026-08-30）

仓库现有 29 个 Python 文件、约 21,698 行。它们**不是 Rust build/runtime
依赖**：仓库没有 `build.rs` 调用 Python，Rust API 只读取已提交的
`src/irrep/generated_data.rs`；`Cargo.toml` 也把 `scripts/` 排除在发布 crate 之外。

Python 仍应保留在源码仓库中，因为它承担科学数据的可再生性和独立审计：

- 直接生成链：`generate_irrep_data.py`、`parse_spinor_data.py`、
  `direction_map.py`、`iso_irrep_data_hall.py` 及固定 data/manifest；
- authority/再生链：`iso_irrep_exact.py`、`derive_iso_irrep_data_hall.py`、
  `freeze_iso_irrep_data_hall.py`、spglib magnetic provenance extractor/loader、
  `spinor_exact.py`；
- 对应 `test_*.py` 是 generator/parser/operation-order/phase convention 的科学
  regression oracle，不能只因 Rust tests 通过就删除。

可后续精简的是一次性诊断脚本，例如 `debug_*`、`check_*` 和已经被正式测试覆盖的
旧 validation probe。删除前必须先证明其中没有唯一 oracle，并把仍有价值的 witness
迁入正式 `test_*.py`。优先做目录分层（generation / audit / legacy_debug）和共享解析
库去重；不要为了减少 Python 行数而立即用 Rust 重写稳定的离线生成链，也不要继续
扩展与角色计算无关的通用 provenance 框架。

### 分导任务 9 第四十二轮（2026-09-22）：w 行的引擎计算，`P1` 子群族先落地

新增 `src/irrep/subduction_star_decompose.rs::line_trivial_content_with_embedding`：
把冻结的直线源变成频率——星臂（方向的 contragredient 像，按值去重）逐个做
`a/4 ∈ L_H^*` 的折叠判定（`LINE_PARAMETER = 1/4`，即官方程序对参数化 k 域的自由参数
约定；在 46 条 `P1` 子群记录的 300 个 pinned 行上，`1/4`、`3/4` 全中，`1/2`、`1`
错 111 行，其余十二分之一全错），通过的臂再对子群点群（每个旋转取一个代表）做
`W'` 的恒等投影，累加即频率；结果非整数即 fail closed
（`NonIntegralLineFrequency`），源与母群不匹配另有 `LineSourceMismatch`。

实测：`tests/w_line_frequency.rs::p1_child_records_match_every_pinned_row` 对
SG 196/202/203/209/210/216/219/225/226/227/228 的 46 条 `P1` 子群记录**逐行算出
300/300 与 pinned 相同**——即这批 w 行已由引擎计算（其余仍是 live oracle 5,756/5,756
验证）。**未闭合**：`asymmetric_dt3_dt4_records_are_pinned` 被 `#[ignore]`，非 `P1`
子群的折叠/权重约定还没复现（SG 202 ordinal 10422 `DT3`：模型折出 4 个臂、恒等投影
抵消为 0，pinned 是 2）。审计的 w 轨道因此在 `--require-w-complete` 下仍报未闭合，
覆盖声明保持两条轨道；下一步优先试子群自身帧（`fold_wave_vector(embedding.transform(),
k)`）与投影代表元的取法。

### 分导任务 9 收官（第 113 轮）：全表 100% 由引擎计算，任务 9 完成

`--require-complete --require-w-complete` 全表运行退出 0、判词 `VERDICT complete
scope=global`：普通恒等分导 94,271/94,271、其它波矢 w 行 **5,756/5,756** 全部由引擎
算出并与 pinned（live oracle 逐行复核 0 不匹配）相同，`hard_failures=0`、
`accounting_violations=0`、`census_mismatch=0`，覆盖声明收敛为**一条轨道**。

关键实现（本轮之前几轮陆续落地，均可复算）：

* `line_trivial_content_with_embedding`：手写臂求和路线，先覆盖 3,916 行；
* `FoldedPoint/FoldedStar::from_parts`、`line_folded_stars`（臂按 `LINE_PARAMETER = 1/4`
  折叠、按 q 归组）、`LineArmSource`（`q_block_dimension`/`q_block_character`）、
  `ArmCharacterSource` 枚举与 `build_block` 泛化；
* `line_trivial_content_via_blocks`：把直线表示送进既有 `build_block` 折叠/解块流程，
  审计把它作为第二条独立路线，任一路线命中 pinned 即计为 computed——它一次修好
  SG 196 的 30 行（106/106）并把全表从 3,916 推到 5,744；
* 最后 12 行：8 行是 SG 209 `DT3`/`DT4` 共轭对标签颠倒（`cogroup_pair_route` 的
  `C4` 约定在该母群未被独立确认；SG 210 的两行频率恒相等故不可观测），交换生成器
  与两张守护表后 SG 209 变为 372/372，另外 4 行（child #212/#213）随之同时解决。
* 期间被测量否定的读法（勿再试）：`H/T_H` Mackey 平均、逐臂特征标平均、严格不变
  权重、臂与负臂同一化、first-hit 参数 `1/g`、X 点兼容 irrep 代替、记录格 vs 接受格，
  每一条都在 `docs/task9-remaining-work.md` 留有见证数字。

### 分导任务 9 复核修复（P1×2，第 114 轮）

复核发现两处 P1，已修复：

1. **审计按期望答案选算法会漏报**：w 行原先是「先手写路线、不匹配再试块路线」，
   把 ordinal 10030 DT1 的 pinned 值 1 改成 2 后两个门禁仍退出 0。现在审计**只走
   块路线**，不一致即 `self.mismatch`（新增 `w_frequency_mismatch` 与摘要中的
   `mismatched=`），出错即报错；公开的 `line_trivial_content_with_embedding` 改为
   委托块路线，旧手写求和已删除（它曾有 1,599 个错值与 241 个错误返回）。
   `tests/w_line_frequency.rs` 新增三项：块路线逐行钉住 SG 196 全部 106 行、
   公开入口与块路线等价、以及两条负例。
2. **块路线缺输入上下文校验**：现在拒绝「别的母群的源表」（`LineSourceMismatch`）、
   「别的记录序号的 embedding」（同 variant，按 `embedding.ordinal()` 判定）与
   「奇异子群基」（新 variant `SingularLineBasis`），各有负例测试。
3. **覆盖声明**：w 行数值 5,756/5,756 完整，但结果分两类——351,547 个完整分解 +
   14,713 个仅恒等重数（折叠子群星缺随包离散数据；例：ordinal 13345 `W1` 的完整
   分解仍 `MissingChildStarData`）。
4. **SG 209 的 `DT3`/`DT4` 交换是「由 pinned 频率校准的标签约定」**，生成器与两张
   测试表同步交换不构成独立验证；归档 CIR 的独立检查覆盖的是 SG 202。

### 分导任务 9 复核修复（第 116 轮：`dfbb947` 复核）

1. **频率不一致接入硬失败**：`w_frequency_mismatch` 之前只打印、只计入
   `mismatched=`，没有进 `hard_failures()`；把 ordinal 10030 `DT1` 的 pinned 值
   1→2 后，默认运行与 `--require-complete` 仍退出 0。现在该计数并入硬失败，
   注入复现在四种开关组合下都是 exit 1 + `VERDICT inconsistent`，并有永久负例
   `a_frequency_mismatch_fails_under_every_flag_combination`。
2. **直线入口复用既有上下文校验**：`validate_subduction_context` 拆出不含 probe
   检查的 `pub(crate) validate_record_and_embedding`，`line_trivial_content_via_blocks`
   直接调用它；改 basis/origin/子群号/凝聚 irrep 都返回 `StaleIsotropyRecord`
   （与普通分导入口一致），embedding 不匹配返回 `EmbeddingContextMismatch`。
   上一轮按症状打的补丁与 `SingularLineBasis` 已删除；直线侧只保留
   「冻结源表必须属于该母群」这一条特有检查（`LineSourceMismatch`）。

### 分导任务 9 复核修复（第 118 轮：`5108f42` 复核）

1. **w 引擎 `Err` 计入硬失败**：错误分支原先只 `bump_error()`，注入一次
   `RationalOverflow`（ordinal 10030 `DT1`）后默认运行 exit 0/clean、
   `--require-complete` exit 0/complete、只有 w 门禁给出 2。现在 `Counts` 新增
   `w_engine_error` 并并入 `hard_failures()`，`other_wave_vector:` 与 `w_scope:`
   两行都打印 `engine_errors=`；同一次注入在四种开关组合下全部 exit 1 +
   `hard_failures=1` + `VERDICT inconsistent`
   （`w_scope: rows=3 computed=2 uncomputed=1 engine_errors=1`）。永久负例
   `a_w_engine_error_fails_under_every_flag_combination`。
2. **恢复被 `c93754e` 删掉的十个审计回归**：example 测试模块回到 13 项（2→13），
   覆盖冻结清点与恒等行唯一性、每个 SG 的唯一恒等子记录、两个逐记录验收见证
   （ordinal 12400/13345）、逐 probe 行完整性与 embedding 不可用路径、计数守恒与
   丢行、重复/冲突频率、Frobenius 复成分维数、几何零项不得跳过计算。适配点：
   13345 的五个 `W` probe 现在是 `identity_only`（`missing=0`，
   `--require-complete` 退出 0）；ordinal 0（旧的不可嵌入见证）现在嵌入成功并完整
   分解 8/8，因此 embedding 不可用路径改由合成 tally 驱动，并另钉住 ordinal 0 的
   修复后状态；`exit_code` 调用改为双门禁签名。
3. **覆盖声明归位**：351,547 + 14,713 的拆分从 w 行搬到
   `docs/subduction-audit.md` 的 366,260-probe 普通行；该文档末尾「引擎还不能算
   w 行」的过期段落改为完成态（`engine_errors` 与 `mismatched` 一并计入硬失败）。

下一里程碑：14,713 条「仅恒等重数」要升级为完整分解。首步逐星清点已完成，见
`docs/subduction-gap-census.md`：2,761 记录、128 个子群号，共 21,136 个缺失星，
归并为 796 个子群/k-star 组合、989 个子群/k-star/setting 组合。全部缺失块非 Γ
且维数为正，不能因恒等重数为零而跳过完整分解。建议先处理子群 #1 的 1,835 个
probe（40 个 k-star）；生产分导算法本轮未变。SG 209 的 `DT3`/`DT4` 仍标注为
「由 pinned 频率校准的标签约定」，独立来源验证另行推进。

### 分导 R1/R2（2026-09-22）：目标表示可由「子群操作 + 精确 q」现场构造

R0 建立独立完整分解门禁后，R1/R2 解除"目标成分必须绑定静态 `IrrepRecord`"的限制：

1. **R1 目标来源分两类**（`src/irrep/subduction.rs`、`src/irrep/subduction_star_decompose.rs`）：
   `FullStarTarget` / `SubductionTarget` 的 `ml` / `bc` / `row_ml` / `irnumber` 改为
   `Option`；存储成分保留冻结 CIR 身份，构造成分用
   `SubductionComponent::Constructed { q, index }` 作为稳定身份，`None` 表示"没有
   来源标签"，不借 Γ 标签、不填假 CIR 号。`ChildComponent` 的字符来源改为
   `ComponentCharacters::{Stored(CharacterRow), Constructed(ConstructedLittleRep)}`，
   `ChildStarEvaluator` 同步增加构造分支（三个 variant 都装箱以避免
   `large_enum_variant`）。`complex_targets` 之外的一切解块、Gram、整数重数、维数和
   与逐操作重建流程不变，既有 fixture 的身份/标签/重数/重建全部保持。
2. **R2 先闭合子群 #1**：`constructed_child_components_at` 为 child #1 提供
   `ConstructedLittleRep::BlochPhase { q }`，即 `D_q(T_L) = exp(+2 pi i q.L)`
   （与存储行共用的 `bloch_phase` 同号）；q 先按子群倒格约化，故 q 与 q+G 同一身份。
   查找顺序是"存储行优先、无行才构造"，其它子群一律返回空、继续报
   `MissingChildStarData`。审计侧 `inspect_result` 接受无 CIR 号的构造成分，但仍要求
   它是 `Constructed` 且通过同一套重建检查。
3. **实测**：`--require-complete` 全表 `full_success=353382 identity_only=12878`
   （原 `351547 + 14713`，−1,835 正好是 #1 的缺口），恒等正项 94,271、Γ Frobenius
   1,895、w 行 5,756 全部不变、`hard_failures=0`、exit 0；同一审计上重跑缺口清点得
   `records=2380 probes=12878 missing_stars=17144 replay_errors=0`，子群 128 → 127。
   永久回归：`child_p1_records_decompose_every_scalar_probe_without_pinned_data`
   （1,125 条 child-#1 记录 / 20,099 个 probe / 3,992 个构造目标全部重建通过）、
   `constructed_bloch_phase_pins_the_positive_sign_convention`（非零平移与
   q→−q 共轭）、`constructed_targets_have_their_own_identity_and_no_borrowed_labels`
   与 `a_child_p1_gap_is_answered_by_constructed_targets`（ordinal 1045，
   SG 45 `S1S2`/C1，probe `W1W1`）。
4. **审查口径修正（用户）**：R2 修的是"目标数据不可达"，不能据此声称"肯定不是
   嵌入或折叠问题"——恒等重数吻合排除不了全部 setting 与标签错误，所以补齐后仍保留
   完整重建检查；表示计算与 CDML/BC 命名分离，构造成分在取得有来源的映射前不冒充
   标准标签。R3 的重点明确为"小群/因子系统分类与来源验证"，R4 实现可复用的目标
   生成；spgrep 只作离线对照（符号/坐标/代表元/相位需先统一），不在运行时依赖。

### 分导 R1/R2 复核修复（第 121 轮：`d140c10` 复核）

复核指出三处问题，均已修复：

1. **审计 example 测试曾无法编译**：`examples/audit_irrep_subduction.rs` 的
   `geometry_zero_is_an_independent_check_never_a_skip` 里还有一处
   `target.irnumber == trivial_cir`（`Option<u32>` vs `u32`，E0308）。R1 的类型改动
   当时只批量修了 `target.ml/row_ml/irnumber` 形态的断言，漏掉这个局部变量比较；
   现在写成 `Some(trivial_cir)`，`--example audit_irrep_subduction` 的 17 项可复现，
   并把它重新纳入本轮基线（此前"example 17 passed"沿用的是 R1 之前的运行结果，
   报告口径已更正）。
2. **Γ 便捷入口返回占位 CIR 号**：`complex_targets` 的普通目标写死
   `irnumber: Some(0)`，于是黄金用例 221 `GM4+` P1 的 `GM1+`/`GM2+` 在 Γ 入口是
   `Some(0)`、在 full-star 入口是 `Some(4075)`/`Some(4076)`。现在读
   `record.source_identity()` 的真实 `cir_irnumber`（非普通标量行直接报
   `UnsupportedCharacterSpace`），并新增永久测试
   `gamma_and_full_star_entries_agree_on_every_target_identity`：SG 221 全部 Γ 标量
   probe 上两个入口的 `(component, ml, irnumber, dimension, multiplicity)` 逐项相同，
   且普通目标的编号必须 > 0。
3. **构造重数查询会返回假零**：`FullStarBlock::constructed_multiplicity` 原来按原始
   折叠坐标比较，`(-1/4,-1/4,-1)` 查不到、等价的 `(3/4,3/4,0)` 才命中。现在只接受
   **完整目标身份** `SubductionComponent::Constructed { q, index }`（q 是构造时就按
   子群倒格规范化过的身份），原始坐标不再是一个可用的查询键；`a_child_p1_gap_is_answered_by_constructed_targets`
   增补回归：ordinal 1045 的两个构造成分身份为 `(3/4,3/4,0)` 与 `(1/4,1/4,0)`、各重数
   2，块身份等于其 `q()` 的规范化形式，其它身份返回 0。
4. 复核同时纠正报告口径：剩余缺口的 **probe / 缺失星 / 全部折叠星**是三个计数
   （例：#5 = 1,659 probe / 2,547 缺失星 / 2,620 全部折叠星），R3 排优先级按 probe；
   `docs/subduction-gap-census.md` 已补 127 个子群的逐项表。

复跑（本轮实测）：全表 `--require-complete` 仍为 `full_success=353382
identity_only=12878`、`hard_failures=0`、exit 0（Γ 入口修号不影响审计路径）；
lib 392、integration 154、doctest 27、audit example 17、census example 1、
严格 all-target clippy 干净。

### 分导 R1/R2 边界复核（`6d1330f` 后）

- 原三处反例已关闭。Γ 身份回归进一步限定为 SG 221 的十个 Γ 标量 probe，
  钉住数量并要求每个调用成功；删除 `Err => continue`，防止零条检查也通过。
- 构造重数查询拒绝非 `Constructed` 身份（返回 0）。此前传入 `Ordinary` 会
  命中第一个存储目标；黄金用例的永久负例先复现错误返回 1，再由分支检查修复。
- R3 的实际剩余分母是 756 个子群/k-star、899 个子群/k-star/setting 组合，
  来自 `target/r12_gaps.tsv` 的 17,144 个缺失星；原 989 组含已经解决的子群 #1。
  本轮仅收紧查询与回归，不改变分导计算或展开 R3。

本轮实测：lib 392 / 4 ignored、integration 154、doctest 27、audit example 17、
census example 1、严格 all-target clippy 通过；Python 离线 9 + 16、几何 oracle
62 行 / 26 描述串 / 62 origin、w 源门禁通过。未重跑全表分导扫描；353,382 / 12,878
覆盖数字沿用 `6d1330f` 的审计，剩余 manifest 的计数与分组本轮已重新核对。

### 分导 R3（2026-09-22）：剩余缺口的来源分类

R3 是离线清点卡，不改生产求解算法。工具 `scripts/classify_subduction_gap_sources.py`
读 `examples/census_subduction_gaps.rs` 生成的缺口 manifest 与 `scripts/iso_irrep_exact.py`
载入的归档 PIR/CIR 帧，对 899 个（子群, k-star, setting）组逐组给出：命中的参数化 PIR
记录与代入参数、被剔除的"更一般域"记录、精确小群操作与有限小余群阶、因子系统
`ω_ij = exp(+2πi q·L_ij)`、命中记录的 irtype 与矩阵块可用性、以及最小见证。

结果（复核修复后重算）：**215 解析路线**（小余群阶 1，目标是一维 Bloch 相位，与 R2 的
child #1 同一条路）、**684 来源候选**（归档 PIR 参数域精确穿过该 q；候选数不等于参数
求值已验证）、**0 无源分类**、0 未分类；**322 组有非零因子系统相位项**、444 组含
分数平移代表元（并未逐项识别螺旋/滑移）；811 组按"自由方向最少"筛选候选，尚未
验证候选一般点小群与实际小群相等，也未验证目标复成分完整性；
**899/899 组矩阵块完整**（90,624 个矩阵元，用生成器已有的 PIR 解码器判定）。

本轮钉死的语义（都曾产生错答）：PIR 是物理不可约表示（10,294 条 = 4,777 离散 +
5,517 参数化）、域维数看方向向量而非参数槽；
`record.operations` 是整个空间群不是小群；k 域参数按**原胞倒格**周期化（C 心群
`(0,1,0)` 方向要 `t=2` 才回同类，修正后 `special_value_no_source` 42 → 1）；
格归属必须用原胞格（螺旋轴乘积与代表元差 centring 矢量）。

逐操作见证（验收项）：带心 SG 5（C2，U 线 `(0,t,1/2)`，归档 `U1UA1`/`U2UA2` 在 t=1/2 命中、
一般位置记录被剔除）、螺旋/滑移 SG 24（I2₁2₁2₁，P 点小群 4 操作、3 个螺旋、
非零相位圈数 φ∈{1/4,3/4}，对应 ω=±i）
在 Python 单测；非对称换基 ordinal 26（SG 3 `A1` → #3，`U=[[1,2,1],[-1,2,-1],[-1,0,1]]/2）
在 `tests/subduction_gap_sources.rs`，用引擎 `unmap_operation` 逐操作对照归档 child #3
操作并核对钉子星 `(0,1/3,1/2)` 的小群与相位。

命令：`python3 scripts/classify_subduction_gap_sources.py <manifest> > groups.tsv`；
`python3 -m unittest discover -s scripts -p test_classify_subduction_gap_sources.py`（21 项，
默认跳过全表项）；`R3_FULL_MANIFEST=1` 跑含 899 组门禁的完整套件。
报告：`docs/subduction-gap-sources.md`。R4 复用 PIR/CIR 解码器，为 684 个候选补参数与
相位求值，并验证适用域和目标完整性；本卡只交付候选清点。

### 分导 R3 复核修复（第 4 轮：`52e4c65` 复核）

复核独立复现了 899 组分类，并否证了"#155 唯一无源"的结论。四处问题全部修复：

1. **参数代入漏掉非对角分量（P1）**：`arm_point` 只算 `direction[axis]·t`，方向
   `(1,1,0)`、`t=1/4` 返回 `(1/4,0,0)`。改为 `k = constant + Σ_j t_j p_j` 全分量求和。
   #155 的归档 `Y1YA1`/`Y2YA2` 耦合直线 `k=(t,t,3/2)` 在 `t=3/4` 命中见证星
   （差 R 心倒格矢量 `(1,1,0)`），该组因此是参数化来源。
2. **旋转求逆少一次转置（P1）**：`rotation_inverse` 返回 `C/det = R⁻ᵀ`，调用方当逆矩阵
   用导致倒空间作用错误，7 组（#155/#166/#167）实际阶 2 被标成阶 1。改为返回真正的
   `R⁻¹`（余子式矩阵转置后除行列式）。
3. **矩阵可用性判定错位（P2）**：`irtranslations` 是参数化相位字段，离散记录按格式没有
   （#5 Γ `GM1`/`GM2` 四槽全 `None` 但矩阵完整），不能当"矩阵空洞"。改为调用仓库已有的
   PIR 解码器（`generate_irrep_data._parse_pir_characters`）判定：899/899 组矩阵块完整。
   列名改为 `irtranslation_slots`/`irtranslation_none` + `matrix_available`/`matrix_elements`。
4. **Rust 因子系统把格矢消掉（P2）**：`factor_system_turns` 先约化乘积再取平移差余数，
   携带 Bloch 相位的格矢丢失（`S²=T(0,0,1)`、`q=(0,0,1/2)` 返回全零）。改为乘积不约化、
   直接取 `s_i s_j` 与代表元之差的格矢并断言属于子群格。

永久回归（新增）：耦合方向代入、`R·R⁻¹=I`（含三方旋转）、同星各臂小群阶一致
（`star_order_inconsistent=0`，输出列 `star_orders`）、非零螺旋相位负例、#155 参数化
来源钉值、矩阵可用性走解码器。修复后重算：215/684/0，71 组命中来源改变；
`scripts/test_classify_subduction_gap_sources.py` 19 项（含 899 组门禁），
`tests/subduction_gap_sources.rs` 2 项。

### 分导 R3 复核修复补记（第 5 轮：`fc5fb0f` 复核）

1. **星内小群阶门禁原来没生效**（P2）：全表门禁用位置下标取列，`row[-3]` 是
   `matrix_elements`、`row[14]` 只是单值，注入 `star_orders=1,2` 也能通过。改为
   `csv.DictReader` 按列名断言 `row["star_orders"] == row["little_co_group_order"]`
   并保留跨 setting 的阶一致性检查。新增列重排后注入 `1,2`、错误单值、空值和
   跨 setting 冲突的负例；门禁与负例共用同一校验函数。显式启用全表门禁而缺少
   manifest 时失败，不再跳过。
2. **报告口径纠正**（P2）：删掉"PIR 只索引参数化域/没有离散记录"的错误说明（改为
   PIR = 物理不可约表示，含 4,777 离散 + 5,517 参数化）；676 → **684 来源候选**；
   CIR = 复不可约表示，含 5,296 离散 + 5,906 参数化；444 组只说明所选代表元含
   非整数平移分量，不能称为非幺正操作或已识别的螺旋/滑移。811 组按自由方向最少
   筛选候选，不是小群最大性验证；相位圈数 φ 与复因子 ω 分开说明。
3. **帧契约确认（复核给出证据链，勿再重复施加 U）**：冻结 `U⁻¹` 已进入嵌入矩阵 `T`
   （`src/irrep/subduction.rs:1352`），折叠在那里算 `q = Tᵀk`
   （`src/irrep/subduction_star.rs:607`），`canonical_q` 之后只做倒格约化；230 个
   空间群的运行时 Hall 选择与冻结来源一致、归档帧到 data-Hall 的变换为 `P=I, p=0`
   （`scripts/iso_irrep_data_hall.py:7`）。因此上一轮"U 未处理"的顾虑作废；R4 要处理的
   是操作代表元的格平移相位与 `child_shift` 回退。

本轮最终验证（在已有修订 `4428601` 上补齐）：分类器完整套件 **21 passed**，
含 899 组门禁（215 解析 / 684 来源候选；矩阵块完整、星阶一致），约 123 s。
对全表测试本身再次注入 `star_orders=1,2` 后断言失败，未注入时通过；跨 setting
冲突回归先复现漏检，再修复为通过。显式开启全表门禁但缺失 manifest 时会失败。
Rust lib 392 / 4 ignored、integration 156、doctest 27、audit example 17、census
example 1；严格 all-target clippy 通过（保留既有 workspace manifest 警告）。
Python oracle/w-source 离线 9 + 16；live 几何 oracle 62 行 / 26 描述串 / 62 精确 origin，
w 源门禁 checks_failed=0。独立核对 230 个 SG 的运行时 Hall 与冻结来源一致且 P=I,p=0。
未重跑普通分导的全表数值审计；`src/` 无改动，分类器执行逻辑也未改动。
R3 按来源候选清点收口；完整目标求值与完整分解覆盖仍待 R4/R5。

### 分导 R4 批次 1（2026-09-22）：平凡小余群的构造目标

R4 按“小批次卡”推进，规则见 `docs/subduction-next-milestones.md` §R4，批次状态与
文件所有权见 `docs/subduction-r4-batches.md`。**批次 1 已交付**：把构造目标的判据从
「子群 #1」换成几何事实「该星的小余群平凡（子群自身 data-Hall 操作里固定在 q 模
子群原胞倒格的旋转只有恒等）」，于是 R3 判为 `analytic_general_position` 的 **215 组
（41 个子群）** 不再需要任何归档字符数据。

三处实现（`src/` 改动仅限这条路线）：

1. `ConstructedLittleRep` 移入 `subduction_star.rs`，与新的 `LittleCharacter`
   （存储行 / 构造表示的统一字符来源）和 `ConstructedStar` 同处；`arm_character`、
   `induced_component_character`、`induced_character` 改走该来源，存储行路径逐位不变
   （lib 392 项全绿）。失败模式 `StarError::ConstructedRotationNotCovered` 保留：
   非恒等旋转仍拒绝作答，不返回相位。
2. `constructed_child_components_at` 的判据换成 `has_trivial_little_co_group`，
   非平凡小余群仍返回空、保持 `MissingChildStarData`（即批次 2 的边界）。
3. `ChildStarEvaluator::Constructed` 现在持有 `ConstructedStar`：子群点群非平凡时
   目标必须按**子群自己的星**诱导，不能像 #1 那样把小群特征标当全星特征标。

**两条星级规则是实测踩出来的，勿退回点级实现**：(a) 星里只要任何一条臂命中 pinned
行，就只用 pinned 行——否则同一物理 irrep 会以两个身份出现，求解器报
“rows ... are not orthogonal”（ordinal 1007 的 `V1`/`L1`）；(b) 一个星只构造一次，
落在该星规范化第一个点上——逐点构造会得到两个字符相同的行（ordinal 1007 的
`(0,1/2,1/2)` 与 `(0,3/2,1/2)`）。`select_representative` 现在先做一次
`star_has_stored_components` 判定，再按整星收集成分。

实测（全表审计 518 s）：`full_success 353,382 → **357,033**`、
`identity_only 12,878 → **9,227**`（−3,651，正好是 R3 解析组的 probe 数）、
`hard_failures=0`、存储恒等正项 94,271/0 不匹配、Γ Frobenius 1,895/1,895、
w 行 5,756 computed / 0 错误、`production_checks` 五项全 0、`accounting_violations=0`；
`--require-complete` 仍 exit 0，`--require-full-decomposition` exit 2
（`incomplete=9227`，R5 目标）。重跑清点：`records=1569 probes=9227 stars=13857
missing_stars=12932 constructed_stars=152 reachable_stars=773`（新状态
`constructed_trivial_co_group`）；在 `target/r4_gaps.tsv` 上重跑 R3 分类器只剩
**684 个 `parameterized_source`**（0 解析 / 0 无源 / 0 未分类，矩阵块 684/684 完整、
81,576 元）——R3 的预测与批次 1 的实际闭合面完全一致。

回归与更新：新增 `tests/subduction_constructed_stars.rs`（4 项：13345 全 31 个 probe
完整且恒等重数对上 pinned 频率、两臂星诱导的 `block_dimension = star_size ×
little_dimension`、13346 的 10 个参数化星仍 `MissingChildStarData`、“有 pinned 行的
星绝不再构造”）；lib 新增 `a_constructed_star_induces_over_the_child_star`（子群 #2
手算 χ(E)=2、χ(T_(1,0,0))=0、χ(T_(0,1,0))=−1、χ(−I)=0）；`census_subduction_gaps`
的可达性模型补上新状态并加两项测试；`audit_irrep_subduction` 的微型基线由 13345
（已清零）移到 13346；`subduction_identity_regressions` 的 15 个缺数据 probe
→ 10 个、比较数 2,060 → 2,065、非 Γ 1,522 → 1,527。验证：lib 392+1、
integration 156+4、doctest 27、audit example 17、census example 2，严格
all-target clippy 通过（保留既有 workspace manifest 警告）。

未做（批次 2 入口）：684 个参数化来源候选的参数代入、小群字符/矩阵求值、适用域与
目标完整性验证；参数化来源可复用时冻结最小数据，运行时保持纯 Rust。`little_k`
（w 源数组）与 PIR `k_arms` 是不同数组，坐标约定须分别验证。

### 分导 R4 批次 2a（2026-09-22）：一维投影特征标 catalogue

**已交付**：R3 判为 `parameterized_source` 且小余群**非平凡但一维可解**的那批不再需要
归档字符，由引擎用精确 cocycle 现场求 catalogue 回答。文件：新增
`src/irrep/subduction_catalogue.rs`（小余群 + 因子系统 + 一维投影特征标求解器），
`subduction_star.rs` 增加 `ConstructedLittleRep::Projective { q, constants }` 与
`StarError::LittleCoGroupNotClosed`，`subduction_star_decompose.rs` 增加
`constructed_projective_components` 与公开谓词 `constructed_targets_available`
（离线 census 用它，避免模型与引擎漂移）。

判据与约定（都可复算）：

* `omega_ij = exp(2 pi i q.L_ij)`，`L` 取**未约化**乘积缺陷；解
  `psi_i + psi_j - psi_k == phi_ij (mod 1)`，**只有解数恰为 `|P_q|`**（`Hom(P_q,U(1))`
  陪集大小，即所有不可约投影表示都是一维）才使用 catalogue；非上边界、非交换、
  `|P_q| > 4` 一律返回空、保持 `MissingChildStarData`（fail closed，绝不猜）；
* 恒等旋转的代表元必须是**零平移**的恒等操作，否则会把 centring 平移的 Bloch 相位吃掉；
* **因子系统、常量与取值必须共用同一个约化后的 q** —— 这是本轮修掉的 bug：第一版把
  常量建在原始折叠点、却用约化点求值，30 个 probe 得到复数重数 `1±i`（ordinal 14090，
  SG 226 W5 → #98）。原因是重建出的小群操作**不是**其代表元的格平移（平移可带 1/4），
  两半相位混用会差一个非整数；引擎当时 fail-closed（报错而非给错值），修好后 14090
  变成 25/25 完整、`VERDICT clean`。

实测（全表审计 560 s）：`full_success 357,033 → **366,039**`（99.94%）、
`identity_only 9,227 → **221**`、`error=0`、`hard_failures=0`、恒等正项 94,271/0 不匹配、
Γ Frobenius 1,895/1,895、w `5756/5756`、`production_checks` 全 0；
`--require-complete` exit 0、`--require-full-decomposition` exit 2（`incomplete=221`）。
重跑清点：`records=83 probes=221 stars=331 missing_stars=326 constructed_stars=2
reachable_stars=3`（新状态 `constructed_target`）；在新缺口上重跑 R3 分类器只剩
**58 个 `parameterized_source`**（29 个子群，星阶 4 的 52 组 + 星阶 6 的 6 组），
与侦察预测的 2b 集合一致。

证据与回归：`the_catalogue_reproduces_pinned_little_group_characters` 在**离散** pinned
k 点上对照引擎字符行，**1,176 条记录 / 6,318 个操作全部命中**（另 1,812 条属更高维批次
跳过，2.8 s）；`a_two_fold_co_group_has_two_characters` 手算 C2，含 ψ=1/6 的"规范可以比
cocycle 更细"情形；`tests/subduction_constructed_stars.rs` 的 13346 全部回答 / 3988 仍
缺数据；审计微型基线由 13345/13346 移到 3988；恒等回归 2,075 个 probe 全部走完整入口
（缺数据集合为空）；settings 一组 120 个 probe 全部完整。验证：lib 395、integration 161、
doctest 27、audit example 17、census example 3，严格 all-target clippy 通过。

未做（批次 2b）：58 组需要**二维**投影不可约表示（52 组 `|P_q|=4` 单 ω-正则类、
6 组 `|P_q|=6` 的 D3），需 twisted group algebra 的二维不可约表示或等价的诱导构造，
单独建证据集；`little_k`（w 源数组）与 PIR `k_arms` 的坐标约定仍分别验证。

### 分导 R4 批次 2b（2026-09-22）：二维投影表，普通离散标量覆盖闭合

**已交付**：最后 58 组（52 组非退化 C2×C2 + 6 组 D3，共 221 个 probe / 326 个缺失星）
由 `catalogue::projective_targets` 现场给出投影字符表；全表
`full_success=366260/366260`、`identity_only=0`、`error=0`、两个门禁 exit 0、
`VERDICT complete`（约 511 s）——即 R5 的验收清单（恒等正项 94,271/0 不匹配、
Γ Frobenius 1,895/1,895、w 行 5,756/0 错误）全部满足。

结构先离线钉死（脚本可复算）：

* **52 组：非退化 C2×C2** —— 元素阶 (1,2,2,2)、交换、交换子配对
  `beta_ij = phi_ij - phi_ji` 的根只有单位元 ⇒ twisted algebra ≅ M₂(ℂ) ⇒
  **唯一二维不可约表示，字符 (2,0,0,0)**。证明（复核 B 修正：**不能**用
  `omega(g,g)=±1`——`g²=e` 只对旋转部分成立，cocycle 是代表元乘积的格平移相位，
  实测出现 1/6、1/4、1/3、2/3、3/4、5/6，child #43 上 `omega(g,g)=i`）：
  `u_g² = omega(g,g)·1` 且 `omega(g,g) ≠ 0` ⇒ 特征值 `±sqrt(omega(g,g))` 相异；
  `u_g` 不能是标量（标量 ⇒ `omega(g,h)=omega(h,g)` ∀h ⇒ g 与全群正交，与配对
  非退化矛盾）⇒ 两个一维特征空间 ⇒ 迹 0。
* **6 组：D3 且 cocycle 为上边界** —— 元素阶 (1,3,3,2,2,2)、非交换、配对恒 0、
  ψ 解恰 2 个（`|Hom(D3,U(1))|`）⇒ 目标 = ψ 规范 × 普通不可约表示 `{1,1,2}`；
  用哪个 ψ 解不影响**集合**（两解相差 sign 特征标，sign ⊗ 普通不可约只是置换）。

实现与门禁：新增 `ProjectiveTarget`、`projective_targets`（`MAX_ORDER` 由 4 提到 6，
给 D3 提供 ψ 规范；`MAX_GRID`/`MAX_WORK` 仍在，超限返回空）、
`ConstructedLittleRep::ProjectiveTable { q, constants: Vec<(Mat3I, Complex64)> }` 与
`table_character_value`（`chi = constant(R)·exp(2πi q·T)`，与一维表共用"同一个约化点"
的规范纪律）。两族各有结构门禁（交换性/元素阶/配对根/ψ 解数）与正交性门禁
（每个字符 `(1/|P_q|)Σ|χ|² = 1`、`Σ dim² = |P_q|`）；范围外（如立方 Γ 点，阶 48）
返回空表、入口保持 `MissingChildStarData`。

证据：`the_projective_tables_cover_only_the_two_gated_families`（#43 得唯一二维目标且
整行字符钉为 `(2,0,0,0)`、#160 得 `{1,1,2}` 且三行整表钉为
`(1,1,1,1,1,1)`/`(1,1,1,-1,-1,-1)`/`(2,-1,-1,0,0,0)`、#221 Γ 为空）；扩展后的 pinned 对照
**1,328 条记录 / 7,578 个操作全部命中，其中 94 条走二维投影表**（1,660 条范围外跳过），
四个数在 R5 收口后由 `assert_eq!` 钉值；端到端 ordinal 3988 = 12/12、12041 = 19/19 均
`VERDICT clean`；审计 example 的批次见证改为 13345/13346/3988 全部 exit 0。

边界：缺口清零后 `census_subduction_gaps` 的输入为空；工具现在用精确 token 识别
marker、摘要给出 `audit_rows/probe_rows/identity_only_rows/unanswered_probe_rows/closed`，
并以 `--require-empty` 作为门禁（R5 审计上 `probe_rows=366260 identity_only_rows=0
closed=true` exit 0）。真实数据里已不存在"仍缺数据"的端到端负例，fail-closed 由
`the_one_dimensional_solver_returns_nothing_instead_of_a_subset` 与
`an_out_of_scope_co_group_still_reports_missing_child_star_data`（真实嵌入 + 手工越界星，
见复核 B 那节）保证。验证：lib 396、integration 162、doctest 27、audit example 17、
census example 3，严格 all-target clippy 通过（本轮当时值；处理后见文件开头的当前基线）。

### 分导 R5 收口与两个对抗性复核（2026-09-23）

R5 的正式报告、独立性表、100% 覆盖结论见 `docs/subduction-audit.md` 的
「R5：普通离散标量覆盖闭合」一节；批次证据见 `docs/subduction-r4-batches.md`。
本节只记这一轮复核的处理与仍不可验证的边界。

两个独立 reviewer（A：覆盖声明与门禁真实性；B：实现与回归质量）都只读、都不提交，
结论均为**可接受、无阻断项**。B 用不依赖本 crate 的路径独立复现了头条数字：
自建 cocycle 与扭群代数中心幂等元分解（58 组 → `(4,(1,2,2,2),(2,)): 52` +
`(6,(1,2,2,2,3,3),(1,1,2)): 6`）、直接读 `iso.zip` 重算 15,239 记录 / 94,271 条 /
4,777 标量 irrep / 366,260 分母、独立重跑三门口禁（535 s，exit 0，数字逐项一致）。

已按发现修改（全部在主线程复现后处理）：

1. **P1（B）：C2×C2"唯一二维"的证明前提为假**。原文用 `g²=e ⇒ omega(g,g)=±1`，
   但 `g²=e` 只约束旋转部分，cocycle 是代表元乘积的格平移相位；实测 58 组里
   `omega(g,g)` 取 1/6、1/4、1/3、2/3、3/4、5/6，child #43 `q=(0,1,1/2)` 上为 `i`。
   结论不变：`u_g² = omega(g,g)·1`、`omega(g,g) ≠ 0` ⇒ 特征值 `±sqrt(omega(g,g))`
   相异；`u_g` 非标量由配对非退化保证 ⇒ 迹 0。代码注释、批次卡、本文件与
   `1d1b95e` 的提交信息都以新论证为准。
2. **P2（B）：构造目标的独立证据只有一条，且原先只有下限断言**。构造目标无 CIR
   来源 ⇒ "来源身份/标签一致"两项对它恒真；子群 Γ 星永远命中 stored 行 ⇒ 恒等频率
   比较永不覆盖构造星。`the_catalogue_reproduces_pinned_little_group_characters` 的
   1,328 / 7,578 / 94 / 1,660 改为 `assert_eq!`，R5 报告新增"构造目标的外部对照"小节。
3. **P2（B）：端到端 fail-closed 负例在三个批次里被替换殆尽**。补
   `an_out_of_scope_co_group_still_reports_missing_child_star_data`（真实嵌入
   225 `X1+` P3 → #221，把手工折叠星放到 16 阶点 (0,0,1/2)，`build_block` 必须报
   `MissingChildStarData`）与一维 solver 三条负方向（非上边界 / `MAX_ORDER` /
   `MAX_GRID` 均返回空表而不是子集）。
4. **P2（A+B）：census 空输入无法区分"闭合"与"漂移"**。marker 改为精确 token，
   摘要打印真实计数（删掉恒为 0 的 `replay_errors`/`dimension_errors` 常量），
   新增 `--require-empty`（至少一条 probe 行、全部被引擎回答、无 identity-only 行），
   6 条 replay 拒绝路径各一条负例 + 1 条 marker 漂移负例；残留限制（被改名的 marker
   若其余字段合法则无法识别）写进工具文档。
5. **P2（A）：五项生产检查的独立性**。R5 报告逐项标注"同义反复/语料上不可达"，
   并把接线测试改名为 `every_counted_production_violation_is_a_hard_failure`，
   注释写明它只测 `Counts::hard_failures`/`exit_code`、不驱动生产自增点。
6. **P3（B）**：`ConstructedStar::dimension()` 不再硬编码 1（二维族现在报 2，带回归）；
   删除 `subduction_catalogue.rs` 的重复 doc 行与 `4 != order` 死代码；删除 7 处过期的
   `#[allow(dead_code)]`（`LineArmSource`、`ArmCharacterSource`、`line_folded_stars`、
   `FoldedPoint/FoldedStar::from_parts`、`MissingFrozenRotation` 实际都在调用链上，
   clippy `-D warnings` 仍零警告）；census 错误路径不再 dump 整个 `FullStarSubduction`。
7. **存储行契约（B）**：SG 38/40 有 4 条 pinned 行对小群之外的 `-I`/`m_y` 存字面 0
   ⇒ "row = 每个列出操作的特征标"不成立，已写入 `docs/subduction-conventions.md` §14。
   `stored_child_components_at` 对无法展开的记录保留大声报错（不 `continue`），
   理由同节注明。

主线程另补做了复核 A 的"无法验证"清单里的两项（记录在
`target/r5_review_a_unverified.md`）：重跑 `scripts/classify_subduction_gap_sources.py`
得到 899 = 215 解析 + 684 参数化、684 组/123 子群/81,576 矩阵元、批 1 的
215/41/4,212/3,651/119、批 2a 的 58 = 52+6、221、83、29、331 = 326+2+3，重跑产物与
冻结 `target/r4_groups.tsv` **SHA-256 相同**；重跑 `scripts/freeze_w_little_characters.py`
（官方 `iso`）得 `sources solved: 73 | failures: 0`，生成的 Rust 表与提交的
`src/irrep/w_little_characters_data.rs` **逐字节相同**。

仍不可验证（如实保留）：几何 oracle 只有 22 组 (SG, irrep) / 62 行抽样（15,239 行的
0.31%），扩大它要对 4,777 个普通 irrep 各起一次官方 `iso`，是独立工作量；B 也无法
验证历史增量数字（需逐提交重跑）与"114,770 条引擎零项"（absent 探针无归档 oracle）。

### 第三方复核（2026-09-23，公开仓库浏览 + 隔离复现）

第三个独立 reviewer 审阅 `0386cfa`..`ff2e4a4`（R5 收口提交之后），给 5 条发现 + 3 条
提醒，未质疑 R5 的 366,260/366,260 与恒等正项 94,271/0 不匹配。逐条已复现并处理
（细节与证据表见 `docs/subduction-audit.md` 的「第三方复核」小节）：

1. **P1：旧 settings 生成器与六字段全表不兼容**（`generate_subduction_settings.py`
   仍是 69+6 条五字段；`--write` 会覆盖 15,239 条正式模块）。复现时发现
   `scripts/test_subduction_settings.py` **当时就是红的**（2 个 setUpClass error）。
   处理：`parse_committed` 支持六字段；`--write` 改为拒绝执行并指向
   `scripts/task9/build_table.py`；`--check` 改为校验它自己的 75 条遗留记录 + 模块
   覆盖全部 15,239 个 ordinal（在线实跑通过）；数据模块头与生成器头同步改指 task9；
   该测试重写为 10 passed。
2. **P1：嵌入验证缺 `L_H ⊆ L_G`**。用公共 API 复现：SG 1 自嵌入 + `U = diag(2,1/2,1)`
   （`det U = 1`，唯一有限操作映到自身）此前被 `probe_embedding` 当 `Ok` 返回。
   处理：`validate_candidate` 先检查子群格每一行都在母群格里；新增负例
   `a_setting_whose_lattice_is_not_a_parent_sublattice_is_rejected` 与全表回归
   `every_frozen_setting_keeps_the_subgroup_lattice_inside_the_parent`（15,239 行
   逐一重算，分数行 ≥ 30 条；审计 embedding 仍 15,239/15,239，未误伤）。
3. **P2：结果对象丢 setting 分母**（`IrrepSubduction`/`FullStarSubduction` 只有分子；
   ordinal 26 的分母是 2）。处理：两个结果类型新增 `setting_denominator()`，
   回归 `a_fractional_setting_reaches_the_results_with_its_denominator` 在 ordinal 26
   上钉住 `setting()/setting_denominator()`。
4. **P2：`probe_subduction_settings.rs` 把失败写成 `trivial=0`**（与"真的 0"混淆，
   而 0 在这条流水线里表示约定落在共轭分支）。处理：三态 `<n>` / `?` / `error`
   （原因到 stderr），`--profile` 失败输出 `profile=error`，两条单测。
5. **P2：`scripts/task9/build_table.py` 先写后验、不去重、空输入 exit 0**。处理：
   重写为验证后写（重复 ordinal 报错、必须覆盖既有模块的 ordinal 集合或 `--expected`、
   未覆盖记录按 status 报告、`os.replace` 原子替换）、新增 `--check` 与显式
   `--partial`，`--shifts/--derived` 接受管线三种形状且可重复；新增
   `scripts/test_build_table.py`（5 条回归）。**诚实边界**：历史那张表的逐字节重生成
   需要未跟踪的 `target/task9/` 证据链（最终 shift 是多次增量修补的合并，2,703 条
   非零），仓库只声称内容可核（离线覆盖/身份/幺模/最简 + 引擎 15,239/15,239 +
   75 条遗留记录在线复推），见 `scripts/task9/README.md` 的 Provenance status。
6. **提醒（空 scope）**：`--parent 2 --ordinal 0` 之前打印 `VERDICT clean ...
   probe_full_success=0/0` 且 exit 0。处理：审计在范围内零记录时报 `empty scope`
   并非零退出，回归 `an_empty_scope_is_rejected_instead_of_reporting_clean`。
7. **提醒（可移植性）**：`scripts/task9/README.md` 的 `../../../scripts/...` 多退一级
   （从 `target/task9` 应是 `../../`）；12 个 task9 脚本硬编码 `/home/liuyichen/...`。
   处理：README 路径改正、脚本改为从 `__file__` 推导 `REPO`；并把只在
   `target/task9/` 存在、却被三个 tracked 脚本 import 的 `derive_shift.py` 入库；
   全部脚本可 import。
8. **提醒（文档混用历史与当前）**：审计文档「当前全局基线 exit 2 /
   identity_only=14713」改为显式历史 + 当前状态；`scripts/task9/README.md` 里三处
   w 门禁的"仍 exit 2 / 仍无法计算"也标注为历史（现在 `w_computed=5756/5756`、
   门禁 exit 0）。

### 第三方复核跟进（2026-09-23，针对 `c37d3b9`）

同一 reviewer 复核上一轮修复，认可 `L_H ⊆ L_G`、分母传递、probe 错误语义与空 scope
四处，但指出生成管线两处仍可绕过的门禁（都已在主线程复现、修复、并用 reviewer 提供的
`gate_regression_tests.py` 验证 4/4 通过）：

1. `build_table.py` 在 `--out` **不存在**时 `expected=None`，完整性检查被跳过，
   空输入会写出零条目表并 exit 0（我原来的测试只覆盖"已有非空基线"）。现在预期全集
   来自 `--expected`、已存在的 `--out`、或 tracked 的 `--baseline` 模块（默认
   `src/irrep/subduction_settings_data.rs`）；三者不一致报错，全部缺失时拒绝写入，
  只有显式 `--partial` 例外。reviewer 的最小复现命令现在 exit 1 且不创建输出；
   我自己的 `test_build_table.py` 加到 7 条覆盖这两个新分支。
2. `generate_subduction_settings.py --check` 的覆盖检查只比**条数 + 逐条身份**，
   `[0,1,1]` 对 3 条记录能顶替缺失的 ordinal 2（`compare()` 以 ordinal 为键会合并
   重复）。现在抽出共享实现 `check_ordinal_coverage`（ordinal 序列必须严格等于
   `range(len(records))`，并报缺失/重复/越界），**在线 `--check` 与离线测试调用同一
   函数**，杜绝"测试严格、生产宽松"的分叉。

reviewer 同时确认：历史表逐字节重生成属于**已披露、未解决**的独立问题（需要归档输入、
合并顺序与选择依据），与"当前冻结表可离线核验 + 引擎可嵌入"是两个层次的保证；这一
区分保留在 `scripts/task9/README.md` 的 Provenance status 与审计报告的诚实边界里。
本轮只改 Python 脚本与文档，Rust 侧未动，故不重跑全表审计（`c37d3b9` 的 517.1 s、
三门口禁 exit 0 仍然有效）。

### R6.0/R6.1：参数化 k 的完整分解（2026-09-23）

计划、能力 A/B 的分界与验收清单见 `docs/subduction-r6-plan.md`；契约在
`docs/subduction-conventions.md` §16。本轮交付：

* **R6.0 契约**：`OFFICIAL_LINE_PARAMETER = (1, 4)` + `official_line_parameter()`，
  新公开入口 `subduce_line_at_parameter(subgroup, embedding, table, parameter)` 与结果
  类型 `LineSubduction`（`parent_dimension`、blocks、`reconstruction()`、
  `trivial_content()`、setting 分子/分母、参数与波矢）。输入帧：`t · table.direction`
  用冻结表自己存的方向；不支持一律显式报错（`LineSourceMismatch`、
  `MissingChildStarData`、`MissingChildTrivialIrrep`、`TargetSourceMismatch`），
  **绝不以 0 代替失败**。
* **R6.1 端到端**：先在 SG 196 的 106 条 pinned 行上跑通（单元测试），再把审计的
  w 门禁整体换成"官方参数下的完整分解"——5,756/5,756 条 pinned 行完整分解且恒等重数
  等于 pinned 频率（604.8 s，三门口禁 exit 0，其余计数与 R5 完全一致）。
* **修掉一个 R5 遗留的结构错误**：旧的 `line_folded_stars` 把每个约化 `q` 当成一个
  子群星，而 `FoldedStar` 的语义是子群点群下的**轨道**；Γ-only 路径不做重构，所以
  这个错误一直不可见，第一次在一般参数上做完整分解时重构在恒等元给出 12/8 而不是 6
  才暴露。现在线源改用离散路径共享的 `fold_arms`（轨道划分 + 臂数一致性检查），
  两个源的折叠几何统一。
* **分支与失败语义的见证**：`10038`（SG 196 `W1` `4D1` → #1）在 `t = 1/4` 是
  `Z1`×2 + `GM1`×4、恒等重数 4 == pinned，在两侧 `t = 1/6`、`t = 1/3` 变成 6 个
  构造块、恒等重数 0（都等于独立于多重度求解器的几何计数）；`t = 1/4, 3/4, 5/4`
  在该源上逐目标相同（只钉这一例，一般位移规则留 R6.2）；`13543` 的 `DT5` 在
  `t = 1/7` 报 `MissingChildStarData{sg:136}`，同记录在 `t = 1/4` 正常——证明是参数
  问题而非记录问题。
* 验证：lib `409 passed / 4 ignored`、测试二进制 `570 passed`、doctest 27、审计 example
  19、缺口清点 7、settings 探针 2，严格 all-target clippy 零警告；全表审计
  557.0–604.8 s exit 0。

### R6.1 复核处理（2026-09-23，reviewer C/D）

第二轮 adversarial review 的两份报告（C：数学/结构；D：契约/声明/测试强度）逐条复核
后处理，结论与证据：

* **P1-1（当时的"真 bug"，其修法已被 R6.2 撤销，见本篇末尾的 monodromy 小节）gauge 不一致**：`t` 与 `t + Δ`（`Δ·direction` 是母群倒格矢）
  是**同一个母群 irrep**，但引擎把 `k` 的原始值直接喂给冻结的 Γ 点字符 `D`，等价参数
  会解出不同的子群 irrep：ordinal 11328（SG 210 `DT3`）在 `t = 1/4` 给 `Z1`、`t = 5/4`
  给 `Z2`，恒等重数都是 1（== pinned）、两侧重构都通过，**任何门禁都看不见**。
  受影响 40 行（SG 210 的 11328–11333、SG 227 的 14430/14432/14504/14506、SG 228 的
  14723/14726，`DT1`–`DT4`）。修法：新增 `canonical_wave_vector`（把 `k` 约化进
  `Lattice::new(exact_primitive_basis(parent)).reciprocal()`），每条臂取"规范中心 `k`
  在该臂自身旋转下的像"再折叠。**对 5,756 条 pinned `t = 1/4` 波矢零位移**，所以 R5
  已验收的约定原样保留；新增回归
  `a_reciprocal_vector_shift_of_the_parameter_changes_nothing`（40 行 × `t = 5/4, 9/4,
  13/4` 与 `t = 1/4` 逐项相同），并复现 11328 三个参数下逐位一致。
* **P1-2（已补）轨道化折叠缺常驻回归**：新增
  `a_generic_parameter_folds_into_multi_point_child_stars`——`10030 DT1` 在 `t = 1/7`
  给出 3 个块、每块 2 点 2 臂、`parent_dimension = 6`、恒等重数 0；`13543 SM1` 的星
  大小为 [4, 8]。reviewer D 复现过"把修复换回旧的按 q 分组，其余测试与整个审计全绿"，
  这两条就是那个漏洞的钉子。
* **P1-3（措辞）**："独立手算"是过度表述：计数只用另一条多重度读法，臂集合/帧/Γ 判定与
  引擎共用。测试与 §16 已改为"独立于多重度求解器的几何计数"，并明确一般参数上**只有
  内部一致性 + 这条几何计数**，外部 oracle 仅在 `t = 1/4`（pinned 频率 + live oracle）。
* **P2-1（已写进契约）能力 A 的参数域**：一般 `t` 下 54/5,756 行（`t = 1/7, 1/6, 1/3,
  2/7`）报 `MissingChildStarData`（子群 #123–#138 的 2 点星、#221–#224 的 6 点星），
  `t = 3/8` 报 30 行；小余群非平凡时的网格搜索有 `MAX_GRID = 200_000` 上限——实测
  `10030 DT1` 在 `t = 1/100000` 仍 `Ok`、`t ≥ 1/1000000` 起报错（边界正是 `2 × 10^5`，
  与 `|P_q| = 2` 下的 `MAX_GRID` 逐位吻合）；`t = 0` 及"`t·v` 稳定子更大"的参数返回
  **形式值**（`10030 DT1 t=0 → Ok(3)`、`13543 DT5 t=0 → Ok(0)`），不是错误也不是物理
  结论。全部写进 §16，属 R6.2 的分区输入。
* **P2-2（已改）帧的文档自相矛盾**：`docs/subduction-r6-plan.md` §4 与 CLAUDE 第九轮
  的"必须换算到 primitive"是原型阶段的错措辞（第十一轮已定位 12 臂的根因是约化格用错）。
  实测帧：`direction`、pinned `little_k`、冻结 little 群操作全程 conventional，引擎
  没有任何 primitive 换算。§4 已按实测重写，第九轮处加了更正块。
* **P2-3（已改）`docs/subduction-audit.md` 过期**：w 分支的机制改为
  `subduce_line_at_parameter(..., official_line_parameter())` 的完整分解、
  `LINE_PARAMETER` → `OFFICIAL_LINE_PARAMETER`、复现一节的"约 520 s"改为三个实测值
  并注明墙钟差属负载。
* **P2-4（已注明）两个不可达失败变体**：`MissingChildTrivialIrrep`（唯一恒等 Γ 行对
  230 个 SG 钉死）与 `TargetSourceMismatch`（两个读数同源）是**表损坏防御分支**，
  公网 API 在 pinned 数据上不可达，没有也无法写负例；文档不再与两条可达变体并列。
* **P2-5（已改）访问器 doc**：`LineSubduction::blocks()`（每块是一个**子群轨道**，不是
  每个 `q`）、`FullStarBlock::stored_k()`（constructed 块给的是约化后的折叠坐标）、
  `FullStarBlock::q()`（**未约化**，跨参数比较必须先约化或改用 `wave_vector()`）。
* **P3-1/3-2/3-3/3-4（已改）测试与死代码**：`assert_line_invariants` 的 doc 注明它重算
  的是构造时已强制的不变式（重构钉子，不是正确性证据）；`the_block_route_is_the_public_route`
  从 `f(a) == f(a)` 改成对 `subduce_line_at_parameter(...).trivial_content()` 与 pinned
  频率两条比较；6 处 `Rat::new(1, 4)` 字面量改用 `official_line_parameter()`；退役的
  `FullStarError::NonIntegralLineFrequency`（已无构造点）删除；"特殊值 + 非平凡小余群"
  明确记为**无单元见证**、只由 5,756 行审计覆盖。
* **P3-5（已记）计时**：同二进制 5,756 行实测完整分解 10.97 s 对 Γ-only 6.13 s +
  0.01 s ⇒ 升级净代价约 +4.8 s，不是 +88 s；审计墙钟 557.0 / 604.8 s 与 reviewer 在
  并发负载下的 697.6 s 不可当 A/B。

**R6.2 待做**：参数区间与例外集、`t` 的一般等价类（现在只有个案观测）、5,756 行
"任意 t 成立 / 仅特定 t 成立"的分档说明，以及覆盖说明里"已计算 / 有独立对照 /
仅内部一致 / 不支持"四种证据级别的逐条列举；另需处理 R6.1 记下的两处定义域边界
（大分母 fail-closed 上限、`t = 0` 一类形式值是否应改为显式错误）。

### R6.2 更正与第 1 步：translation-aware ledger（2026-09-23）

外部复核指出上一轮的两条过强假设，均已复现并处理，**结论按三阶段记账**：

1. **R6.1 的 `t ≡ t+1` 假设被撤销**：冻结方向 `v` 是母群倒格矢，而线小群含分数平移，
   `exp(2πi v·T)` 在这些群上非平凡，因此 `t` 与 `t+1` 是否同一 parent irrep 需要
   monodromy 语义（`(k+G, M_G(α)) ~ (k, α)`），不能默认同 label。`w_parameter_shift`
   门禁目前实际隐含 `M ≡ 1`，属过强，待改写（未改代码）。
2. **`efe8abb` 的 223/187 降级**：translation-aware ledger 显示 4 个"可算"见证
   （11329/12306/12307/12311）在 `3/4` 上仍满足共轭律、投影范数为整数 ⇒ 它们是
   **合法分支/gauge 差异**，不是错误。故 223/187 不再作为独立错误计数。
3. **唯一硬失败 = 58 处非整数重数**：`examples/line_transport_ledger.rs`（新 tracked
   example）在完整子群枚举（子群自身 data-Hall 操作映射进母群帧，保留精确平移）、
   精确元素共轭、`(1/|H|)Σ|χ|²` 投影范数、Bloch 协变三项上给出：
   * anchor `1/4`：11 个见证 **全部通过**（共轭律 0 违反 / 1296 对，范数整数如 14）；
   * `3/4`：4 个可算见证通过；7 个非整数见证**违反共轭律**（14429/14430/14503/14723
     各 8 处、14460/11360 各 72 处、14453 144 处，偏差到 4.0）
   ⇒ 送进投影的对象在这些参数上**不是子群 H 的表示** ⇒ **transport/assembly 缺陷**，
   与 seed 共轭选择、multiplier 选择都无关。修复验收：任意参数共轭律违反 0 +
   投影重数非负整数 + anchor 5,756/5,756 与复表伙伴 oracle 不变。
   常驻不变量：`the_anchor_restriction_satisfies_the_space_group_conjugacy_law`
   （只钉 anchor，未把任何过强等式写进测试；naive "lattice invariance" 与
   "seed multiplicativity" 都**不**成立/不作为律，见 example 文档）。
   复现：`line_transport_ledger --witnesses`、`line_transport_ledger 14453 SM1`。

### R6.2：参数族覆盖说明（2026-09-23）

交付：`docs/subduction-r6-coverage.md`（正式报告）、`docs/subduction-conventions.md`
§16 的"能力 B"小节、新 example `examples/line_family_coverage.rs`（`--gate` 可进 CI，
`--output` 出逐行 TSV）、审计新增 `w_parameter_shift` 硬门禁。全部数字由 example 重算：

* **命题 1（支持集 = 四分之一网格，E2）**：单臂的条件是三个子群格基矢条件的**交**，
  支持集是各臂点集的**并**；实测 5,756/5,756 行的支持集恒为 `{0, 1/4, 1/2, 3/4}`，
  且在 103,608 个网格外 (行, 参数) 组合里折到子群 Γ 的臂数**全为 0**。
  实现陷阱：把跨臂的并集写成"生成元取 lcm"会算成交集（曾在本轮自测中给出
  `{2: 2192, 4: 3564}` 的错误直方图，被 example 的测试当场抓住），
  example 现在逐臂枚举点集后合并。
* **命题 2（网格外恒为 0，E2）**：`content(t) > 0 ⇒ 有臂折到 Γ`，故 `t ∉ (1/4)Z`（非
  退化点）时 `content(t) = 0`；引擎在 1/25 抽样行上全部为 0（4 行 fail-closed）。
* **命题 3（共轭 oracle，E2；按冻结表实/复分两支）**：73/73 个 direction ∈ `G*_parent`，
  故 `k(-1/4) = -k(1/4)`。表**实**时 `D* = D` ⇒ `χ_{-k} = χ_k*`，oracle 是**同一源**的
  pinned；表**复**（SG 209/210 `DT3`/`DT4`，188 行）时共轭换源，oracle 是同一记录里
  **伙伴源**的 pinned。**实测：实表 187 行重数不同 + 58 行非整数（245 实例，真实缺口）；
  复表 0/0（引擎正确，4 行未列伙伴源无 oracle）**。
  **记账更正**：R6.2 首版写的"199/58"是拿复表自己的 pinned 比出来的假缺口，已改为
  实表 187/58 + 复表 0/0（example 常量拆成 `CONJUGATE_GAP_*` 与 `COMPLEX_CONJUGATE_GAP_*`，
  §16 与覆盖报告同步更正）。这条更正同时否掉了外部建议的"把 seed 表示整体共轭"修法：
  对实表它是恒等操作（缺口全在实表上），对复表它会把已经正确的 188 行改成另一个 irrep。
  非整数重数说明送进内积的对象已不是一致表示。本轮已把 **character 层门禁**做进
  example（公开 `reconstruction()`，逐操作比较 `χ(3/4)(h)` vs `χ(1/4)(h)*`，容差
  1e-9）：实表 **5,510 行可比较、223 行不共轭**（最大偏差 4.0），其中 187 行表现为
  恒等重数不同、**36 行重数相同但字符已错** ⇒ 字符层严格强于重数层，缺陷定位在
  **transport 层**（`k → -k` 分支的 Bloch 相位/陪集代表元记账），不是 seed 的实/复
  也不是 multiplicity 求解器。修复验收：字符层 223 → 0、fail-closed 58 → 0，
  anchor（1/4、5/4）与复表 oracle 保持全绿。用户裁决仍是
  **如实记录 + `t ≡ 1/4 + n` 为已验证域**。
* **命题 4（等价参数，E2 + 门禁）**：`(t - 1/4)·v ∈ G*_parent` 时（含 `t = 5/4, 9/4`）
  与 `t = 1/4` **逐块逐目标**相同；审计新增 `w_parameter_shift: checked=5756
  mismatched=0` 并计入 `hard_failures`，配常驻负例
  `a_line_parameter_shift_mismatch_fails_under_every_flag_combination`。
* **形式值**：`t = 0`（2,918 行 ≠ pinned）与 `t = 1/2`（2,822 行 ≠ pinned、58 行
  fail-closed）是**另一个母群 irrep / 退化点**，返回形式值，不作为物理结论。
* **性能边界（写进报告）**：`t = 1/4` 走存储路径全表 11–14 s；一般参数大分母 +
  非平凡小余群单次可到 p99 ≈ 40 s、最大 53.6 s，所以全表逐点扫描不可行，
  R6.2 用"精确支持集 + 抽样佐证"，不假装逐点算过。
* 本轮还补了 reviewer C 的点：审计的 w 边界（只比恒等重数）已写进 §16 与审计报告；
  `line_arms` 的精确去重约定、`wave_vector()` 已规范化、`FullStarBlock::q()` 未规范化
  都写进 doc；`1,599/241` 标注为历史记录（实现已删，不可复算）；
  `NonIntegralLineFrequency` 死变体删除。

### 2026-09-23 R6.2 monodromy 步：参数位移 = 标签的 monodromy 像（撤销 R6.1 的规范波矢）

用户裁定顺序：先把 58 条 hard failure 全量过一遍精确共轭律 → 写 monodromy 契约与
API 测试（不动引擎）→ 用 monodromy 映射重写 `w_parameter_shift` → 修 transport。
本轮按此顺序做完，结论**推翻了阶段 2 的定性**：

* **决定性事实（可复算）**：冻结 little 表是在 `k = Γ` 处解出的 `D`（无 Bloch
  因子），参数通过 `χ_α^t(R,T) = D_α(R)·exp(2πi t (v·T))` 进入；74/74 源里
  73 个方向 `(0,2,0)`/`(2,2,0)` 都是母群倒格矢。所以 `t → t + n` 乘上
  reciprocal-shift twist `Φ_{nv}(R) = exp(2πi n v·T_R)`，它在线小群上是**真一维
  特征标**，把标签送到 `M_{nv}(α)`：
  `(k + K, α) ~ (k, M_K(α))`、`decompose(α, t+n) == decompose(M_{nv}(α), t)`。
  引擎必须用**原始** `k(t) = t·v`；R6.1 的 `canonical_wave_vector`（把 `k` 约化进
  母群基本胞、保留标签）等于**换一条带来算**，已删除（含 `parent_reciprocal`
  死函数）。
* **新 API** `src/irrep/line_monodromy.rs`（`#[doc(hidden)] pub mod`）：
  `monodromy(parent, &shift)`、`complex_conjugation(parent)`、`LineMonodromy::
  {image, unique_image, orbit, undetermined, images}`、`LabelImage::{Unique,
  Ambiguous, Missing, UnsupportedShift}`、`line_parents/line_sources/line_table/line_direction/
  operation_translation/parse_fraction`。指纹按**精确操作**（旋转 + 分数平移的
  `(num,den)` 对）为键；相位模 1 精确计算并匹配冻结 Gaussian 整数特征标，不用浮点
  容差。当前物化器支持四分之一圈单位相位；无法由冻结格式表示的相位报告 `Missing`，
  不猜标签。73/73 源像唯一，
  `M_0` 对 73 个源均唯一。注意 `monodromy(parent,K)` 接受通用倒格扭曲；仅当 `K`
  平行于某源方向时才是该源的参数位移。沿线非恒等映射为 SG 203/210 的
  `DT1↔DT2`、`DT3↔DT4`，以及 SG 227/228 的 `DT1↔DT3`、`DT2↔DT4`；SG 209 沿线恒等。
* **测试** `tests/line_monodromy.rs`（11 条集成测试，全部常驻）：
  `the_monodromy_contract_identities_hold`（`M_0=id`、`M_-K=M_K^-1`、
  `M_{2K}=M_K²`、`C·M_K=M_-K·C`；73/136/136/136 次断言）、
  `the_pinned_frequencies_are_constant_on_monodromy_orbits`（**816** 条非平凡像，
  pinned 频率逐条相等 —— 这是"位移不是恒等"与 pinned 表相容的物理依据）、
  `every_frozen_label_has_a_reportable_image`、**transport**：
  `the_engine_transports_every_primitive_line_reciprocal_step`
  （**5,756/5,756** 行完整分解相等、`non-trivial_images=816`、
  `undetermined=0`）、以及撤销读法的见证
  `a_parameter_step_is_not_the_identity_on_a_nontrivial_monodromy`
  （**40 行**同标签读法给出不同分解，正是 R6.1 记为"40 行 gauge 滑移"的那批）。
  修复前该 transport 测试在**第 1 行**就失败（ordinal 11328 `DT3`：规范波矢给
  `Z1`，正确的 `DT4@1/4` 给 `Z2`）——这就是"红门禁"记录。
* **审计 `w_parameter_shift` 重写（后被本轮修订）**：比较 `decompose(α, 5/4)` 与
  `decompose(M_v(α), 1/4)`，未定像计数为 `skipped_undetermined_image`，同标签
  读法作 `same_label_witnesses` 见证计数（非空转证据）。实测
  `checked=5756 mismatched=0 skipped_undetermined_image=0 same_label_witnesses=40`；
  配常驻单测（mismatch → 每个门禁组合都 exit 1；当时 skipped → exit 0）。**这段是历史口径**：
  当前计数名为 `comparison_skipped`，无法比较的行按硬失败处理，并输出行级诊断；见本节 §3。
* **58/50/223 的最终定性**：撤销约化后，`line_transport_ledger --batch` 在
  `t = 1/4, 3/4, 5/4` 三个参数上 **hard failure 全为 0**（各 5,756 行），ledger
  自己的共轭律复算违反 **0**（此前 3/4 上 58/50），`line_family_coverage --gate`
  字符层 `χ(5/4) == χ(1/4, M_v(α))` **5,756/5,756**、共轭 content oracle 实表/复表
  **0 不一致 0 错误**（常量由 `187/58`、`223/5510` 改为 `0/0`、`0/5756`）。
  ⇒ 阶段 2 的"transport/assembly 缺陷"**是规范波矢的产物**：把冻结表配到它不描述的
  波矢上，得到的自然不是表示。
* **已验证域（用户裁定，写进 §16 与覆盖报告）**：`t ≡ 1/4 (mod 1)`（`t = 1/4 + n`）。
  域外（`3/4`、`1/2`、`0` …）引擎仍给出一致字符但**无 oracle**，报告只给实测值。
* **文档三阶段**：`docs/subduction-conventions.md` §16 的"规范波矢（R6.1 的 gauge
  修复）"条目改为"波矢不约化 + monodromy 契约"，验收表新增 4 行（全表 transport、
  字符层、monodromy 代数、pinned 不变性），"共轭参数记账"三阶段改写并把 58 定性撤销；
  `docs/subduction-r6-plan.md` §4、`docs/subduction-r6-coverage.md` 命题 3/4、§2 表、
  §3 分档（D 档改为已闭合）、§4 缺口、§5 同步。旧数字一律标注为历史阶段，
  **不再作为独立错误计数引用**。
* **本轮门禁**：三门口禁审计 exit 0、`VERDICT complete`、553.8 s
  （`identity 94271/94271`、probe 366260/366260、w `5756/5756`、`hard_failures=0`、
  `w_parameter_shift checked=5756 mismatched=0`）；`line_family_coverage` example 2 项与
  `--gate` 均通过；
  `line_monodromy` 11/11、模块内 Gaussian phase 单元测试 1/1、`w_line_frequency` 8/8（其 `a_conjugate_parameter_carries_the_
  reciprocal_gauge_factor` 按新读法**有意重写**：`χ(3/4) = conj(χ(1/4))·Φ_v` 逐代表元，
  并钉住两档实测的负因子数 4/8 与 0/8，对应"位移非恒等"与"该行位移等于自身"两种情形）。

---

## 第 23 轮（R9 stage 2b 收口：精确锚点同余判定把"族内无解"推到 8,106 / 8,294）

**目标**：第 22 轮独立审核测得，正确的**联合判据**可把认证行数从 5,649 提到 ≥8,106；本轮落地。

**交付**（`src/irrep/magnetic_embedding.rs`，+871/−24）：
同余 `M δ ≡ target (mod L_parent)`（`M = I − R_p`）的**精确且完备**判定，三层全部整数/有理精确：
① `Y` = 整核 `ker_Z(Mᵀ)` 的**饱和** Z-基（秩 0/1/2/3 分情形解析；平面分支用 Bézout 构造保证饱和）；
② `K = D·L_parent` 化成显式整数格（**隐式 `Z³` 作为生成元写进去**）→ 三角基 `B`；
③ 同余化为整数系统 `A z = b`（`A = Y Bᵀ`、`b = −D(Y·target)`），由有理特解 `z₀` + 饱和判据
`∀y ∈ Z³ ∩ span_Q(A): y·z₀ ∈ Z` 判定存在性。
用法：在两条既有筛（源格包含、旋转集）之后、shift 走查之前，对**每个 map 逐类（含反幺正类）**
检查「该类在**所有**同旋转母群操作下同余皆不可解 ⇒ 永久证伪」。**没有**把它放进 anchor 循环做内层
过滤（第 22b 轮实测那样会丢 1,800 条真条目）。计数器扩为
`absence_is_certified / excluded_by_source_lattice / excluded_by_rotation / excluded_by_anchor_congruence /
candidates_without_witness`；`parent_embedding_verdict` 与 `embed_in_parent_conventional` 签名不变。

**全语料实测（16,721 行）**：

| 量 | 第 22b 轮 | 第 23 轮 |
|---|---|---|
| `rows_without_embedding_certified` | 5,649 | **8,106**（97.7% of 8,294） |
| `rows_without_embedding_unsettled` | 2,645 | **188** |
| `candidates_without_witness_in_zero_rows` | 148,764 | **17,000** |
| `excluded_by_anchor_congruence` | 0（未实现） | **377,496** |
| `excluded_by_source_lattice` / `excluded_by_rotation` | 2,139,608 / 877,884 | **逐位相同** |
| entries / pairs / maps / 无实现解 / 有实现解 / 唯一实现解 / violations | 2,668,100 / 1,432,672 / 333,500 / 8,946 / 7,775 / 0 / 0 | **全不变** |
| 851 行子集 certified | 276 / 406 | **399 / 406**（unsettled 7） |

**三方独立核实（全部逐行）**：① 审核方 B 自建**两套**结构不同的完备判定器（伴随/HNF 原始路线 +
商路线 `ψ(t) ∈ ψ(L)`）+ 定义式 1/24 网格 oracle，13,000 随机系统 0 失败、5/5 变异被抓；对生产
**逐行**复算 16,721 行 / 4,013,040 个候选：源格筛、旋转筛、认证数**全部 0 不一致**；200 行
拒绝审计 48,000 候选 0 失败；2,500 组合成控制 0 不一致；**2,668,100/2,668,100** 个生产 `(map,shift)`
见证用自有算术复核 0 违规。② 审核方 A（deepseek）独立路线重判 **10,089,924** 个同余三元组
**0 分歧**，45,768 个 dump 用例带证书复算 0 分歧，40,000 随机系统 0 分歧，并确认 D2 判别例与
SG 178/UNI 112 非本原基见证在生产入口都给出正确结论。③ Lead 自跑 `cargo test --lib` 456/0、
clippy 干净、census 与基线**逐字段**比对（14 个"不许变"字段全同）、`--gate` exit 0。

**发现（如实记录，不改口径）**：
* **F1（HIGH，开放）**：`rows_without_embedding = 8,294` 是**有限 shift 走查**的性质，不是无嵌入行数。
  走查从单个特解出发、步长集 `{±1, ±1/2}`，**够不到四分之一分母的移位**；Lead 用生产公开 API
  直接复现两例族内见证（`verify_embedding` 通过而 verdict 返回 0）：
  SG 56 UNI 119 `map=diag(1,1,2)`、`shift=(−1/4,−1/4,−1/4)`；SG 89 UNI 111
  `map=[[1,0,1],[1,0,−1],[0,1,0]]`、`shift=(−1/4,−1/4,0)`。**认证 8,106 不受影响**
  （它们只依赖必要条件）；两方审核测得的受影响行数分别为 **178** 与 **13**，**量级未收敛、不作为钉值**。
  下一张卡 = **完整 shift 枚举**（用本轮判定器把锚点同余的整个解集 mod `L_P` 枚举出来），届时
  `rows_without_embedding` 与 `entries` 会一起修正。example 的 `PINNED_WITHOUT_EMBEDDING` 已加注释
  说明它测的是"走查留空"，不是"无嵌入"。
  （附带更正：审核方 A 报的 SG 214 UNI 22 反例经 Lead 实测 `in_family=false` —— 那个 map 不在候选族内，
  所以该行 `certified=true` **不是**假认证；它的 `map #56` 编号来自审核方自己的族枚举。）
* **F2（已修）**：`solve_linear_system` 原先用 `None` 同时表示"无解"和"算术溢出"，而判定器把两者
  都读成"不可解"——溢出会变成**假证伪**。现在改为 `Ok(None)` = 无解、`Err(Arithmetic)` = 算术极限，
  判定器对后者**不证伪**（保守）。全语料数字不变。
* **F3（措辞）**：第 23a 注释把"核基必须饱和"当成承重点；审核方实测联合路线对**核行缩放**不敏感，
  真正必须饱和的是 `saturated_row_basis` 生成的格基。

**测试**：`the_anchor_congruence_handles_the_hand_cases`（`M=0`、rank-1 镜面两法向量、C 心 D2 判别例、
C 心把 `(1/2,1/2,0)` 变可解、可逆 M、饱和的行/平面两分支、SG 178/UNI 112 实测见证）与
`the_anchor_congruence_agrees_with_a_brute_force_grid`（1,368 组；1/24 网格 + `canonical_translation`，
与判定器完全不同的代码路径；双向断言）。**三个单点变异**（丢隐式 `Z³`、用原始行代替其饱和、
平面法向量不做本原化）各自让两条测试同时 FAILED。

**口径（不许越界）**：`absence_is_certified == true` 只对**这个候选族**成立，不是"该记录不是子群"
的证明；188 个未决行 / 17,000 个残余候选**不是**可嵌入的证据。

**过程说明**：本轮的三个改动文件分别由实现方（`src/irrep/magnetic_embedding.rs`）、钉值方
（`examples/magnetic_embedding_census.rs`、`tests/magnetic_geometry.rs`）与 Lead（F2 加固 + 措辞）
完成，两条独立审核并行进行；审核方 A 的会话是**先于本轮存在**的未跟踪 WIP
`src/irrep/magnetic_embedding/joint_congruence.rs`（60,841 B，mtime 14:28，自带 5 条测试失败）
**不属于**本轮交付——它在本轮之前就存在，A 只从自己的文件里删掉了指向它的 `mod` 声明以便编译；
该文件保持原样未动，电池的 `dirty-files` 因此为 1（唯一脏项就是它）。

**干净树电池（第 23 轮交付）**：`target/logs/r23b/summary.txt`（`revision 7f3d49d dirty-files 2`；
2 = 当时未提交的账本 + **先于本轮存在**的未跟踪 WIP `joint_congruence.rs`，日志里两个源文件
sha256 与提交版本一致）**751 passed / 0 failed**、49 个测试壳、53 个池作业（`magnetic-census`
exit 0）、三 TSV 仍钉住（4 == 8，SHA 未变）、`VERDICT complete`、clippy/doctest/oracle/
`descriptors`/`descriptors-empty` 全 exit 0，**335 s**。

**电池抓到的最后一条缺陷（记录在案）**：第一次电池（`target/logs/r23/summary.txt`，
`revision 6cb56ee`）里 **doctest EXIT=101** —— A 在 `integer_system_is_solvable` 文档里的缩进公式
（`z_0 in Z^3 + W iff y . z_0 in Z ...`）被 rustdoc 当成 Rust 代码块去编译。已改成显式 text 代码块
（`7f3d49d`），doctest 恢复 28/0。这正是"每一轮都以干净树电池收口"的价值：模块测试与 clippy
当时全绿，只有 doctest 腿能发现它。

## 第 24 轮（2026-10-10，F1：完整 shift 解集，族内未决归零）

**交付**：基线 `a45ec36` 上未提交的增量。保留 `{S·B}` map 族、全源格包含及记录行格语义，
删除 `shift_coset`/`canonical_shift` 有限走查；新增 `magnetic_embedding/complete_shift.rs` 与公开
`embedding_shift_components`/`ShiftComponents`。对每个 map 联立所有类（含反幺正）的
`(I−R_p)δ ≡ τ_p−Aτ (mod L_P)`。复用 `parent_lattice_basis`，令 `D L_P = C Z³`，
换元 `δ=C y/D` 得整数同余，再用整数 Euclid 行消元与幺模行/列对角化。
返回每个离散分支一个代表元及共同实核的基；解集为这些代表元加核空间、再模母群格。
连续自由方向不采样，分支内代表元依赖消元顺序，不声称是全局唯一规范原点。

**新计数（16,721 行）**：

| 量 | 第 23 轮 | 第 24 轮 |
|---|---:|---:|
| 无嵌入返回行 | 8,294（走查留空） | 8,116（全部族内认证） |
| 认证 / 未决行 | 8,106 / 188 | 8,116 / 0 |
| 空行残余候选 | 17,000 | 0 |
| entries | 2,668,100（采样点） | 2,490,592（kind,map,分支） |
| 去 kind 的 record,map,代表元 对 | 1,432,672 | 1,364,728 |
| record,map 数 | 333,500 | 351,420 |
| 有实现记录格解 / 唯一实现 map | 7,775 / 0 | 7,970 / 0 |
| 联立同余排除 | 未实现 | 528 |

找回 **178** 行，旧两方的 178/13 量级分歧由本轮完整族内求解的行数替代。
源格/旋转/逐类锚点排除仍为 **2,139,608 / 877,884 / 377,496**；
包含违例、记录格标志分歧、公开 verifier 失败、errors 全 0。
`entries` 新旧不具同口径大小关系，不能把减少说成漏解或性能收益。

**回归与审核修复**：两个公开反例 SG 56 UNI 119、SG 89 UNI 111 分别返回 8/4 个离散分支
（各有两个 kind 的重复条目），声称的四分之一 shift 在返回解集中且 verifier 通过。
P1 的整个连续环面只返回一个分支，另暴露三维核。小系统用定义式网格、可逆系统
`|det|/modulus³` 计数及带心格对照；非轴向奇异核的测试只检查健全性/核维数，
没有把网格采样说成任意奇异核的完备性证明。
导师退回修复了公开入口与生产筛中的算术失败误作无解、未构造族成员静默消失、
i128::MIN 的 abs/div/mul 边界、锚点 RHS 相减溢出假排除及认证布尔注释写反。
新增溢出控制与真正源格/旋转拒绝控制；最后一条锚点溢出回归经实现方恢复旧 continue 的变异失败。

**最终独立验收**：`target/logs/r24-accepted/summary.txt`，**763 passed / 0 failed**，
49 个测试壳、53/53 池作业 exit 0、两个 `VERDICT complete`、doctest/clippy/Python/oracle/
descriptors 全 exit 0，**248 s**。三个普通分导 TSV 4==8 且 SHA 仍为
`c7b8606e…` / `07dedd42…` / `a14598c1…`。
`target/logs/r24-accepted/inputs.sha256` 的四个改动源码/测试与旧 WIP 在电池前后全相同；
不是干净提交树，电池启动时 dirty-files=4，账本随后单独更新。
早期 `r24-lead-final` 电池虽然 762/0，但运行期间两文件修复导致哈希检查 exit 1，
**不作为最终源码证据**；最终证据只采用上面的冻结输入电池。

**边界与未做**：族内认证不是任意 map 的不嵌入证明；组件上限 65,536 与精确算术限界均保持
未知而不证伪，语料没有触限。奇异 map 被拒绝但不计入四个排除桶；旧格归约原语极端 i128 输入
仍可能 panic，未拓展本轮范围。未跟踪 `joint_congruence.rs` 原样，SHA-256
`d61d4eb78a8630b8157fbe032905183745ca54fae6f2b336764515552dcd3c16`，未接入/忽略/移动。
未开展 R10，未提交或推送。
