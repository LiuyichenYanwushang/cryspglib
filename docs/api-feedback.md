# cryspglib 0.4：API 迁移与测试提速

## 按改动选命令

在包含 cryspglib 的 Cargo 工作区根目录运行。单个集成目标用 `--test`，
库内测试用 `--lib`；不要仅靠在 `cargo test` 后加函数名来减少构建。

| 改动范围 | 日常反馈命令 |
| --- | --- |
| 共面自旋群 | `cargo test -p cryspglib --no-default-features --test spin_group_coplanar` |
| 共线自旋群 | `cargo test -p cryspglib --no-default-features --test spin_group_collinear` |
| 普通、磁性晶格或共享群运算 | `cargo test -p cryspglib --no-default-features --all-targets` |
| 有理相位、根式与幺正特征标 | `cargo test -p cryspglib --no-default-features --test exact --test typed_characters` |
| Γ 矩阵、根式表与完整嵌入 | `cargo test -p cryspglib --release --test gamma_algebra --test typed_characters -- --include-ignored` |
| 两套标签、不可约表示查询 | `cargo test -p cryspglib --test irrep_labels` |
| 精确矩阵和分导算术 | `cargo test -p cryspglib --release --lib irrep::subduction::tests::` |

`--no-default-features` 只用于不需要表示层的目标；改共享算法后仍应做全量验收。
若日常只测一个目标，请优先用上表的目标命令，不要把全量测试换成永久忽略。

### 保留完整测试范围的开发构建

需要运行全部默认目标、但不需要验证发布版代码生成时，从父工作区显式加载配置：

```sh
cargo --config cryspglib/scripts/feedback.toml test -p cryspglib --profile feedback -j 4 --all-targets
cargo --config cryspglib/scripts/feedback.toml test -p cryspglib --profile feedback -j 4 --doc
```

`feedback` 继承 `release`，关闭 LTO，使用 16 个代码生成单元并启用增量编译。
它不改默认配置或测试的忽略规则，使用独立的构建缓存。只测一项时可以把 `--all-targets` 换成 `--test irrep_labels` 等。
该配置文件仅用于源码工作区；若从 cryspglib 子目录启动，把配置路径改为 `scripts/feedback.toml`。
它不能代替发布版验收。

### 完整验收

```sh
cargo test -p cryspglib --release --all-targets
cargo test -p cryspglib --release --all-targets --features test-utils
cargo test -p cryspglib --release --doc
cargo test -p cryspglib --release --doc --features test-utils
```

选择 `--no-default-features` 时请单独指定 `-p cryspglib`。Cargo 会合并同一构建中不同包的功能请求：
如果同时选择需要表示数据的 Rustb，编译器仍会编译表示层。

## 公开 API 迁移

[类型化接口迁移指南](typed-migration.md)包含表示身份、单值子群查询、特征标单元、坐标与作用域的完整示例。

| 变更 | 迁移方式 |
| --- | --- |
| `irrep` 成为默认启用的 Cargo 功能 | 默认调用者不必改清单。关闭默认功能的表示层消费者请显式开启 `features = ["irrep"]`。`debug-corep` 隐含 `irrep`。 |
| `irrep::query::kpoints_of`、`SpaceGroup::kpoints` | `Vec<KPointSummary>` 改为 `&'static [KPointSummary]`。直接遍历 `for p in points`。旧 `p.irreps` 是组内下标，改用 `p.records()` 取记录或 `p.ids()` 取全局编号。 |
| `irrep::query::data_hall_number(sg: SpaceGroupNumber) -> Option<HallNumber>` | 从原始数组直索引改用已校验的编号；无数据时返回 `None`，不回落到同群第一个 Hall。 |
| `SpaceGroup::symmetry_ops()`、Seitz 组合 | 结构操作在核心可用；`irrep::wigner` 原有导出不变。 |
| `hal_match_hall_symbol_db` | 旋转与平移列表长度不相等时返回 `false` 且不改原点；旧版可能越界或忽略多余平移。 |

```rust
use cryspglib::irrep::{LabelConvention, query::{KPointSummary, kpoints_of}};
let points: &'static [KPointSummary] = kpoints_of(221, LabelConvention::Cdml);
assert_eq!(points.len(), 4);
let labels: Vec<_> = points.iter().map(|p| p.labels.cdml).collect();
assert!(labels.contains(&"GM"));
// 旧代码需要取得所有权或改顺序时，显式复制。
let mut owned = points.to_vec();
owned.reverse();
```

缓存只针对 230 个空间群和两种标签约定。最多 460 个 `OnceLock` 槽，按需初始化、保留至进程退出。
无效 u8 返回空切片，数据集中不能表示为 u8 的编号不再截断到另一个群。保留同名异坐标、缺失的 BC 标签、
原群内记录顺序及原有 BTreeMap 分组。磁摘要按原序并行借用，只有确实要持有的 BC 字符串才复制。

### Rustb

```toml
cryspglib = { path = "../cryspglib", version = "0.4.0", optional = true, default-features = false, features = ["irrep"] }
```

旧 `character_table_operations()` 已改为 `data_hall_operations()`，返回经过严格校验的数据 Hall 设置下的整群。
旧版的校验和取表曾使用两种设置；
230 群中有 24 组首 Hall 与数据 Hall 不同。操作取表改正是可观察变更。
计算用 `structured_character_table_at(label)` 和 `row.entries()`，文本用 `character_table_at(label)`。
列按指定 k 点逐行合并 Seitz 操作，不保证与整群同序、同数量或同平移代表；
不要按位置配对，也不要将格式化文本中的舍入小数作为精确相位输入。
SG48 的路由夹具接受数据设置 229，拒绝首设置 228。它没有实现从原胞到该设置的自动变换。
外场降群、非法编号、非数据设置和歧义标签仍显式报错。

## 设计与审核取舍

- 在当时统计的 27 个公开顶层模块中，约 77 MiB 源码里的 68 MiB 属于表示层。经独立审核，优先以现有 Cargo 功能隔离
  而不拆分发布包或改写科学数据。当前清单中 53 个集成测试和 22 个示例要求表示层，其余保持自动发现。
- 只缓存静态数据，不缓存带任意浮点容差的晶体或磁结构。两份 API 审核推动了显式 `Clone`、验证后转换、
  数据 Hall 严格路由、完整 SG48 正反例以及区分表头与整群的说明。
- 晶格搜索对 26 种候选方向各计算一次轴长，按原 i/j/k 顺序组合。层轴不混入周期平面；三维组合特别多时
  仍复用原 6,960 个幺模矩阵的完整候选表。完整度量、原浮点次序及角度重试都保留。Hall 匹配只借用已解码
  的连续切片，保留相同旋转、不同平移的每个独立槽位；已用槽位不再重复参与比较。
- 精确算术经单独审核。九元素都能表示为 i32 时，余子式先扩位，绝对值 ≤ 2^63，行列式绝对值 ≤ 6×2^93；
  用 i128 求逆，奇异直接拒绝，±1 省去除法，其他整矩阵仍精确约分。分数和超出 i32 的输入走原算法。
  单整数加法保持先乘后加，利用 `gcd(a*d+c,d)=gcd(c,d)=1` 省略重复约分。乘 0、1 直接返回，
  乘 −1 仍保留原来的 `multiply` 溢出错误。
- 档案回归只复用按母群确定的上下文，不缓存计算结果。按原始索引并行，每行保留来源校验、两个参数点、
  两种归档输入和全部逐字比较。多处同时失败时，最先报告的错误可能不同。

## 实测：改动到反馈

以下为当时的构建对照，不是类型化 API 迁移后的重新计时。

合并后的 `9d1f4a4` 工作区（含原有未提交修改），rustc 1.100.0。两边均为 test opt-level=2、含调试信息、
4 个编译作业。独立副本用索引、数组解构和局部矩阵变量等价改写 `CoplanarAction::determinant`，再恢复原式。
前后均显式选择同一测试目标；核心版额外指定 `--no-default-features`。运行命令：

```sh
CARGO_PROFILE_TEST_OPT_LEVEL=2 cargo test --locked -j 4 -p cryspglib --no-default-features --test spin_group_coplanar
```

| 从 Cargo 启动到结果，秒 | 原版 | 核心模式 |
| --- | ---: | ---: |
| 冷构建（含依赖） | 87.08 | 16.74 |
| 无改动 | 0.15 | 0.09 |
| 3 次相同的增量改动 | 25.86 / 18.28 / 28.09 | 4.10 / 2.64 / 4.96 |
| 增量中位数 | 25.86 | 4.10 |

两边均运行相同 7 项共面集成测试（全部通过，libtest 均显示 0.00 s）。增量等待缩短 84.1%，
原因是该目标不再编译表示层；不表示所有测试均提速 84.1%。核心验收另跑了 `--all-targets`：
核心 297 项、核心加 `test-utils` 337 项通过，各有 1 项原有忽略；两配置各 16 项文档通过。

从 Cargo 启动到测试结束的时间包含编译、链接和进程启动。三轮 Cargo 构建阶段中位数为 24.90 → 3.98 秒，
其中最终链接中位数 0.24 → 0.14 秒；测试执行都低于计时显示精度。优先缩小编译范围比微调断言更有用。

### 反复修改表示查询

在第二轮源码的独立副本中，把 `kpoint_summaries` 的索引向量初始容量依次改为 2、4、8。
每轮切换构建先后顺序，两个独立缓存，均用 `feedback`、`-j 4`、`--test irrep_labels`，仅改变 `incremental`。
每次都重新编译 cryspglib 并通过相同的 13 项测试。容量调整只用于触发编译，不在交付代码中。

| 单个表示目标 | 关闭增量 | 开启增量 |
| --- | ---: | ---: |
| 空缓存，秒 | 51.75 | 60.47 |
| 三次修改，秒 | 49.00 / 46.67 / 48.52 | 17.45 / 13.08 / 11.40 |
| 修改后中位数，秒 | 48.52 | 13.08 |
| 其中末次链接中位数，秒 | 0.14 | 0.15 |
| 测试程序，秒 | 0.01 | 0.01 |
| 本次缓存，约 MiB | 229 | 1,159 |

反复修改的等待中位数缩短 73.0%，但首次构建更慢、占用更多磁盘。因此只在显式加载的 `feedback` 中开启。
一次性构建可在 `test` 前加 `--config profile.feedback.incremental=false`；这不是全套测试的时间。

旧版和新查询的 2,692 行坐标、两种标签和局部索引顺序逐字节相同。已预热的 23,000 次读取，
五轮中位 65.50 → 0.0365 ms。该微基准消费切片长度，排除首次分组，不能当作下游程序提速。

### 全目标等待：相同源码、相同覆盖

在最终 0.4.0 工作树、同一台机器上，使用相互独立的空构建目录，按 `release`、`feedback` 顺序各跑一次。
两者都指定 `--locked --offline -j 4 --all-targets`，依赖已在本地。“端到端墙钟”一行不含单独运行的 `--doc`。

| 从 Cargo 启动到全部目标结束 | release | feedback |
| --- | ---: | ---: |
| Cargo 报告的构建阶段 | 5 分 28 秒 | 1 分 38 秒 |
| 各测试程序自报时间之和 | 98.61 秒 | 142.66 秒 |
| 端到端墙钟 | 447.54 秒 | 254.42 秒 |
| 另跑文档测试 | 11.01 秒 | 7.12 秒 |

两边都运行了 94 个目标，1,241 项通过、7 项原有忽略、0 项失败；另有 33 项文档测试通过。
目标、测试名、状态与忽略原因逐项相同。目标数含仅编译的示例和本地诊断示例，干净检出可能不同。
总等待减少 193.12 秒（43.2%）；阶段之和不含全部启动、调度及清理开销。
`feedback` 节省的是编译时间，不是测试运行时间。已编译好、反复运行同一程序时，优先使用 `release`。
这是本机单次空缓存对照，不是不同机器上或每一次增量编译都能达到的比例。

### CPU 与兼容性

Intel Core i9-11900K，WSL2，8 个逻辑 CPU。系统 perf 启动器与内核不匹配，改用 VTune 用户态采样；
另做了无驱动硬件采样，环境不支持精确事件归因。计时不带分析器，同一核交替新旧顺序跑七轮，
以下数字为各轮总时间的中位数，基线为已拆分功能、未优化内核的核心库。

| 工作负载 | 优化前 | 优化后 |
| --- | ---: | ---: |
| 9,000 次晶格搜索，9 种晶格 | 287.24 ms | 46.74 ms |
| 44,000 次 Hall 匹配，11 种设置 | 378.88 ms | 105.28 ms |
| 1,500 次四原子 FCC `dataset()` | 250.87 ms | 139.46 ms |

8,400 个晶格场景、2,650 个 Hall 变体及 5 个无效 Hall 测试的有序输出和 shift 位模式一致，
另有 144 个阈值、退化与层轴重试场景逐字节一致。首次预筛使层状宽容差变慢；提前按层轴排除后消除了这项退化。
在故意把容差放大到 0.8 的三维样本上，9 轮中位仍有约 3%–4% 额外开销，不能泛称全输入提速。
非法的旋转/平移长度不匹配改为一律拒绝，且不会改写传入的原点偏移。

验证了实际二进制的指令：通用 x86-64、native、native 关闭 LLVM 循环及 SLP 向量化时，
晶格函数打包双精度运算指令静态计数依次为 20、126、0；9,000 次搜索中位时间为 56.09、50.91、50.57 ms。
没有证据表明强制使用 native 或手写 SIMD 能获得稳定收益，因此没有修改全局标志或引入平台专用代码。

Rustb 0.8.2 选择 `openblas-system,cryspglib` 时使用本地 0.4.0。单元定向 107 项通过，
共线和共面集成 14 项通过，另显式运行的 2 项普查覆盖 1,651 个磁空间群、10,390 个 k 点、52,793 个共表示。
SG48 测试是手工设置路由夹具：229 是数据设置，228 会被拒绝。这不表示默认检测能自动切换原点。

另外对最终 release 显式运行两个原有的按需测试，未改变其忽略属性：
`audit_all_1651_magnetic_summaries` 检查 1,651 个磁空间群、10,390 个 k 点和 52,793 个共表示，
失败和放大噪声均为 0；`exhaustive_compound_plural_corepresentation_census` 检查 4,820 条记录、
7,029 个分支（A/B/C：3,985/324/2,720），失败 0。

以上 52,793 是旧版记录。四方母群变到 C 心正交子群时，旧算法可翻转四重轴，把 C 型自旋子配给自身。按换基保留有向轴并核对伴侣正交性后，UNI 767、775、799、807 的 Z 和 T 各合并一对，正确总数为 52,785。检查应同时验证幺正限制的范数平方（A、B、C 分别为 1、4、2），不应只检查总行数。

## 实测：第二轮慢测试与精确算术

同一工作区配置和主机，每版预编译一次，仅计时单个测试。三轮切换线程数，固定各自 CPU 集合：
分别用 `taskset -c 4`、`taskset -c 2-5`、`taskset -c 0-7` 对应 1、4、8 线程。
测试名的过滤只在显式 `--lib` 后使用。libtest 线程数不等于 Rayon 线程数。

```sh
RAYON_NUM_THREADS=4 cargo test -p cryspglib --release --lib \
  irrep::subduction::star::decompose::parametric::audit::packed_and_static_archive_inputs_agree \
  -- --exact --test-threads=1
```

| 实现 | Rayon 线程 | 三轮墙钟时间 / 秒 | 中位秒 | 最大 RSS / MiB |
| --- | ---: | --- | ---: | ---: |
| 优化前串行 | 1 | 111.45 / 113.59 / 108.60 | 111.45 | 41.2 |
| 整数逆、约分与调度优化 | 1 | 77.40 / 76.65 / 74.56 | 76.65 | 44.3 |
| 整数逆、约分与调度优化 | 4 | 22.02 / 20.23 / 19.34 | 20.23 | 50.9 |
| 整数逆、约分与调度优化 | 8 | 14.98 / 16.97 / 15.81 | 15.81 | 62.2 |

同一完整测试保留 5,375 个来源、21,500 次实际分导、10,750 次完整结果比较。
两种输入共用一个求解器，不能当作两种独立算法。单线程时间缩短 31.2%；并行收益单列，
峰值内存有所上升。三次原版计时与三次最终候选分批测量，不能当作每个改动的孤立收益。

另在 8 份压缩边界夹具中，按源文件行号选首、末及 13%、31%、53%、69%、87% 处的完整
(parent SG, PIR, ordinal) 组，并加入 SG10 PIR171 ordinal149，合计 37 个母群、57 组、5,149 行。
对照母群纤维、子星、重数、维数等，重建 662,985 行操作、检查 218,476 次截面及混合平移。
旧新两程序逐字对比目标序列全部相同。它是分层抽样，不表示全部边界证明。

终审后采用全 i32 整数逆和单整数分数运算。相较首版仅对幺模矩阵优化，整矩阵非单位行列式也使用精确余子式。
只有分数或超出 i32 范围的项才走原通用算法；`Rat::checked_mul` 与 −1 相乘保留 `multiply` 错误类型。
新增穷举 19,683 个矩阵与旧通用逆比较：奇异 7,875，正负单位行列式各 3,480，其他可逆 4,848。
所有可逆矩阵都检查双侧单位积。测试另含极大项消去至 det=−2、超范围、规范化报错、奇异矩阵及分数输入。
外部极值探针的 25,505 行构造和运算结果（含精确错误载荷）三组逐字节相同。

| 同配置七轮中位时间 | 变更前 / ms | 最终候选 / ms |
| --- | ---: | ---: |
| 738,800 个 Hall 旋转求逆 | 221.264 | 33.871 |
| 230,000 个分数剪切求逆 | 73.126 | 63.824 |
| 230,000 个非幺模求逆 | 83.643 | 21.477 |
| 1,600,000 次整数与分数加乘 | 31.703 | 10.449 |
| 1,600,000 次两分数加乘 | 65.950 | 64.328 |

三组选用同一 `cargo build --release` 配置，先核对 profile、功能及 rustflags 相同，再用同一代码和 CPU 交错比较。
最后一行差距较小，不单凭它断言提速。最终多加了先约分防溢出和逆剪切直接值断言，它们不在所计时的单项测试中。

## 实测：第三轮精确乘加与代表点选择

正交物理线回归包含 20,480 次分导和 662,400 个完整矩阵验证。单线程计数版记录了约 15.69 亿次有理乘法，
其中 86.2% 至少有一个零因子。以下只对预编译好、不带探针的程序计时。
以第二轮已有整数逆、约分和测试调度优化的工作树为对照。两版都用 `feedback`，当时尚未开启增量编译，
每组三轮交错运行。仅在复现本表时关闭增量编译，日常使用无需覆盖默认值：

| 负载 | 第二轮 / s | 第三轮 / s |
| --- | ---: | ---: |
| 正交物理线 · 单核 | 37.26 | 20.77 |
| 磁性几何 · 4 线程 | 16.97 | 16.85 |
| 完整档案 · 4 线程 | 24.72 | 15.78 |

正交测试固定核 4；档案测试固定核 2–5、Rayon 4 线程；磁性几何固定核 2–5、libtest 4 线程。
磁性几何差异小于 1%，视为持平。这些数字不能与前一张表的 `release` 数字直接相除。
可用下列命令选择同样的测试；复现实验只计 Cargo 构建完成后的测试程序耗时：

```sh
cargo --config cryspglib/scripts/feedback.toml --config profile.feedback.incremental=false \
  test -p cryspglib --profile feedback \
  --test physical_line_subduction orthorhombic::certified_gamma_pairs_reconstruct_in_every_fixed_orthorhombic_context \
  -- --exact --test-threads=1 --nocapture
```

- 矩阵乘法只跳过已求值的规范零因子；累加器为零时直接接收经过检查的乘积。其他乘加次序不变。
  `i128::MIN` 负号、先加溢出及抵消后乘法溢出都保留原来的错误类型，22,003 行对照结果含错误逐字节相同。
- 倒格复用构造时保存的逆转置，仍检查第二次求逆；格点归属只对已算出的零向量直接返回真。
- 选取子星代表点从两次查询改为按点扫描一次。首个命中固定坐标系，后续点继续检查，保留组件身份和顺序。
  整个星都没命中才在首点构造，不跳过错误。
