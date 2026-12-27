# 无 SOC 自旋群：共线/共面有限群、SSG 数据库与一般胞识别

本模块的**分类层**独立于磁空间群（MSG）：不复用、也不写回 `SymmetryOp.time_reversal`、
旧磁操作搜索或 MSG 数据库编号。一般胞识别只借用普通 Type-I 空间群路径来标准化输入的
空间投影；最终编号来自钉死的共线 SSG 记录与通道签名，不是 MSG 编号。自旋通道是独立的
`CollinearAction`（`Preserve`/`Swap`），反幺正性是独立的 `OperationKind`；两者不可互换。
共线情形只需要一个有符号标量序参量，不需要有向磁轴。

当前版本实现**共线**与**共面**有限群；非共面接口保留但未实现。旧 `collinear_spin` 模块已从公共
API 删除，作为新模块的内部引擎保留；公开入口统一在 `cryspglib::spin_group` 下。

## 范围与非目标

- 三维周期输入胞、无 SOC、非零共线磁序、已经自旋块对角的两个通道。
- 空间操作正规化输入胞的整数平移格：`W ∈ GL(3,Z)`，商掉输入胞的 `Z³`；保留胞内分数平移。
  任意超胞中不一定能恢复原胞的全部点操作。
- 共线序参量写成 `m_i = σ_i n`。`Preserve`/`Swap` 是作用在 σ 上的净符号；连续绕轴旋转、
  含轴镜面与反幺正自旋伙伴构成规范核，不被采样为有限操作行。
- 完整群包含幺正半群 `G` 和反幺正陪集 `G·A0`，`A0=[C2_perp T||E]`。`Swap` 的幺正 π 旋转
  代表不共轭自旋块、不产生动量负号；`A0` 反幺正、`k → -k`，但不与 `Swap` 混同。
- 共面磁序使用同一套空间/原子映射，但有限作用为规范平面基下的 `O(2)` 矩阵；完整群同样包含
  幺正半群与反幺正伙伴 `A0=[C2_normal T||E]`。共面输入拒绝全零、退化为共线和非共面磁矩。
- 仅求有限商群幺正核的普通复不可约特征标与 Wigner 分类。不实现非共面、连续自旋表示、SU(2) 提升/中心相位、一般 setting 搜索、自旋子 sewing、
  Hamiltonian 投影（Rustb 负责消费该几何证书）。几何证书不是 Hamiltonian 证书；调用者必须自行排除 SOC、外磁场、轨道
  时间反演破缺等前提。
- 层群、全零磁矩、不可辨识磁轴、非共线输入明确拒绝，不静默选轴或补通道。

## 公共 API

```rust
use cryspglib::spin_group::{
    CollinearMoments, SpinTolerances, detect_collinear_spin_group,
};
use cryspglib::Crystal;

let crystal = Crystal::new(
    [[2., 0., 0.], [0., 3., 0.], [0., 0., 4.]],
    vec![[0., 0., 0.], [0.5, 0., 0.]],
    vec![26, 26],
)?.with_magnetic(vec![[0., 0., 2.], [0., 0., -2.]])?;

let moments = [2., -2.];
let tolerances = SpinTolerances::default();
let group = detect_collinear_spin_group(
    &crystal,
    CollinearMoments::Signed(&moments),
    tolerances,
)?;

assert_eq!(group.kind(), cryspglib::spin_group::SpinGroupKind::Collinear);
for operation in group.operations() {
    // operation.rotation / operation.translation / operation.action / operation.kind
    let _ = operation;
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

主要类型：

- `SpinTolerances { position, moment, direction }`：三个独立绝对容差，默认均 `1e-5`。
  当前共线引擎把 `direction` 用作垂直磁矩残差（Cartesian 范数，与 `moment` 同量纲），
  不是角度；共面模式的矩阵上限与磁矩容差不同，见下文。
- `SpinOperation<A> { rotation, translation, action, kind }`：`rotation`/`translation` 是输入胞
  分数坐标下的空间 Seitz 部分；`action` 是序参量符号；`kind` 是幺正/反幺正。
- `SpinGroup<A,O,M>`：只读的完整有限群。`len()`、`operations()`、`atom_mappings(g)`、
  `product(g,h)`、`inverse_index(g)`、`identity_index()`、`tolerances()`；`order()` 返回
  `&O` 序参量元数据（共线时为 `&CollinearOrder`），不是群的阶。
- `CollinearSpinGroup = SpinGroup<CollinearAction, CollinearOrder, f64>`；
  `CollinearOrder` 提供 `signed_moments()`、`axis()`、`collinearity_residuals()`。
- `SpinAtomMapping`：source atom → target、整数 cell shift、分数位置残差、磁矩残差。
- `SpinGroupProduct`：群乘积的 operation index、整数 cell shift、平移/作用残差。

`validate_collinear_spin_group(crystal, moments, target_operations, tolerances)` 接受显式的
**完整目标操作集**，逐项验证单位、重复、全部有序乘积、两侧逆、单位/逆、结合律、原子置换、
整数平移运输与 cocycle；不增删/不闭合/不降低容差。检测路径先用同一验证器验证幺正候选集，
再按已验证的幺正群构造反幺正半群 `gA0`；反幺正半群不是另跑一遍公开的完整集验证器，其半线性
乘法/平方/映射由构造与独立回归测试覆盖。

`CollinearMoments` 支持 `Signed(&[f64])` 和 `Vectors(&[[f64;3]])`。向量输入先检查共线残差，
保留实际范数与符号；不能把大小不匹配藏在横向分量里。零矩原子仍参与结构映射。

## 共面有限群

```rust
use cryspglib::Crystal;
use cryspglib::spin_group::{SpinTolerances, detect_coplanar_spin_group};

let crystal = Crystal::new(
    [[1., 0., 0.], [0.17, 1.37, 0.], [0.23, 0.31, 1.91]],
    vec![[0., 0., 0.], [1. / 3., 0., 0.], [2. / 3., 0., 0.]],
    vec![26, 26, 26],
)?;
let angles = [0.0, 2.0 * std::f64::consts::PI / 3.0, 4.0 * std::f64::consts::PI / 3.0];
let moments = angles.map(|angle| [angle.cos(), angle.sin(), 0.0]);
let group = detect_coplanar_spin_group(&crystal, &moments, SpinTolerances::default())?;
assert_eq!(group.kind(), cryspglib::spin_group::SpinGroupKind::Coplanar);
# Ok::<(), Box<dyn std::error::Error>>(())
```

- `detect_coplanar_spin_group(crystal, moments, tolerances)` 从笛卡尔磁矩确定唯一规范平面基
  `e1`（最大范数磁矩方向）、`e2`（第二个线性独立磁矩的垂直分量）和法向 `e1 × e2`；
  `CoplanarOrder::plane_basis()`、`plane_normal()`、`in_plane_moments()`、
  `out_of_plane_residuals()` 暴露该基与残差。
- 每个 `SpinOperation<CoplanarAction>` 的 `action` 是平面坐标下的净 `O(2)` 矩阵，`kind` 独立
  记录幺正/反幺正。`SpinTolerances::direction` 约束面外磁矩残差；`moment` 约束面内磁矩匹配残差；`position` 约束几何残差。
  `AᵀA − I`、作用匹配、乘积与投影的无量纲逐元素误差上限为 `min(direction, 1e-5)`，不能用宽松的磁矩容差接纳奇异矩阵。
- `validate_coplanar_spin_group(crystal, moments, operations, tolerances)` 接受任意闭合的共面自旋
  子群（检测得到的完整群、幺正子群、不含 `A0` 的混合子群或零平移点群），保持输入操作顺序，
  不裁剪也不自动扩张成更大群。`detect_coplanar_spin_group` 返回的则是完整群（含 `g A0` 伙伴）。
- 平面基由输入原子顺序与磁矩并列时的首个原子决定；`CoplanarAction` 矩阵写在该规范基下。
  原子重排后请在当前原子上重新检测目标群，不要把旧原子顺序下得到的 action 直接复用。
- 与共线一样，`detect_*`/`validate_*` 只返回有限群的几何证书，并不证明某个 Hamiltonian 的
  SU(2) 相位或赝自旋 sewing；Rustb 的 `Model::symmetrize_coplanar_spin_hamiltonian` 负责
  Hamiltonian 投影与协变后检。`SpinAtomMapping::moment_residual` 对共面情形记录的是平面内
  Cartesian 残差；平面外残差由 `CoplanarOrder::out_of_plane_residuals` 单独报告并按
  `direction` 容差约束。共面自旋空间群层见下一节；完整共面 SSG 数据库编号与一般胞识别尚未实现。

### 有理角给定的平面作用

已知角度可用 `ExactCoplanarAction::rotation(PiAngle::ratio::<1, 3>().phase())` 指定 60° 旋转；`reflection_about_axis(u)` 的参数是**不动轴**方向，作用为 `z ↦ u² conj(z)`。两种作用都在 `plane_basis` 定义的平面坐标中。`a.checked_compose(b)?` 先做 b，再做 a；`inverse()` 与 `checked_apply(direction)?` 保留精确相位。`exact_matrix()` 可用时是 `Surd` 矩阵；如七阶旋转超出根式域，仍能精确合成。只有 `.to_numeric()` 才转换为现有验证器接收的 `CoplanarAction`。

平面反射不是 `OperationKind::Antiunitary`。这也不是自旋子的半角提升：例如未经取模的 `2π` 与 `0` 有相同的平面旋转，但 `PiAngle::half_phase()` 的结果差一个负号。实验磁矩仍使用数值残差验证，不从近似矩阵回猜角度。

## 共面自旋空间群层（空间空间群 + 自旋点群）

`spin_group::coplanar_spin_space_group` 把已验证的 `CoplanarSpinGroup` 分解并重新验证为“空间
部分为空间群、自旋部分为有限点群”的共面自旋空间群（SSG）表示：

- **空间部分** `CoplanarSpatialSpaceGroup`：不同的空间操作 `{W|t}`（保留分数平移 `t`，并按
  输入晶格整数平移取有限商；与晶格整数平移共同生成空间群）。`spatial_space_group()` 暴露操作
  `CoplanarSpatialOperation { rotation, translation }`、乘法表、单位元索引和 `translations()`
  （`{I|t}` 纯平移集合）。
- **自旋部分** `CoplanarSpinPointGroup`：不同的有限自旋点群操作
  `CoplanarSpinPointOperation { action, kind }`，不含平移和空间旋转；`spin_point_group()` 暴露
  操作、乘法表与单位元索引。
- **配对/投影**：`spatial_projection()` 与 `spin_projection()` 把完整操作 `{A||{W|t}}T^theta`
  的索引映到空间/自旋索引；`pairing()` 给出每个空间操作上的全部完整操作提升；
  `spin_only_kernel()` 给出空间单位上的自旋仅核（非空群至少包含自旋单位 `(I, Unitary)`）。
- **验证**：`detect_coplanar_spin_space_group(crystal, moments, tolerances)`、
  `validate_coplanar_spin_space_group(crystal, moments, operations, tolerances)` 和
  `coplanar_spin_space_group(crystal, &group)` 构造该层；验证空间投影闭合、空间纯平移子群交换、
  自旋点群闭合，以及两个投影对完整群乘积是同态，失败返回 `CoplanarSpinSpaceGroupError`。

```rust
use cryspglib::spin_group::{SpinTolerances, detect_coplanar_spin_space_group};

let ssg = detect_coplanar_spin_space_group(&crystal, &moments, SpinTolerances::default())?;
let spatial = ssg.spatial_space_group();
let spin = ssg.spin_point_group();
assert!(!spatial.is_empty() && !spin.is_empty());
assert_eq!(ssg.spatial_projection().len(), ssg.len());
assert_eq!(ssg.spin_projection().len(), ssg.len());
# Ok::<(), Box<dyn std::error::Error>>(())
```

- 边界：这是表示/验证层，**不是**完整 24,788 条共面非共线 SSG 数据库，也不提供一般胞 SSG 的
  标准化匹配或 `G0.L0.ik.map_index.Pn` 编号；空间部分以输入晶格的整数平移取有限商表示，不做
  空间群标准编号识别。

## 群、子群与特征标

`group.identify()` 直接使用共线群验证时的输入晶胞，`group.spin_space_group()` 对共面群做同样的事。仍传 `&crystal, &group` 的入口要求三维周期性、晶格、原子种类和分数位置代表逐项相符。显式传给检测或验证器的磁矩决定群；不会再用 `Crystal` 上可选的磁矩替代。

`group.with_scope(|g| …)` 中调用 `g.with_characters(|h| …)` 求完整有限商群的幺正核特征标。共面 `ssg.with_scope` 还可分别用 `with_spatial_characters` 求忘掉自旋和分级的空间像，用 `with_spin_characters` 求保留分级的自旋像的幺正核。三者的 `h.source(x)` 分别返回 `Full`、`Spatial`、`Spin` 元素；不同表的行与列不能互用。`h.corepresentations()` 仅在有反幺正陪集时给出 Wigner 分类与幺正限制。数值候选与根式验证的区别见[数学契约](typed-symmetry.md)，子群限制与诱导见[迁移示例](typed-migration.md)。

## 有限群证书

对每个操作 `g` 和原子 `i`：

```text
W_g r_i + t_g = r_{π_g(i)} + ℓ_g(i) + δ_g(i)
m_{π_g(i)} = η_g · m_i + μ_g(i)
||A δ_g(i)|| <= position,  |μ_g(i)| <= moment
```

乘积表记录先作用 h 再作用 g 的代表 p、整数 q 与 Seitz 残差 ε：

```text
W_p = W_g W_h,  η_p = η_g η_h,  kind_p = kind_g XOR kind_h
t_g + W_g t_h = t_p + q(g,h) + ε(g,h)
π_p(i) = π_g(π_h(i))
ℓ_g(π_h(i)) + W_g ℓ_h(i) = ℓ_p(i) + q(g,h)
```

验证器另外检查 `q(g,h)+q(gh,k) = W_g q(h,k)+q(g,hk)`。`Preserve`/`Swap` 的 `Swap²=Preserve`
只说明有限商类回到单位，**不**断言自旋子 π 旋转平方为 `+I`；SU(2) 中心相位不在本证书内。

## 共线 SSG 数据库

`spin_group::database` 带一个钉死的 FindSpinGroup 共线子集：

- 记录数 **1,421**；release `id=2`，`source_sha256=fcb74e80…`，
  manifest SHA-256 `4216cdee…`，identifier-list SHA-256 `29fa9858…`。
- 每条记录存**商签名**：空间操作 `{W|t}` 加通道符号。连续自旋旋转、含轴镜面与反幺正自旋伙伴
  是规范核，不重复成行。
- 公开编号为 `G0.L0.k_index.map_index.L`（四索引加 family 字母）。`k_index` 与 `map_index`
  对应导出器的 `k_index` 与 `equivalent map index`；原始 `t_index` 不在公开编号中。
- 查询：`collinear_spin_space_groups()`、`collinear_spin_space_group(number)`、
  `collinear_spin_space_group_by_identifier("221.221.1.1.L")`；记录暴露
  `identifier`、`international_symbol`、`international_notation_latex`、`group_type`、
  `basis`、`spin_point_group`、`tspin`、`gs`、`gso`、`num_all_elements` 与签名操作。
- 生成器 `scripts/generate_ssg_collinear_data.py` 只读 `target/` 下的钉死导出；生成文件
  `src/spin_group/database/ssg_collinear_data.rs` 提交入库，数据来源与 SHA 写在其头部。

## 共线 SSG 识别（一般胞）

```rust
use cryspglib::Crystal;
use cryspglib::spin_group::{
    CollinearMoments, SpinTolerances, detect_collinear_spin_group,
    identify_collinear_spin_space_group,
};

let crystal = Crystal::new(
    [[2., 0., 0.], [0., 3., 0.], [0., 0., 4.]],
    vec![[0., 0., 0.], [0.5, 0., 0.]],
    vec![26, 26],
)?.with_magnetic(vec![[0., 0., 2.], [0., 0., -2.]])?;
let group = detect_collinear_spin_group(
    &crystal,
    CollinearMoments::Signed(&[2., -2.]),
    SpinTolerances::default(),
)?;
let identification = identify_collinear_spin_space_group(&crystal, &group)?;
assert_eq!(identification.identifier(), "47.47.2.1.L");
assert_eq!(identification.international_symbol(), "P_a1m1m1m∞m1");
# Ok::<(), Box<dyn std::error::Error>>(())
```

- **一般胞**：入口同时接收 `Crystal` 与检测到的 `CollinearSpinGroup`。它先把空间投影标准化，
  再把输入直接映射到每条数据库记录自己的 frame（`G0` 或 `L0`），因此不会把 type-II/L0 的
  自旋平移折叠掉。标准胞、shear/origin 变换、2×2×2 超胞、bcc/fcc 的常规胞与相应的
  Preserve-only 原胞描述均已覆盖；原胞描述若丢失了中心化平移的自旋部分，可能天然存在多个
  自旋平移扩展，此时请用常规胞区分。一般胞回退搜索（原点/有限 normalizer）有界，但在
  大记录或对称性接近简并的输入上可能需要数秒。空间投影标准化使用固定的
  `1e-5` symprec，与调用者传入的分数平移容差独立；后者只控制签名/帧比较。
- **无有向轴**：共线自旋空间在非相对论极限与实空间解耦；全局自旋旋转不改变编号。有限签名只用
  `(空间操作, 通道)`，`kind` 不进入签名（同一空间操作的幺正/反幺正伴带同一通道）。
- 比较容差：分数平移默认 `DEFAULT_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-8`，可用
  `identify_collinear_spin_space_group_with_tolerance` 显式覆盖，但上限是
  `MAX_COLLINEAR_IDENTIFICATION_TOLERANCE = 1e-2`；旋转与通道精确比较。显式容差只用于
  吸收浮点噪声，必须远小于最小不同分数平移间隔（当前 release 为 `1/3`），不得用来合并真实
  不同的操作。
- 标准胞精确匹配器、`identify_collinear_standard_cell*` 与原始签名入口
  `identify_collinear_signature*` 仅通过 Cargo feature `test-utils` 暴露，供测试与回归使用；
  默认公共 API 不包含它们。
- 错误：`EmptyGroup`、`InconsistentChannel`、`NonFiniteTranslation`、`InvalidTolerance`、
  `StandardizationFailed`、`NoExactMatch`（超出支持的一般胞搜索/不在钉死 release，或原胞描述无法区分自旋平移类型）、
  `Ambiguous`（多个记录同时匹配时；防御性分支，正常输入通常先得到明确拒绝）。
- 边界：一般 affine normalizer 只搜索有限的原点移位与 proper signed-permutation 子集；任意
  basis normalizer 或横向反平移超胞等未覆盖情形会显式返回 `NoExactMatch`，不会静默猜测。
  共面自旋空间群表示/验证层已实现；完整共面 SSG 编号与非共面点群尚未实现。

## 数据来源与许可

数据库内容来自 FindSpinGroup（<https://findspingroup.com>、
<https://database.findspingroup.com>，Apache-2.0 代码与公开数据库），分类计数对应
Xiao et al., PRX 14, 031037 (2024) 的 1,421 共线 SSG。生成的 Rust 表只包含识别所需的商签名与
元数据；原始 JSON 导出不提交入库。引用时请同时引用数据库与分类论文。

## 测试与验收

Rust 验收覆盖：数据表计数/唯一性/来源 SHA、伪签名负控制、全部 1,421 条签名自识别、
共线 FM/AFM/C4 altermagnet、bcc/fcc 中心化群、skew-cell 数值案例、全局自旋旋转与原点规范、
标准/非标准胞、shear/origin/超胞、bcc/fcc 常规胞与原胞、容差边界、完整群律与映射残差。
共面有限群与共面自旋空间群层另有公开回归：完整检测群/幺正子群/零平移点群的 SSG 分解，
空间投影闭合、纯平移子群交换、自旋点群闭合、投影同态与配对，以及非法/退化磁矩与操作拒绝。
每阶段另有独立子代理编写的 Rust 测试入库。

```bash
cargo test -p cryspglib --test spin_group_database
cargo test -p cryspglib --test spin_group_database_independent
cargo test -p cryspglib --test spin_group_collinear
cargo test -p cryspglib --test spin_group_coplanar
cargo test -p cryspglib --test spin_group_general_identification
cargo test -p cryspglib --test spin_group_general_identification_independent
cargo test -p cryspglib --features test-utils --test spin_group_identification
cargo test -p cryspglib --features test-utils --test spin_group_identification_independent
cargo test -p cryspglib --features test-utils --test spin_group_cutover_independent
cargo test -p cryspglib --features test-utils --test spin_group_final_acceptance
cargo clippy -p cryspglib --all-targets -- -D warnings
cargo clippy -p cryspglib --all-targets --features test-utils -- -D warnings
```
