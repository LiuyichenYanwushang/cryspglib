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
- 不实现：非共面、不可约表示、SU(2) 提升/中心相位、一般 setting 搜索、自旋子 sewing、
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
  不是角度；共面/非共面模式以后可能赋予它方向容差语义。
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
  记录幺正/反幺正。`SpinTolerances::direction` 同时约束平面外矩残差与 `O(2)` 作用矩阵的最大
  元素误差；`moment` 约束平面内磁矩匹配残差；`position` 约束几何残差。
- `validate_coplanar_spin_group(crystal, moments, operations, tolerances)` 接受任意闭合的共面自旋
  子群（检测得到的完整群、幺正子群、不含 `A0` 的混合子群或零平移点群），保持输入操作顺序，
  不裁剪也不自动扩张成更大群。`detect_coplanar_spin_group` 返回的则是完整群（含 `g A0` 伙伴）。
- 平面基由输入原子顺序与磁矩并列时的首个原子决定；`CoplanarAction` 矩阵写在该规范基下。
  原子重排后请在当前原子上重新检测目标群，不要把旧原子顺序下得到的 action 直接复用。
- 与共线一样，`detect_*`/`validate_*` 只返回有限群的几何证书，并不证明某个 Hamiltonian 的
  SU(2) 相位或赝自旋 sewing；Rustb 的 `Model::symmetrize_coplanar_spin_hamiltonian` 负责
  Hamiltonian 投影与协变后检。`SpinAtomMapping::moment_residual` 对共面情形记录的是平面内
  Cartesian 残差；平面外残差由 `CoplanarOrder::out_of_plane_residuals` 单独报告并按
  `direction` 容差约束。共面非共线点群层见下一节；完整共面 SSG 数据库编号与一般胞识别尚未实现。

## 共面非共线点群层（NSSPG/SSPG）

`spin_group::coplanar_point_group` 提供一个钉死的**共面非共线 spin-space point group** 表。
这一层只考虑自旋部分的有限点群，显式忽略空间平移、自旋平移与空间旋转。

- 记录数 **48**（47 个不同 NSSPG、48 个不同 SSPG；`NSSPG=2` 同时对应 `2/m` 与 `mm2`），
  取自 FindSpinGroup 公开数据库 release `id=2`（`source_sha256=fcb74e80…`）的
  `configuration=Coplanar` 过滤；代表导出清单 SHA-256 `bdeb31c2…`。每个不同 SSPG 符号取一条
  代表导出并逐条核对、钉住文件 SHA-256。
- **标签与编号**：国际标准标签是 `(NSSPG, SSPG)` 的 Hermann–Mauguin 符号；
  `CoplanarSpinPointGroupNumber` 给出稳定的 1..=48 规范表号（按 rotation order 递增、cyclic 先于
  dihedral 排序）。每条记录暴露 `nsspg`、`sspg`、`rotation_order`、`dihedral`、`nsspg_order`、
  `sspg_order`、`representative_identifier`，并提供规范 `O(2)` action 与 3×3 自旋矩阵方法。
  符号文本按 FindSpinGroup 数据库导出原样保留（例如 `(10)/m`、`(-10)2m`、`(10)22`）；
  非晶体学阶数的括号是数据库的显示约定。
- **群结构**：共面非共线 spin-only 群是 `{E, m_normal}`，故 `SSPG = NSSPG × {E, m_normal}`；
  规范幺正 action 群是 `C_n`（`C_nh` 族）或 `D_n`（`D_nh`/`C2v` 族）。`n=1` 的 cyclic 与
  dihedral 分别给出 `m/1` 与 `mm2/2`；除晶体学阶数 1、2、3、4、6 外，表还包含 5、7、8、9、
  10、12、14、15、16、18、20、21、24、28、30、32、36、42、48 等非晶体学阶数，其中大于 6 的
  符号按数据库写作 `(10)`、`(10)/m`、`(10)22` 等。
- **查询**：`coplanar_spin_point_groups()`、`coplanar_spin_point_group(number)`、
  `coplanar_spin_point_group_by_symbols(nsspg, sspg)`、`coplanar_spin_point_group_by_sspg(sspg)`；
  来源访问器为 `coplanar_spin_point_group_release_id/name/source_sha256/manifest_sha256`。
- **识别**：`identify_coplanar_spin_point_group(&group)` 只取 `CoplanarSpinGroup` 中幺正操作的
  `O(2)` action，按容差去重后统计行列式为正/负的元素数，得到 rotation order 与 cyclic/dihedral
  类型，再匹配钉死表。`identify_coplanar_spin_point_group_with_tolerance` 可显式指定容差，上限
  `MAX_COPLANAR_POINT_GROUP_TOLERANCE = 1e-2`；平移与空间旋转不参与签名。
- 示例：

```rust
let identification = identify_coplanar_spin_point_group(&group)?;
assert_eq!(identification.nsspg(), "32");
assert_eq!(identification.sspg(), "-62m");
```

- 边界：本层不返回完整共面 SSG 编号；一般胞共面 SSG 精确识别、完整共面 SSG 数据库（共面非共线
  24,788 条）与非共面点群尚未实现。当前表只覆盖 FindSpinGroup 共面过滤中出现的 48 个 SSPG
  符号；未知 rotation order（例如 11）会显式返回 `NoPinnedPointGroup`。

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
  共面非共线点群层已实现；完整共面 SSG 编号与非共面点群尚未实现。

## 数据来源与许可

数据库内容来自 FindSpinGroup（<https://findspingroup.com>、
<https://database.findspingroup.com>，Apache-2.0 代码与公开数据库），分类计数对应
Xiao et al., PRX 14, 031037 (2024) 的 1,421 共线 SSG。生成的 Rust 表只包含识别所需的商签名与
元数据；原始 JSON 导出不提交入库。引用时请同时引用数据库与分类论文。

共面非共线点群表（48 条）由 `scripts/generate_ssg_coplanar_point_group_data.py`
从同一 release 的 48 份 `configuration=Coplanar` 代表导出生成；清单与逐文件 SHA-256 钉在
`src/spin_group/database/ssg_coplanar_point_group_data.rs` 头部，原始导出同样不提交入库。

## 测试与验收

Rust 验收覆盖：数据表计数/唯一性/来源 SHA、伪签名负控制、全部 1,421 条签名自识别、
共线 FM/AFM/C4 altermagnet、bcc/fcc 中心化群、skew-cell 数值案例、全局自旋旋转与原点规范、
标准/非标准胞、shear/origin/超胞、bcc/fcc 常规胞与原胞、容差边界、完整群律与映射残差。
共面有限群与共面非共线点群层另有公开回归：48 条点群表计数/符号/序号/规范矩阵、逐条点群自识别、
从实际检测群识别 `32/-62m`、`1/m`、`2/2/m`、`2/mm2`，以及非法/退化磁矩与操作拒绝。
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
