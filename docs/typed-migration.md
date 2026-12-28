# cryspglib 0.4.0 · 按调用方式迁移

[设计图与验收路线](typed-symmetry.md) · [构建配置与耗时对照](api-feedback.md)

本页面向从旧接口迁移的 Rust 调用方。普通查询不要求 `with_scope`。只有持有元素跨多次乘法、投影或分导时，才需要将算法放入一个作用域。

## 从一个目录开始

号码先经 `TryFrom` 检查；已有 `DataHallSetting` 时也可用 `setting.catalog(Cdml)`。目录只是一对空间群号和标签约定，不会把外部晶胞自动变到数据 Hall。`points()` 和 `records()` 都借用静态数据。`point()` 选择唯一标签，`at()` 按未约分的原表键消歧；`CatalogError` 保留候选值。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::{CatalogError, LabelConvention::Bc, types::KVector}};
    let db = SpaceGroupNumber::try_from(1)?.catalog(Bc);
    assert!(matches!(db.point("Γ"), Err(CatalogError::AmbiguousPoint { .. })));
    let z = db.at(KVector::new([0, 0, 1], 2))?;
    assert_eq!(z.irrep("Γ1")?.ml, "Z1");
    assert_eq!(z.coordinate()?.components(), [0., 0., 0.5]);
    assert_eq!(z.character_table()?.rows().len(), z.records().len());
    Ok(())
}
```

BC 目录只展示有真实 BC 对应的行。`point.character_table()` 按这些行建列；需要这个点的全部来源，包括双值行时，改用 CDML 或自由函数 `query::character_table`。

## 一次查询拿到记录，不在两张数组之间传整数

`kpoints_of` 和 `SpaceGroup::kpoints` 仍返回进程共享的静态切片。删除 `points[i].irreps` 裸字段；
用 `point.records()` 直接借用完整记录，`point.ids()` 只在需要全局标识时使用。
例如 SG48 的 `GM1+` 在该群的切片中为 0，在全库中为 1492。`IrrepId` 是本版生成表内的标识，不是跨数据版本的永久键。
接收外部数字时要检查整数范围，并调用 `IrrepId::lookup`；不要把来源未知的局部编号强制转为全局编号。

```rust
use cryspglib::irrep::{LabelConvention, query::kpoints_of, types::IrrepKind};

for point in kpoints_of(48, LabelConvention::Cdml) {
    for row in point.records() {
        match row.kind() {
            IrrepKind::SingleValued(ir) => println!("{}: {}", row.ml, ir.subgroups().len()),
            IrrepKind::Spinor(_) => println!("{}: 双值表示", row.ml),
        }
    }
}
```

只要普通子群时，用 `if let Some(ir) = row.as_single_valued()`，再取 `ir.subgroups()` 或 `ir.magnetic_subgroups()`。
不能把自旋表示视作普通子群列表为空；即便展示层希望显示零，也先区别不支持的情形。
旧的 `corep::magnetic_isotropy_coreps_of_irrep` 也改为接收单值视图。

如果调用方只有全局编号，旧的 `subgroups_of(usize)` 改为 `subgroups_of(IrrepId)`。
检测 `UnknownIrrep` 和 `SpinorUnsupported`，不要把错误转换成空切片。
`Ok(&[])` 只表示单值记录确实没有条目；当前普通子群数据中每条单值记录均有条目。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::{query::{subgroups_of, SubgroupLookupError}, types::IrrepId};
    let id = IrrepId::new(1492);
    assert_eq!(id.lookup().unwrap().ml, "GM1+");
    assert!(!subgroups_of(id)?.is_empty());
    assert!(matches!(subgroups_of(IrrepId::new(u16::MAX)),
        Err(SubgroupLookupError::UnknownIrrep(_))));
    Ok(())
}
```

`IrrepRecord` 不再实现 `Copy` 或 `Clone`。保存静态引用或 `row.id()`，不要复制后修改 k、维数或自旋标记。已弃用的 `magnetic_isotropy_coreps_of_sg_k` 也返回记录的静态借用。单值视图的 `isotropy_id(local)` 与 `magnetic_isotropy_id(local)` 分别构造 `IsotropyId` 和 `MagneticIsotropyId`。两个全局表各自独立，`local` 是母记录内的位置，不是方向标签中的数字。比如 SG221 的 `GM4+` 普通表依次有 `P3`、`P1`、`P2`；`isotropy_id(1)` 取到的是 `P1`，全表序号 12400。

用 `id.owner()` 和 `id.record()` 查看原始来源，`id.subgroup()` 恢复上下文。拿到的是可编辑上下文时，`subgroup.id()?` 先核验所属记录及全部描述。普通表的 `identity_subduction()` 与 `other_wave_vector_subduction()` 不再只信可修改的序号；仍接收裸 `usize` 的低层自由函数只检查范围。

## 用表做计算，用 Display 做展示

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::{query::character_table, types::KVector}};

    let sg = SpaceGroupNumber::new(48).unwrap();
    let table = character_table(sg, KVector::new([0, 0, 0], 1))?;
    for row in table.rows() {
        for (op, value) in row.entries() {
            if let Some(chi) = value { println!("{op:?}: {chi}"); }
        }
    }
    println!("{table}");
    Ok(())
}
```

`format_character_table` 仍能生成旧式文本，但不应拿字符串判断计算成功。行的 `None` 表示该行没有这个列，`Some(0+0i)` 是已定义的零。
完整的 Seitz 列包含平移代表，不能把整群操作与表行按位置 `zip`。
`KVector` 按原始整数分子和正分母查表，不约分、不折叠。`row.dimension()` 是所选星臂的维数；
`row.source_index(column)` 可回到 `row.source()` 中的原顺序，保留自旋提升或复合表示的来源。
不同来源的平移按旧表的 10⁻⁵ 格对齐，列使用首次出现的未舍入代表，不把相差整格的平移合并。

**多行共用一个列时**，在 `table.with_scope` 内取得列而不是传 `usize`。下面同一列在标量行上是零，在自旋行上没有提升。`column.operation()` 是合并后的显示代表，`row.source_operation(column)` 保留该行原有精度。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, query::scoped::RowKind}};
    let table = SpaceGroupNumber::new(5).unwrap().catalog(Cdml).point("V")?.character_table()?;
    table.with_scope(|t| {
        let mut rows = t.rows();
        let RowKind::Ordinary(scalar) = rows.next().unwrap().kind() else { unreachable!() };
        let RowKind::Spinor(spin) = rows.next().unwrap().kind() else { unreachable!() };
        let absent = t.columns().find(|&c| spin.lift(c).is_none()).unwrap();
        assert_eq!(scalar.character(absent).unwrap().norm_sqr(), 0.);
        assert_eq!(spin.character(absent), None);
    });
    Ok(())
}
```

### 磁性表：先选本点的行，再取一整行的配对

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{UniNumber, irrep::magnetic_summary::MagneticCharacter};
    let summary = UniNumber::try_from(3)?.irrep_summary()?;
    for point in &summary.kpoints {
        for row in point.rows().filter(|row| row.corep().dim == 1) {
            let corep = row.corep();
            for cell in row.cells()? {
                let column = cell.operation().column;
                match cell.character() {
                    MagneticCharacter::Unitary(z) => println!("{} {column} U {z}", corep.label),
                    MagneticCharacter::Antiunitary(z) => println!("{} {column} A {z}", corep.label),
                    MagneticCharacter::AntiunitaryPending => println!("{} {column} 待定", corep.label),
                }
            }
        }
    }
    Ok(())
}
```

筛选后 `row.index()` 仍是原始行号，不要对筛选结果重新编号。Type-A 待定项不是已定义的反幺正零，也不是普通表缺列。
接口在产出首个单元前验证行长、列序、分级、阶数、有限性和待定标记，不重新求解共表示；
不能据此认证调用方同步改写过的公开数据。

如果要将列传给另一段计算，用只读的 `corep_tables()`。`character` 只接受同一点同一次打开的幺正列。对齐后的点也可 `with_scope`，用 `t.aligned(column)` 找到原输入群元素及精确平移。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{UniNumber, irrep::{magnetic_summary::scoped::AntiunitaryValue, types::KVector}};
    let tables = UniNumber::new(3).unwrap().corep_tables()?;
    tables.at(KVector::new([0; 3], 1)).unwrap().with_scope(|t| {
        let row = t.single_valued_rows().next().unwrap();
        let u = t.unitary_columns().next().unwrap();
        let a = t.antiunitary_columns().next().unwrap();
        assert_eq!(row.character(u).re, 1.);
        assert_eq!(row.antiunitary_value(a), AntiunitaryValue::Pending);
    });
    Ok(())
}
```

`row.wigner_type()` 返回 `Option<CorepType>`。如果没有反幺正操作保持这个 k 点，结果是 `None`，表格显示 `N/A`；旧报告的 `corep_type` 此时仍保存 A，不可当作 Wigner 指标 +1。反幺正列的 `Pending` 则表示有这一列，但值尚未求出。

### 给定有理 k 点，还是查询已有双值表？

`with_bloch_characters` 从已验证的磁群或有限自旋群中筛选保持 k 的元素。下面同一个反平移在 Γ 平方为 +1，在 Z 平方为 −1。输入是**整数胞移**的字符，不是用来计算任意分数平移的原始坐标。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SymmetryOps, UniNumber, ValidatedMagneticOperationSet};
    use cryspglib::characters::{WignerType, bloch::WaveVector};
    let ops = SymmetryOps::from_uni_number(UniNumber::new(3).unwrap())?;
    let group = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    for (k, kind) in [(WaveVector::GAMMA, WignerType::A), (WaveVector::new([0,0,1], 2)?, WignerType::B)] {
        group.with_scope(|g| g.with_bloch_characters(k, |t| {
            let rep = t.corepresentations().unwrap().next().unwrap();
            assert_eq!(rep.kind(), kind);
            Ok(())
        }))?;
    }
    Ok(())
}
```

若需要数据库固定规范的双值行，请用 `db.point("W")?.spinor_table()?`（如 SG23）。`t.product(a, b)` 的 `cell_shift()` 和 `central()` 分别保留胞移和自旋提升符号，`factor()` 合成二者。此表不是上面的单值投影表，也不是磁性共表示表。

## 检测、标准化与站点身份

`detected_dataset()` 只从真实三维分析生成。`with_sites` 中的输入、搜索原胞与精修标准胞各有自己的站点类型。`input_image` 和 `standard_image` 指向同一个原胞；`equivalent` 是实际输入胞对称性下的代表，`crystallographic_orbit` 是完整晶体学轨道代表。检索 Wyckoff 位置要同时看 Hall 设置，不能只用字母。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{Crystal, CellChoice, Idealization, exact::PiAngle};
    let iron = Crystal::new([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
        vec![[0.;3], [0.5;3]], vec![26,26])?;
    let search = iron.analyze().angle_tolerance(PiAngle::ratio::<1, 720>());
    let data = search.detected_dataset()?;
    assert_eq!(data.group().get(), 229);
    data.with_sites(|s| {
        let a = s.input().next().unwrap();
        let row = s.wyckoff(a);
        assert_eq!(row.letter().as_char(), 'a');
        assert_eq!(s.input_image(a), s.primitive().next().unwrap());
    });
    let primitive = search.standardize(CellChoice::Primitive, Idealization::Refine)?;
    assert_eq!(primitive.natom(), 1);
    assert_eq!(data.operations().len(), data.raw().n_operations);
    Ok(())
}
```

- `angle_tolerance(0.25)` 的旧数字单位是**度**。`AngleTolerance::Radians(x)` 显式用弧度，`AngleTolerance::Auto` 自动决定。原始非正有限数仍表示自动；显式指定的宽度必须为正。普通和磁性搜索采用同一角度设置。`moment_tolerance(x)` 只比较磁矩，默认跟随 `symprec` 的数值，与外场的 `field_tolerance` 不同。
- `standardize(to_primitive, no_idealize)` 改为 `standardize(CellChoice::{Primitive, Conventional}, Idealization::{Preserve, Refine})`，原来的 `true, false` 对应 `Primitive, Refine`。返回结构晶胞，不输运磁序。`hall_number()` 和 `international()` 中的序号改为 `HallNumber`、`SpaceGroupNumber`。
- `dataset()` 仍返回可编辑的 `SpaceGroup`。原来的 `ds.symmetry_ops()` 现在是借用视图；迭代用 `ds.symmetry_ops().iter()?`，获取原来的 `SymmetryOps` 用 `.collect()?`。继续链式 `.preserving_fields(...)` 无需修改。损坏的平行数组不再越界或被截短。`data.into_raw()` 是单向的，不接受可编辑报告回转为检测证明。
- `detected_in(hall)` 明确请求一个三维 Hall 设置。`Lattice<F>::reciprocal_columns()` 为逆转置，**不含** `2π`；`to_cartesian()` 返回有方向的变换。`Transform::inverse()` 保留原点所含整格，不取模。
- `determination::determine_all` 成功时直接返回 `Determination`，用 `spacegroup()`、`primitive()` 和 `refined()` 查看，不再逐层解包。`Primitive::len()` 是原胞原子数，`input_to_primitive().len()` 是输入原子数。`sitesym_database::WyckoffSetting::{Hall, Layer}` 严格区分两张表；旧 `ssmdb_get_*` 要处理 `Option`。层设置的表查询不代表支持任意层群识别。
- POSCAR 的元素行使用已知元素或实际原子序数，种类数与计数列一致；正尺度同时作用于晶格及笛卡尔坐标，负尺度代表目标体积。支持选择性动力学标记，但不存储约束；不支持尾部速度块。若有磁矩列，某一站点整组三个分量省略时沿用零磁矩约定，只填一两个分量则报错。

## 让变换方向可见

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::coordinates::{InputCell, KPoint, Point, StandardCell, Transform};
    let map = Transform::<InputCell, StandardCell>::try_new(
        [[1., 1., 0.], [0., 1., 0.], [0., 0., 1.]], [0.25, 0., 0.],
    )?;
    let x = map.map_point(Point::try_new([0., 0.5, 0.])?)?;
    let k = map.pullback_k(KPoint::try_new([0.5, 0., 0.])?)?;
    assert_eq!(x.components(), [0.75, 0.5, 0.]);
    assert_eq!(k.components(), [0.5, 0.5, 0.]);
    Ok(())
}
```

真实数据优先用 `dataset.input_to_standard()?` 取得变换。先 `dataset.data_hall_setting()?` 检查设置，再用
`setting.to_standard_k(data_k)` 与 `map.pullback_k(...)`。只有启用 `irrep` 才有设置校验；坐标类型与一般变换在核心模式可用。
已有目录点和原始 `SpaceGroup` 数据集时，`point.input_coordinate(&dataset)?` 一次检查所属群、Hall 及变换，返回 `KPoint<InputCell>`。没有自动原点转换：SG48 检测到 228 时明确报错，不能假装是 229。

## 磁性表列如何对齐到模型？

从实测晶胞出发，`detected_magnetic(fractional_tolerance)` 用完整乘法表验证归约代表，再从空间投影确定家族。没传磁矩时 `magnetic()` 为 `None`，显式传全零磁矩则可以得到带纯时间反演的灰群。结构母群、家族与磁表匹配设置分别读取。若实际匹配设置不是该 UNI 的首个磁性 Hall，`input_to_first()` 返回 `Ok(None)`；不能把 `input_to_matched()` 当作到首设置的变换。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::Crystal;
    let fe = Crystal::new([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
        vec![[0.5;3]], vec![26])?.with_magnetic(vec![[0.,0.,1.]])?;
    let data = fe.analyze().detected_magnetic(1e-8)?;
    let setting = data.magnetic().unwrap();
    assert_eq!(data.structural_group().get(), 221);
    assert_eq!(setting.family().get(), 123);
    assert_eq!(setting.uni().get(), 1005);
    let frame = setting.input_to_first()?.unwrap();
    data.operations().with_scope(|g| {
        let summary = g.bind_irreps(setting.uni(), &frame, 1e-8)?;
        assert!(summary.points().any(|p| p.summary().label == "GM"));
        Ok::<_, cryspglib::irrep::magnetic_summary::AlignmentError>(())
    })?;
    Ok(())
}
```

`set.with_scope(|g| …)` 中的 `g.bind_irreps(uni, &frame, tolerance)` 将严格 UNI 摘要与实际操作一一配对。`frame` 的终点必须是该 UNI 的**首个磁性 Hall**，不是任意识别输出的标准 Hall，也不是幺正子群的数据 Hall。线性部分须为整数幺模矩阵；负行列式表示显式的被动换基，不证明晶体具有反射对称。首 Hall 下逐分量平移容差须为正且不超过 `1e-5`，舍入误差足以改变匹配结论时拒绝。这里不做超胞展开或设置搜索。下面把数据库操作倒序，观察同一个表列如何定位到新的输入序号。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SymmetryOps, UniNumber, ValidatedMagneticOperationSet};
    use cryspglib::coordinates::Transform;
    use cryspglib::irrep::magnetic_summary::AlignmentError;
    let uni = UniNumber::try_from(22)?;
    let mut ops = SymmetryOps::from_magnetic_database(uni.get())?;
    ops.operations.reverse();
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    let frame = Transform::try_new([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]], [0.;3])?;
    set.with_scope(|g| {
        let bound = g.bind_irreps(uni, &frame, 1e-8)?;
        let x = bound.points().find(|p| p.summary().label == "X").unwrap();
        let c = x.columns().nth(1).unwrap();
        assert_eq!(c.operation().magnetic_operation_index, 1);
        assert_eq!(c.element().index(), 2);
        assert_eq!(g.operation(c.element()).translation, [0.5, 0.5, 0.0]);
        assert_eq!(c.shift().to_ints()?, [-1, 0, 0]);
        Ok::<_, AlignmentError>(())
    })?;
    Ok(())
}
```

输入操作指验证器保存的 `[0,1)` 代表，不能恢复验证前丢弃的整数。先在磁性首 Hall 核对唯一性和所有商群乘积，再转到幺正子群的数据 Hall。UNI 22 的两个幺正操作在后者归约后看似相同，但 X 点所需相位恰好相反。不要按归约后的旋转和平移只取第一个匹配项。

用 `x.input_coordinate()` 取模型波矢。列满足 `t_变换后 = t_表列 + shift + residual`，位移是数据 Hall 下的精确晶格矢量，心格分量不一定是整数。`unitary_trace_phase()` 给出 `φ = exp(+2πi k·shift)`，忽略匹配残差，反幺正列返回 `None`。在库的正号平移约定下，同一规范中 `χ_变换后 = φ χ_表列`；若模型的平移算子使用负号，相同代表变换的相位取共轭。此接口不认证轨道 sewing、自旋提升或哈密顿量。

## 用同一组元素完成运算

```rust
use cryspglib::spin_group::CoplanarSpinSpaceGroup;
fn check(ssg: &CoplanarSpinSpaceGroup) {
    ssg.with_scope(|g| {
        for x in g.elements() {
            let p = g.product(x, g.inverse(x));
            assert_eq!(p.rep(), g.identity());
            assert!(g.lifts(g.spatial(x)).any(|h| h == x));
        }
        assert!(g.kernel().any(|x| x == g.identity()));
    });
}
```

`p.rep()` 只表示有限表中的乘积。还要按计算目的使用 `p.cell_shift()`、`p.translation_residual()` 和 `p.action_residual()`。
`g.kernel()` 返回完整元素；旧 `spin_only_kernel()` 返回自旋点群的序号，不是同一种对象。
不要从另一个 `with_scope` 带回元素。跨任务可返回不带作用域的数值或报告，再显式查找。

`ValidatedMagneticOperationSet` 在构造时拒绝乘积缺失或歧义、错误单位、非双侧逆和不结合。
在 `set.with_scope(|g| …)` 中可直接写 `g.product(x, g.inverse(x))`。`g.unitary_kernel()` 是反幺正标志为假的商类，不是自旋空间群的空间投影核。`g.operation(x)` 借用验证器归约后的代表，`g.product` 不返回整数平移。
旧的 `identity_index()`、`inverse_index(i)`、`product_index(i, j)` 仍可用于诊断；原始编号不能充当作用域的元素。

## 精确参数与有限群特征标

`PiAngle` 保留 π 的有理倍数及整圈数，适合角度相加、相减、整数倍和取半角相位。编译期写 `PiAngle::ratio::<1, 3>()`；运行期写 `PiAngle::new(n, d)?`。`Phase` 表示单位圆上的点，**不是**未经取模的角度。用 `pi_fraction(1, 3)` 表示 exp(iπ/3)，用 `from_turns(1, 3)` 表示 exp(2πi/3)。不从浮点数猜分母。`Surd` 的四个整数按 `1, √2, √3, √6` 排列，共用正分母，自动约分；与 `ExactComplex` 一起支持受检加减乘和共轭。`Surd` 的系数为 `i64`、分母为 `u64`，相位周期为 `u128`。零分母和中间量超界分别报错。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::exact::{PiAngle, Phase, Surd, ExactComplex};
    const THIRD: PiAngle = PiAngle::ratio::<1, 3>();
    const ROOT: ExactComplex = THIRD.phase().exact_value().unwrap();
    let turn = THIRD.checked_scale(6)?;
    assert_ne!(turn, PiAngle::ZERO);
    assert_eq!(turn.phase(), Phase::ONE);
    assert_eq!(turn.half_phase(), Phase::NEG_ONE);
    let c = ROOT;
    assert_eq!(c.im, Surd::new([0,0,1,0], 2)?);
    assert_eq!(c.checked_mul(c.checked_conj()?)?, ExactComplex::ONE);
    assert_eq!(Surd::SQRT_2.checked_mul(Surd::SQRT_3)?, Surd::SQRT_6);
    let fifth = Phase::from_turns(1, 5)?;
    assert!(fifth.exact_value().is_none());
    assert_eq!(fifth.pow(5), Phase::ONE);
    Ok(())
}
```

有理波矢用 `k.translation_phase(&delta)?`，任意有理向量对用 `exact_bloch_phase(&k, &delta)?`；磁性对齐列的 `exact_trace_phase()` 在反幺正列返回 `None`。传给数值矩阵前才调用 `to_complex()`。未经取模的参数、星臂和原点仍需保留，不能用相位替代其来源。

磁操作集和自旋群都从 `with_scope` 进入，普通 Γ 则从 `catalog.with_gamma` 进入。以下示例选取反演群的平凡子群，诱导得到正则表示。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{HallNumber, SymmetryOps, ValidatedMagneticOperationSet};
    let ops = SymmetryOps::from_hall_number(HallNumber::new(2).unwrap())?;
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    set.with_scope(|group| group.with_characters(|g| {
        assert_eq!(g.source(g.identity()), group.identity());
        let exact = g.exact()?;
        let odd = g.rows().find(|&r| r != g.trivial()).unwrap();
        assert_eq!(exact.tensor(odd, odd)?.terms(), &[(g.trivial(), 1)]);
        let regular = g.with_generated_subgroup([], |h, i| {
            assert_eq!(i.index(), 2);
            assert_eq!(i.embed(h.identity()), g.identity());
            let child = h.exact()?;
            let inclusion = i.exact(&exact, &child);
            assert_eq!(inclusion.restrict(odd)?.multiplicity(h.trivial()), 1);
            inclusion.induce(h.trivial())
        })?;
        assert_eq!(regular.multiplicity(odd), 1);
        assert_eq!(exact.content_character(&regular, g.identity())?,
                   cryspglib::exact::ExactComplex::from_integer(2));
        Ok(())
    }))?;
    Ok(())
}
```

`g.with_subgroup(list, …)` 校验指定列表；`g.with_generated_subgroup(generators, …)` 取生成闭包。母群和子群行、元素有不同的作用域。`g.corepresentations()` 对纯幺正来源返回 `None`；有反幺正陪集时，可用 `c.kind()` 查 Wigner 类型，`c.restriction()` 查限制到幺正核的重数。这里的商群保留输入胞内的心格平移，不是连续自旋群、双值表示或任意 k 的小群。

## 从实际操作集生成不可约网格

```rust
fn main() -> Result<(), cryspglib::SymError> {
    use cryspglib::SymmetryOps;
    let ordinary = SymmetryOps::from_database(1)?;
    let mesh = [3, 1, 1];
    assert_eq!(ordinary.irreducible_mesh(mesh, [0; 3])?.num_ir, 3);
    assert_eq!(ordinary.grey_extension()?.irreducible_mesh(mesh, [0; 3])?.num_ir, 2);
    Ok(())
}
```

`ops.irreducible_mesh(mesh, shift)` 使用每个操作自己的分级：幺正为 `W⁻ᵀ`，反幺正为 `−W⁻ᵀ`。平移不移动 k 点。若物理上允许纯时间反演，在筛外场前显式建立灰群；不能在筛选后无条件补入 `−k`。此入口只核验动量作用构成群，不认证完整磁操作集。旧的 `stabilized_reciprocal_mesh` 接收非空 q 列表时，若容差筛出的作用不闭合，将报 `InvalidInput`。

频繁迭代时先把半移和分母存入 `Mesh`。`with_scope` 中只能把代表点传给 `multiplicity`。`with_bz` 额外给出 BZ 像，`bz.source(image)` 回到原网格，`bz.at_address(...)` 查不到时返回 `None`。BZ 重定位沿用有限候选搜索，不证明任意倾斜晶格的全局最近像。原始 `dense_grid_points_by_rotations` 与 `dense_bz_grid_points_by_rotations` 需要**倒空间作用矩阵**，遇到离网的像报错，不再按整数下标舍入。

```rust
fn main() -> Result<(), cryspglib::SymError> {
    use cryspglib::{SymmetryOps, exact::PiAngle, mesh::{HalfShift, Mesh}};
    let grid = Mesh::try_new([4, 1, 1], HalfShift::new([true, false, false]))?;
    let ops = SymmetryOps::from_database(1)?.grey_extension()?;
    let reduced = grid.reduce(&ops)?;
    reduced.with_scope(|g| {
        let p = g.at_address([0; 3]);
        assert_eq!(g.momentum(p).fractions()[0], (1, 8));
        assert_eq!(g.momentum(p).bloch_phase([1,0,0]), PiAngle::ratio::<1,4>().phase());
        assert_eq!(g.multiplicity(g.representative(p)), 2);
    });
    Ok(())
}
```

## 普通单值 Γ：何时要变基？

只想知道极矢量和自己相乘能得到哪些不可约表示时，调用 `content()`；还要实际的对称适配向量时，再用 `decompose()`。后者的 `basis()` 是按行存储的方阵，每个**列**向量用输入基底表示。`blocks()` 按副本给出列范围。相位和重复副本之间的基底并不唯一。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    let cubic = SpaceGroupNumber::try_from(221)?.catalog(Cdml);
    let result = cubic.with_gamma(|g| {
        let v = g.rep("GM4-")?;
        assert_eq!(v.symmetric_square()?.content()?.to_string(), "GM1+ ⊕ GM3+ ⊕ GM5+");
        assert_eq!(v.exterior_square()?.content()?.to_string(), "GM4+");
        v.tensor(&v)?.decompose()
    })?;
    assert_eq!(result.content().dimension(), 9);
    assert_eq!(result.basis().len(), 81);
    assert!(result.residual() < 1e-10);
    for (ir, columns) in result.blocks() {
        println!("{} #{}: {:?}", ir.cdml(), ir.irnumber(), columns);
    }
    Ok(())
}
```

要保留 `√3/2`、归一化对称积里的 `√2` 和复相位，用 `g.exact()?` 切换同一组元素上的系数域。它先按数据库的有限取值集解码，再在根式域复证全部矩阵群律、酉性、复分量迹和正交完备性。精确表示的 `character(x)` 和 `dual()` 需用 `?` 传播受检算术错误。精确与数值表示不能直接张量；显式调用 `to_numeric()` 后才有 `decompose()`，不把一般酉变基宣称为根式解。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml, exact::Surd};
    let db = SpaceGroupNumber::try_from(156)?.catalog(Cdml);
    db.with_gamma(|g| {
        let plane = g.exact()?.rep("GM3")?;
        let strain = plane.symmetric_square()?;
        let mixed = Surd::new([0,0,0,1], 4)?; // √6/4
        assert!(g.elements().any(|x| strain.matrix(x).iter().any(|z| z.re == mixed)));
        assert_eq!(strain.content()?, *strain.to_numeric().decompose()?.content());
        Ok(())
    })?;
    Ok(())
}
```

`rep` 和 `rep_by_id` 返回整条物理表示。SG75 的 BC `Γ2Γ4` 是 CDML `GM3GM4`；它的两个复分量共享物理行 `owner()`。要继续计算其中一个分量，用 `g.realize(ir)`，不要按 `owner()` 取回整对，也不要用物理行的 BC 标签命名单个分量。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Bc};
    let db = SpaceGroupNumber::try_from(75)?.catalog(Bc);
    let pair = db.with_gamma(|g| g.rep("Γ2Γ4")?.content())?;
    db.with_gamma(|g| {
        let a = g.realize(pair.terms()[0].0)?;
        let b = g.realize(pair.terms()[1].0)?;
        assert_eq!(a.dual().content()?, b.content()?);
        assert_eq!(a.tensor(&b)?.content()?, g.trivial().content()?);
        Ok(())
    })?;
    Ok(())
}
```

## 在同一次嵌入下计算和定位子星

只做完整星分导，不查询星内位置时，可直接用绑定在目录上的嵌入。下面还用同一嵌入计算 Γ 限制与诱导。`i.restrict` 不换基；`i.same_lattice()` 证明两边的原胞平移格相等，只有它的返回值才有 `induce` 方法。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, isotropy::IsotropyDirection::Label}};
    let db = SpaceGroupNumber::try_from(221)?.catalog(Cdml);
    let path = db.embedding("GM4+", Label("P1"))?;
    let report = path.subduce_full_star("X1+")?;
    assert_eq!((report.subgroup_sg(), report.blocks().len()), (83, 2));
    let up = path.with_gamma(|g, h, i| {
        let v = g.rep("GM4+")?;
        let w = h.trivial();
        let down = i.restrict(&v)?;
        let up = i.same_lattice()?.induce(&w)?;
        assert_eq!(g.hom_dim(&up, &v)?, h.hom_dim(&w, &down)?);
        up.content()
    })?;
    assert_eq!(up.dimension(), 6);
    Ok(())
}
```

比较多个方向时，在 `db.with_gamma` 中对同一母群调用 `g.with_subgroup(&path, |h, i| …)`。子群不能混用，诱导回母群后的结果可以继续组合。若要定位某个波矢所属的子星，可以使用下面更细的作用域接口。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::{LabelConvention::Cdml, subduction::SubgroupEmbedding};
    use cryspglib::irrep::isotropy::{irrep_by_label, isotropy_subgroup_for_direction, IsotropyDirection};

    let h = isotropy_subgroup_for_direction(221, "GM4+", Cdml, IsotropyDirection::Label("P1"))?;
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
    let x = irrep_by_label(221, "X1+", Cdml)?;
    let dimension = embedding.with_scope(&h, |e| {
        e.with_probe(x, |probe| {
            let q = e.fold_wave_vector(&probe.seed_k()?)?;
            let result = e.subduce_full_star(probe)?;
            assert_eq!(result.report().blocks().len(), 2);
            Ok(result.block_at(&q)?.expect("折叠种子所在的子星").block_dimension())
        })
    })?;
    assert_eq!(dimension, 2);
    Ok(())
}
```

这里 `GM4+` 选择降群方向，`X1+` 才是被分导的探针。要用同一母群的原表记录，不能传入副本。
`with_scope` 绑定实际借用的嵌入，`with_probe` 再绑定一条单值表示。`block_at` 按子群真实倒格查整颗星，
不是对三个分量分别取模。`probe_embedding` 给出的其他合法基变换不一定是数据库默认的稳定子设置；
接口使用实际的 `Tᵀ k`，不会偷换回默认变换。

### 显式选择参数线而非其承载记录

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, SubductionProbe, subduce}};
    use cryspglib::irrep::{subduction::Rat, isotropy::IsotropyDirection::Label};
    let db = SpaceGroupNumber::new(196).unwrap().catalog(Cdml);
    let line = SubductionProbe::Line { label: "DT1", parameter: Rat::new(1,4)? };
    let request = db.subduction_request(line).direction(Label("4D1")).ordinal(10038);
    let report = subduce(&request)?;
    assert_eq!(report.probe(), line);
    assert_eq!(report.condensing().cdml, "W1");
    Ok(())
}
```

单独传冻结线标签不再默认为承载它的定点记录。固定记录用 `SubductionProbe::Fixed("W1")`。磁性几何的 `EmbeddingMap::new(&geometry, map)?` 从规范 UNI 表取得源，先查晶格包含和旋转，`verify_shift(shift)` 再查所有类的平移；`realises_record_lattice()` 另查等格，不能由包含推出。

### 连续 PIR：只传活跃参数

`PirNumber` 是物理来源编号，`CirNumber` 是复不可约分量编号，两个编号都不是查询表的 `IrrepId`。`db.parametric_sources()` 枚举本群注册的连续来源；SG1 仍用独立的体参数接口。`family.slots()` 的顺序取自原生档案，和空间直角坐标无关。例如 SG3 的 F1 使用 α 和 γ，固定 β 为零。

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, exact::{ExactComplex, Surd}};
    use cryspglib::irrep::{LabelConvention::Cdml, archive::PirNumber, isotropy::IsotropyDirection::Label};
    use cryspglib::irrep::subduction::{ExactSeitz, Rat, Vec3R};
    let db = SpaceGroupNumber::new(3).unwrap().catalog(Cdml);
    let family = db.parametric::<2>(PirNumber::new(51).unwrap())?;
    let bound = db.embedding("GM1", Label("P1"))?;
    let r = bound.subduce_parametric(family, [Rat::new(1,8)?, Rat::new(1,7)?])?;
    let translate = |v| ExactSeitz::new([[1,0,0],[0,1,0],[0,0,1]], Vec3R::from_ints(v));
    let x = r.parent_character(&translate([1,0,0]))?;
    assert_eq!(x.exact_value()?, Some(ExactComplex::new(Surd::SQRT_2, Surd::ZERO)));
    let z = r.parent_character(&translate([0,0,1]))?;
    assert_eq!(z.exact_value()?, None);
    assert!(z.terms().iter().all(|t| t.phase.order() == 7));
    Ok(())
}
```

`None` 只说明不能逐项化到当前根式域；带符号的臂、根式系数和有理相位仍可读取。`reconstruction()` 是数值分导的独立对照，不应当作子群全部分解的符号证明。对固定点和参数线，`report.direction().id` 是普通子群记录，`report.condensing().k` 是承载记录的波矢，结果项的 `cir` 对构造目标为 `None`。访问具体子星的 `target.little_character(point, op)` 时，目标与点必须来自同一次 `block.with_scope`。

磁性分导用单值记录的 `magnetic_direction(...)` 得到 `MagneticIsotropyId`，再用 `id.gamma_request(source, sign)` 绑定 Γ 源，不能拿普通方向编号代替。`uni.settings()` 枚举可配对的磁性 Hall；`UniHall::new` 拒绝不相容的 UNI/Hall 组合。查族空间群请用 `detected.magnetic().unwrap().family()`（确认有磁识别结果后），不要取 BNS 前缀。比如 UNI 13 的 BNS 是 3.6，去掉反幺正标记后包含心平移，族空间群是 5。

## Rustb 直接调用方

通过 `model.crystal_symmetry(...)` 获得数据集，不再手工拼装 `CrystalSymmetryDataset`。

| 原调用或假设 | 新调用与边界 |
|---|---|
| `canonical_coordinate`、`model_coordinate` 是裸数组 | 分别为 `KPoint<DataHall>` 和 `KPoint<InputCell>`。只在进入裸数组接口时取 `.components()` 或 `.as_array()` |
| 解析 `character_table_at("GM")` 的字符串 | 计算调用 `structured_character_table_at("GM")?`，用每行的 `entries()`；文本仍可调用 `character_table_at` |
| 用 `character_table_operations()` 取操作 | 改用 `data_hall_operations()?`，它给出整群，**不是**当前 k 点的列 |
| 外场降群后沿用原群表 | 检查原分析结果；群已降低、设置不一致或 CDML 标签有歧义时报错，不猜测设置 |
| 把反幺正字符用于线性拟合 | 只拟合幺正字符，两种反幺正情形都保留列位置，独立检查反幺正 sewing |

## 验证命令

在含两库的父工作区运行。核心、默认功能和测试工具分开验收；以下命令不更新依赖。

```bash
cargo test -p cryspglib --locked --offline --no-default-features --all-targets
cargo test -p cryspglib --locked --offline --no-default-features --features test-utils --all-targets
cargo test -p cryspglib --locked --offline --release --all-targets
cargo test -p cryspglib --locked --offline --release --features test-utils --all-targets
cargo test -p cryspglib --locked --offline --release --doc
cargo test -p cryspglib --locked --offline --release --test gamma_algebra -- --ignored --exact audit_gamma_embeddings --nocapture
cargo test -p cryspglib --locked --offline --release --test typed_characters --test exact -- --include-ignored --nocapture
cargo test -p cryspglib --locked --offline --release --lib -- --ignored audit_magnetic_column_alignment --nocapture
cargo test -p cryspglib --locked --offline --release --lib -- --ignored audit_all_1651_magnetic_summaries --nocapture
cargo clippy -p cryspglib --locked --offline --all-targets -- -D warnings
cargo test -p Rustb --locked --offline --release --no-default-features --features openblas-system,cryspglib --lib -- crystal_symmetry:: irrep_analysis:: hamiltonian_symmetry::
```
