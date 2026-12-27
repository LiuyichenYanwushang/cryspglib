# cryspglib 0.4.0 · 按调用方式迁移

[设计图与验收路线](typed-symmetry.md) · [构建配置与耗时对照](api-feedback.md)

本页面向从旧接口迁移的 Rust 调用方。普通查询不要求 `with_scope`。只有持有元素跨多次乘法、投影或分导时，才需要将算法放入一个作用域。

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

### 磁性表：先选本点的行，再取一整行的配对

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::irrep::magnetic_summary::{MagneticCharacter, magnetic_irrep_summary_by_uni};
    let summary = magnetic_irrep_summary_by_uni(3).map_err(|error| format!("{error:?}"))?;
    for point in &summary.kpoints {
        for (row, corep) in point.coreps.iter().enumerate() {
            for cell in point.character_cells(row)? {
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

先 `enumerate()` 再筛选来源，避免行编号改变。Type-A 待定项不是已定义的反幺正零，也不是普通表缺列。
接口在产出首个单元前验证行长、列序、分级、阶数、有限性和待定标记，不重新求解共表示；
不能据此认证调用方同步改写过的公开数据。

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
没有自动原点转换：SG48 检测到 228 时明确报错，不能假装是 229。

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
用 `identity_index()`、`inverse_index(i)`、`product_index(i, j)` 只读检查这张表；后两个方法遇越界返回 `None`。
这些原始编号属于当前磁操作集，不应移用到另一张表，也不能充当自旋群作用域的元素。

## 在同一次嵌入下计算和定位子星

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
cargo clippy -p cryspglib --locked --offline --all-targets -- -D warnings
cargo test -p Rustb --locked --offline --release --no-default-features --features openblas-system,cryspglib --lib -- crystal_symmetry:: irrep_analysis:: hamiltonian_symmetry::
```
