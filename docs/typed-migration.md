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

## 用表做计算，用 Display 做展示

```rust
use cryspglib::{SpaceGroupNumber, irrep::{query::character_table, types::KVector}};

let sg = SpaceGroupNumber::new(48).unwrap();
let table = character_table(sg, KVector::new([0, 0, 0], 1))?;
for row in table.rows() {
    for (op, value) in row.entries() {
        if let Some(chi) = value { println!("{op:?}: {chi}"); }
    }
}
println!("{table}");
# Ok::<(), Box<dyn std::error::Error>>(())
```

`format_character_table` 仍能生成旧式文本，但不应拿字符串判断计算成功。行的 `None` 表示该行没有这个列，`Some(0+0i)` 是已定义的零。
完整的 Seitz 列包含平移代表，不能把整群操作与表行按位置 `zip`。
磁性表中的待定反幺正项与普通表缺列原因不同，也不能补零。

## 让变换方向可见

```rust
use cryspglib::coordinates::{InputCell, KPoint, Point, StandardCell, Transform};
let map = Transform::<InputCell, StandardCell>::try_new(
    [[1., 1., 0.], [0., 1., 0.], [0., 0., 1.]], [0.25, 0., 0.],
)?;
let x = map.map_point(Point::try_new([0., 0.5, 0.])?)?;
let k = map.pullback_k(KPoint::try_new([0.5, 0., 0.])?)?;
assert_eq!(x.components(), [0.75, 0.5, 0.]);
assert_eq!(k.components(), [0.5, 0.5, 0.]);
# Ok::<(), Box<dyn std::error::Error>>(())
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

## 验证命令

在含两库的父工作区运行，下列命令不改变依赖解析。`,`
```bash
cargo test -p cryspglib --locked --offline --release --no-default-features --all-targets
cargo test -p cryspglib --locked --offline --release --all-targets
cargo test -p cryspglib --locked --offline --release --features test-utils --all-targets
cargo test -p cryspglib --locked --offline --release --doc
cargo clippy -p cryspglib --locked --offline --all-targets -- -D warnings
cargo test -p Rustb --locked --offline --release --no-default-features --features openblas-system,cryspglib --lib -- crystal_symmetry:: irrep_analysis:: hamiltonian_symmetry::
```
