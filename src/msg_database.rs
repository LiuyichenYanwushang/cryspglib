//! 磁性空间群数据库。
//!
//! 包含磁性空间群类型、对称操作、Hall 映射等数据以及查询函数。
//! 数据部分由 `msg_database_gen.rs` 提供（自动转换自 C）。
//! 逻辑函数手动移植自 `msg_database.txt`。

include!("msg_database_gen.rs");

use crate::database::UniHall;
use crate::debug;
use crate::symmetry::{MagneticSymmetry, Symmetry};
use crate::{HallNumber, MagneticType, UniNumber};

/// 获取磁性空间群类型。
pub fn get_magnetic_spacegroup_type(uni_number: usize) -> &'static MagneticSpacegroupType {
    if uni_number > 0 && uni_number < MAGNETIC_SPACEGROUP_TYPES.len() {
        &MAGNETIC_SPACEGROUP_TYPES[uni_number]
    } else {
        &MAGNETIC_SPACEGROUP_TYPES[0]
    }
}

/// 返回给定 Hall 编号的最小和最大 UNI 编号。
/// `uni_number_range[0]` = 最小, `[1]` = 最大。
pub fn get_uni_candidates(hall_number: usize) -> Option<[usize; 2]> {
    if hall_number >= MAGNETIC_SPACEGROUP_HALL_MAPPING.len() {
        return None;
    }
    let raw = MAGNETIC_SPACEGROUP_HALL_MAPPING[hall_number];
    Some([raw[0] as usize, raw[1] as usize])
}

fn setting(uni_number: usize, hall_number: usize) -> Option<UniHall> {
    let uni = UniNumber::try_from(uni_number).ok()?;
    if hall_number == 0 {
        Some(uni.first_setting())
    } else {
        UniHall::new(uni, HallNumber::try_from(hall_number).ok()?)
    }
}

/// 获取磁性对称操作。低层 Hall=0 表示此 UNI 的第一个设置。
pub fn get_spacegroup_operations(
    uni_number: usize,
    hall_number: usize,
) -> Option<MagneticSymmetry> {
    let setting = setting(uni_number, hall_number)?;
    let operations = setting.operations();
    if debug::debug_enabled() {
        let offset = setting.offset();
        let [order, start] = MAGNETIC_SPACEGROUP_OPERATION_INDEX[uni_number][offset];
        debug::debug_print(format_args!(
            "Load operations with UNI={uni_number}, hall={hall_number}: hall_number_offset={offset} order={order} starts={start}\n"
        ));
    }
    let mut sym = MagneticSymmetry::with_capacity(operations.len());
    for operation in operations {
        let op = operation.to_symmetry_op();
        sym.push(op.rotation, op.translation, op.time_reversal);
    }
    Some(sym)
}

/// 获取标准变换。低层 Hall=0 表示此 UNI 的第一个设置。
pub fn get_std_transformations(uni_number: usize, hall_number: usize) -> Option<Symmetry> {
    let hall_number_offset = setting(uni_number, hall_number)?.offset();
    let mut sym = Symmetry::with_capacity(7);
    // Identity transformation as first element
    sym.push([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3]);

    for &enc in &ALTERNATIVE_TRANSFORMATIONS[uni_number][hall_number_offset] {
        if enc == 0 {
            break;
        }
        let (tmat, origin_shift) = crate::spg_database::decode_symmetry(enc);
        sym.push(tmat, origin_shift);
    }

    Some(sym)
}
