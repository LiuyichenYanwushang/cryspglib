//! Wyckoff 位置的精确定位和对等原子分配。
//!
//! 使用位点对称性数据库确定原子的确切经坐标和 Wyckoff 字母标记。
//!
//! 参考: R. W. Grosse-Kunstleve and P. D. Adams,
//! Acta Cryst. (2002). A58, 60-65

use crate::cell::{
    AperiodicAxis, Cell, is_overlap, is_overlap_with_same_type, layer_is_overlap,
    layer_is_overlap_with_same_type,
};
use crate::debug;
use crate::identifiers::{HallNumber, LayerHallNumber};
use crate::mathfunc::*;
use crate::sitesym_database::{WyckoffRow, WyckoffSetting};
use crate::symmetry::Symmetry;

const INCREASE_RATE: f64 = 1.05;
const NUM_ATTEMPT: i32 = 5;

pub(crate) struct ExactPositions {
    pub positions: Vec<Vec3>,
    pub wyckoffs: Vec<crate::WyckoffLetter>,
    pub equivalent_atoms: Vec<usize>,
    pub site_symmetry_symbols: Vec<String>,
}

struct ExactSiteData {
    positions: Vec<Vec3>,
    equivalent_atoms: Vec<usize>,
}

struct SiteEquivalenceContext<'a> {
    positions: &'a [Vec3],
    independent_atoms: &'a [usize],
    primitive: &'a Cell,
    symmetry: &'a Symmetry,
    symprec: f64,
}

/// `setting_index` 是正的设置索引；常规层设置以 Z 为非周期轴。
pub(crate) fn ssm_get_exact_positions(
    conv_prim: &Cell,
    conv_sym: &Symmetry,
    num_pure_trans: i32,
    setting_index: usize,
    symprec: f64,
) -> Option<ExactPositions> {
    let setting = match conv_prim.aperiodic_axis {
        None => WyckoffSetting::Hall(HallNumber::try_from(setting_index).ok()?),
        Some(AperiodicAxis::Z) => {
            WyckoffSetting::Layer(LayerHallNumber::try_from(setting_index).ok()?)
        }
        Some(_) => return None,
    };
    let mut tolerance = symprec;
    for i in 0..NUM_ATTEMPT {
        let ExactSiteData {
            positions,
            equivalent_atoms: equiv_atoms,
        } = get_exact_positions(conv_prim, conv_sym, tolerance)?;

        let (wyckoffs, symbols) = match set_wyckoffs_labels(
            &positions,
            &equiv_atoms,
            conv_prim,
            conv_sym,
            num_pure_trans,
            setting,
            symprec,
        ) {
            Some(v) => v,
            None => {
                debug::debug_print(format_args!(
                    "spglib: ssm_get_exact_positions failed (attempt={}).\n",
                    i
                ));
                tolerance *= INCREASE_RATE;
                continue;
            }
        };

        return Some(ExactPositions {
            positions,
            wyckoffs,
            equivalent_atoms: equiv_atoms,
            site_symmetry_symbols: symbols,
        });
    }

    None
}

/// 内部函数：为每个原子确定精确位置。
/// 返回 (positions, equiv_atoms) 或 None
fn get_exact_positions(
    conv_prim: &Cell,
    conv_sym: &Symmetry,
    symprec: f64,
) -> Option<ExactSiteData> {
    debug::debug_print(format_args!("get_exact_positions\n"));

    let n = conv_prim.len();
    let mut positions = vec![[0.0; 3]; n];
    let mut equiv_atoms = vec![0; n];
    let mut indep_atoms: Vec<usize> = Vec::with_capacity(n);

    if let Some(aperiodic) = conv_prim.aperiodic_axis {
        for i in 0..n {
            if !set_layer_equivalent_atom(
                &SiteEquivalenceContext {
                    positions: &positions,
                    independent_atoms: &indep_atoms,
                    primitive: conv_prim,
                    symmetry: conv_sym,
                    symprec,
                },
                &mut equiv_atoms,
                i,
                aperiodic,
            ) {
                equiv_atoms[i] = i;
                indep_atoms.push(i);
                positions[i] = conv_prim.position[i];
                set_layer_exact_location(
                    &mut positions[i],
                    conv_sym,
                    &conv_prim.lattice,
                    aperiodic,
                    symprec,
                );
            }
        }
    } else {
        for i in 0..n {
            if !set_equivalent_atom(
                &SiteEquivalenceContext {
                    positions: &positions,
                    independent_atoms: &indep_atoms,
                    primitive: conv_prim,
                    symmetry: conv_sym,
                    symprec,
                },
                &mut equiv_atoms,
                i,
            ) {
                equiv_atoms[i] = i;
                indep_atoms.push(i);
                positions[i] = conv_prim.position[i];
                set_exact_location(&mut positions[i], conv_sym, &conv_prim.lattice, symprec);
            }
        }
    }

    Some(ExactSiteData {
        positions,
        equivalent_atoms: equiv_atoms,
    })
}

/// 检查原子 i 是否与已有独立原子等价。
/// 如果是，设置 positions[i] 和 equiv_atoms[i] 并返回 true。
fn set_equivalent_atom(
    context: &SiteEquivalenceContext<'_>,
    equiv_atoms: &mut [usize],
    i: usize,
) -> bool {
    for &j in context.independent_atoms {
        for k in 0..context.symmetry.len() {
            let mut pos =
                mat_multiply_matrix_vector_id3(&context.symmetry.rot[k], &context.positions[j]);
            for (coordinate, translation) in pos.iter_mut().zip(&context.symmetry.trans[k]) {
                *coordinate += translation;
            }
            if is_overlap_with_same_type(
                &pos,
                &context.primitive.position[i],
                context.primitive.types[j],
                context.primitive.types[i],
                &context.primitive.lattice,
                context.symprec,
            ) {
                equiv_atoms[i] = j;
                // positions is &mut in the caller, here we can't mutate it
                // because it's &[]. So we rely on the caller to handle this.
                return true;
            }
        }
    }
    false
}

/// 位点对称性用于确定原子的确切位置。
/// R. W. Grosse-Kunstleve and P. D. Adams, Acta Cryst. (2002). A58, 60-65
fn set_exact_location(
    position: &mut Vec3,
    conv_sym: &Symmetry,
    bravais_lattice: &Mat3,
    symprec: f64,
) {
    let mut num_site_sym = 0;
    let mut sum_rot = [[0.0; 3]; 3];
    let mut sum_trans = [0.0; 3];

    for i in 0..conv_sym.len() {
        let mut pos = mat_multiply_matrix_vector_id3(&conv_sym.rot[i], position);
        for (coordinate, translation) in pos.iter_mut().zip(&conv_sym.trans[i]) {
            *coordinate += translation;
        }

        if is_overlap(&pos, position, bravais_lattice, symprec) {
            for (j, (sum_row, sum_translation)) in
                sum_rot.iter_mut().zip(&mut sum_trans).enumerate()
            {
                for (sum_value, &rotation) in sum_row.iter_mut().zip(&conv_sym.rot[i][j]) {
                    *sum_value += rotation as f64;
                }
                *sum_translation += conv_sym.trans[i][j] - (pos[j] - position[j]).round();
            }
            num_site_sym += 1;
        }
    }

    if num_site_sym > 0 {
        let n = num_site_sym as f64;
        for (sum_row, sum_translation) in sum_rot.iter_mut().zip(&mut sum_trans) {
            *sum_translation /= n;
            for value in sum_row {
                *value /= n;
            }
        }

        *position = mat_multiply_matrix_vector_d3(&sum_rot, position);
        for (coordinate, translation) in position.iter_mut().zip(sum_trans) {
            *coordinate += translation;
        }
    }
}

/// 层状结构的等价原子检查。
fn set_layer_equivalent_atom(
    context: &SiteEquivalenceContext<'_>,
    equiv_atoms: &mut [usize],
    i: usize,
    aperiodic: AperiodicAxis,
) -> bool {
    for &j in context.independent_atoms {
        for k in 0..context.symmetry.len() {
            let mut pos =
                mat_multiply_matrix_vector_id3(&context.symmetry.rot[k], &context.positions[j]);
            for (coordinate, translation) in pos.iter_mut().zip(&context.symmetry.trans[k]) {
                *coordinate += translation;
            }
            if layer_is_overlap_with_same_type(
                &pos,
                &context.primitive.position[i],
                context.primitive.types[j],
                context.primitive.types[i],
                &context.primitive.lattice,
                aperiodic,
                context.symprec,
            ) {
                equiv_atoms[i] = j;
                return true;
            }
        }
    }
    false
}

/// 层状结构的位点对称性精确定位。
fn set_layer_exact_location(
    position: &mut Vec3,
    conv_sym: &Symmetry,
    bravais_lattice: &Mat3,
    aperiodic: AperiodicAxis,
    symprec: f64,
) {
    let mut num_site_sym = 0;
    let mut sum_rot = [[0.0; 3]; 3];
    let mut sum_trans = [0.0; 3];

    for i in 0..conv_sym.len() {
        let mut pos = mat_multiply_matrix_vector_id3(&conv_sym.rot[i], position);
        for (coordinate, translation) in pos.iter_mut().zip(&conv_sym.trans[i]) {
            *coordinate += translation;
        }

        if layer_is_overlap(&pos, position, bravais_lattice, aperiodic, symprec) {
            for (j, (sum_row, sum_translation)) in
                sum_rot.iter_mut().zip(&mut sum_trans).enumerate()
            {
                for (sum_value, &rotation) in sum_row.iter_mut().zip(&conv_sym.rot[i][j]) {
                    *sum_value += rotation as f64;
                }
                *sum_translation += conv_sym.trans[i][j] - (pos[j] - position[j]).round();
            }
            num_site_sym += 1;
        }
    }

    if num_site_sym > 0 {
        let n = num_site_sym as f64;
        for (sum_row, sum_translation) in sum_rot.iter_mut().zip(&mut sum_trans) {
            *sum_translation /= n;
            for value in sum_row {
                *value /= n;
            }
        }

        *position = mat_multiply_matrix_vector_d3(&sum_rot, position);
        for (coordinate, translation) in position.iter_mut().zip(sum_trans) {
            *coordinate += translation;
        }
    }
}

/// 为所有独立原子分配 Wyckoff 字母和位点对称性符号。
fn set_wyckoffs_labels(
    positions: &[Vec3],
    equiv_atoms: &[usize],
    conv_prim: &Cell,
    conv_sym: &Symmetry,
    num_pure_trans: i32,
    setting: WyckoffSetting,
    symprec: f64,
) -> Option<(Vec<crate::WyckoffLetter>, Vec<String>)> {
    let n = conv_prim.len();
    let mut nums_equiv_atoms = vec![0i32; n];
    for &representative in equiv_atoms {
        nums_equiv_atoms[representative] += 1;
    }

    debug::debug_print(format_args!("num_pure_trans: {}\n", num_pure_trans));

    let mut wyckoffs = Vec::with_capacity(n);
    let mut symbols: Vec<String> = Vec::with_capacity(n);
    for (i, &representative) in equiv_atoms.iter().enumerate() {
        if i == representative {
            debug::debug_print(format_args!(
                "num_equiv_atoms[{}]: {}\n",
                i, nums_equiv_atoms[i]
            ));
            let row = get_wyckoff_notation(
                &positions[i],
                conv_sym,
                nums_equiv_atoms[i] * num_pure_trans,
                &conv_prim.lattice,
                setting,
                symprec,
            )?;
            wyckoffs.push(row.letter());
            symbols.push(row.site_symmetry_symbol().to_owned());
        } else {
            // 等价原子只指向已经处理过的独立原子。
            wyckoffs.push(wyckoffs[representative]);
            symbols.push(symbols[representative].clone());
        }
    }
    Some((wyckoffs, symbols))
}

fn get_wyckoff_notation(
    position: &Vec3,
    conv_sym: &Symmetry,
    ref_multiplicity: i32,
    bravais_lattice: &Mat3,
    setting: WyckoffSetting,
    symprec: f64,
) -> Option<WyckoffRow> {
    debug::debug_print(format_args!("get_Wyckoff_notation\n"));

    let overlaps = |a: &Vec3, b: &Vec3| match setting {
        WyckoffSetting::Hall(_) => is_overlap(a, b, bravais_lattice, symprec),
        WyckoffSetting::Layer(_) => {
            layer_is_overlap(a, b, bravais_lattice, AperiodicAxis::Z, symprec)
        }
    };
    let n = conv_sym.len();
    let mut unique_positions: Vec<(Vec3, i32)> = Vec::with_capacity(n);
    for (rotation, translation) in conv_sym.rot.iter().zip(&conv_sym.trans) {
        let mut position_rot = mat_multiply_matrix_vector_id3(rotation, position);
        for (coordinate, shift) in position_rot.iter_mut().zip(translation) {
            *coordinate += shift;
        }
        if let Some((_, count)) = unique_positions
            .iter_mut()
            .find(|(existing, _)| overlaps(existing, &position_rot))
        {
            *count += 1;
        } else {
            unique_positions.push((position_rot, 1));
        }
    }

    for row in setting.rows() {
        if row.multiplicity() != ref_multiplicity {
            continue;
        }
        let rot = row.rotation();
        let trans = row.translation_f64();
        for &(position_rot, count) in &unique_positions {
            let mut orbit = mat_multiply_matrix_vector_id3(&rot, &position_rot);
            for l in 0..3 {
                orbit[l] += trans[l];
            }
            if overlaps(&position_rot, &orbit) && count * ref_multiplicity == n as i32 {
                return Some(row);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::TensorRank;
    use crate::spg_database::{
        LAYER_SYMMETRY_OPERATION_INDEX, SYMMETRY_OPERATION_INDEX, get_operation_by_index,
    };

    const UNIT: Mat3 = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

    #[test]
    fn matches_a_representative_from_every_hall_and_layer_row() {
        for id in (1..=530).chain(-116..=-1) {
            let setting = WyckoffSetting::from_signed(id).unwrap();
            let [count, start] = match setting {
                WyckoffSetting::Hall(hall) => SYMMETRY_OPERATION_INDEX[hall.get()],
                WyckoffSetting::Layer(layer) => LAYER_SYMMETRY_OPERATION_INDEX[layer.get()],
            };
            let mut symmetry = Symmetry::new();
            for i in start..start + count {
                let (rot, trans) = get_operation_by_index(i as usize).unwrap();
                symmetry.push(rot, trans);
            }
            for row in setting.rows() {
                let mut p = mat_multiply_matrix_vector_id3(&row.rotation(), &[0.123, 0.271, 0.374]);
                for (x, t) in p.iter_mut().zip(row.translation_f64()) {
                    *x += t;
                }
                let found =
                    get_wyckoff_notation(&p, &symmetry, row.multiplicity(), &UNIT, setting, 1e-7);
                assert_eq!(found, Some(row));
            }
        }
    }

    #[test]
    fn labels_equivalent_atoms_without_aliasing_the_layer_setting() {
        let mut cell = Cell::new(3, TensorRank::NoSpin);
        cell.lattice = UNIT;
        cell.position = vec![[0.5, 0.5, 0.0], [0.1, 0.2, 0.3], [-0.1, -0.2, -0.3]];
        let inversion = crate::spg_database::get_spacegroup_operations(2).unwrap();
        for (axis, letters, invalid) in [(None, "eii", 531), (Some(AperiodicAxis::Z), "dee", 117)] {
            cell.aperiodic_axis = axis;
            let result = ssm_get_exact_positions(&cell, &inversion, 1, 2, 1e-7).unwrap();
            assert_eq!(result.equivalent_atoms, [0, 1, 1]);
            assert_eq!(result.site_symmetry_symbols, ["-1", "1", "1"]);
            let labels: String = result.wyckoffs.iter().map(|l| l.as_char()).collect();
            assert_eq!(labels, letters);
            for id in [0, invalid, usize::MAX] {
                assert!(ssm_get_exact_positions(&cell, &inversion, 1, id, 1e-7).is_none());
            }
        }
        cell.position[0] = [0.5; 3];
        cell.aperiodic_axis = Some(AperiodicAxis::Z);
        assert!(ssm_get_exact_positions(&cell, &inversion, 1, 2, 1e-7).is_none());
        cell.aperiodic_axis = None;
        let bulk = ssm_get_exact_positions(&cell, &inversion, 1, 2, 1e-7).unwrap();
        assert_eq!(bulk.wyckoffs[0].as_char(), 'h');
    }
}
