//! 晶胞结构体和相关操作。
//!
//! [`Cell`] 是晶体结构的核心表示，包含晶格矢量、原子位置和类型。
//! 晶格矩阵采用 [`Mat3`] 的 `lattice[cart][vec]` 布局——
//! 行=笛卡尔分量 (x,y,z)，列=晶格矢量 (a,b,c)。
//! 详见 [`mathfunc`](crate::mathfunc) 模块文档。

use crate::SymError;
use crate::debug;
use crate::mathfunc::{
    Mat3, Vec3, mat_cast_matrix_3d_to_3i_checked, mat_dabs, mat_dmod1, mat_get_determinant_d3,
    mat_get_determinant_i3_wide, mat_inverse_matrix_d3, mat_multiply_matrix_d3,
    mat_multiply_matrix_vector_d3, mat_multiply_matrix_vector_id3, mat_nint, mat_norm_squared_d3,
};

const INCREASE_RATE: f64 = 2.0;
const REDUCE_RATE: f64 = 0.95;
const NUM_ATTEMPT: i32 = 100;

/// 磁性张量类型
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum TensorRank {
    NoSpin = -1, // 对应 C 中的 NOSPIN
    Collinear = 0,
    NonCollinear = 1,
}

/// 层状结构的非周期轴。
///
/// `None` 表示三维完全周期性，`Some(AperiodicAxis)` 表示该方向无周期。
/// 例如 `Some(X)` 表示只有 YZ 面内周期，X 方向非周期。
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AperiodicAxis {
    /// X 轴非周期；YZ 面内周期
    X,
    /// Y 轴非周期；ZX 面内周期
    Y,
    /// Z 轴非周期；XY 面内周期
    Z,
}

impl AperiodicAxis {
    /// 返回两个周期轴的索引。
    pub fn periodic_indices(self) -> [usize; 2] {
        match self {
            AperiodicAxis::X => [1, 2],
            AperiodicAxis::Y => [0, 2],
            AperiodicAxis::Z => [0, 1],
        }
    }

    /// 格子秩（层状结构始终为 2）。
    pub fn lattice_rank(self) -> usize {
        2
    }

    /// 非周期轴的索引 (0, 1, 2)。
    pub fn axis_index(self) -> usize {
        match self {
            AperiodicAxis::X => 0,
            AperiodicAxis::Y => 1,
            AperiodicAxis::Z => 2,
        }
    }
}

/// 晶胞结构体。
///
/// `lattice` 采用 `[cart][vec]` 布局：`lattice[i][j]` = 第 i 个笛卡尔分量在第 j 个晶格矢量上的投影。
/// `position` 以分数坐标存储（相对于晶格矢量）。
///
/// 对应 C 中的 `Cell` 结构体。
#[derive(Clone, Debug)]
pub struct Cell {
    /// 3x3 晶格矩阵，布局 `[cart][vec]`（行=笛卡尔, 列=晶格矢量）
    pub lattice: Mat3,
    /// 原子类型（原子序数）
    pub types: Vec<i32>,
    /// 原子位置（分数坐标，相对于 lattice 矢量）
    pub position: Vec<Vec3>,
    /// 磁性张量（扁平化存储：Collinear 为 size，NonCollinear 为 size*3）
    pub tensors: Vec<f64>,
    /// 磁性张量秩
    pub tensor_rank: TensorRank,
    /// 非周期轴：None=三维周期, Some(X/Y/Z)=对应轴非周期
    pub aperiodic_axis: Option<AperiodicAxis>,
}

impl Cell {
    /// 创建一个新的 Cell
    /// 对应 C: cel_alloc_cell
    pub fn new(size: usize, tensor_rank: TensorRank) -> Self {
        let tensors_size = match tensor_rank {
            TensorRank::NoSpin => 0,
            TensorRank::Collinear => size,
            TensorRank::NonCollinear => size * 3,
        };

        Cell {
            lattice: [[0.0; 3]; 3],
            types: vec![0; size],
            position: vec![[0.0; 3]; size],
            tensors: vec![0.0; tensors_size],
            tensor_rank,
            aperiodic_axis: None,
        }
    }

    /// 原子数量。
    pub fn len(&self) -> usize {
        self.types.len()
    }

    /// 是否为空。
    pub fn is_empty(&self) -> bool {
        self.types.is_empty()
    }

    /// 设置 Cell 数据。
    ///
    /// `position` 与 `types` 的长度必须都等于当前 Cell 的原子数。
    ///
    /// # Errors
    /// 长度不匹配时返回 [`SymError::InvalidInput`]。
    pub fn set_cell(
        &mut self,
        lattice: &Mat3,
        position: &[Vec3],
        types: &[i32],
    ) -> Result<(), SymError> {
        self.set_layer_cell(lattice, position, types, None)
    }

    /// 设置层状 Cell 数据。
    ///
    /// # Errors
    /// `position` 与 `types` 的长度不匹配时返回 [`SymError::InvalidInput`]。
    pub fn set_layer_cell(
        &mut self,
        lattice: &Mat3,
        position: &[Vec3],
        types: &[i32],
        aperiodic_axis: Option<AperiodicAxis>,
    ) -> Result<(), SymError> {
        self.validate_input_lengths(position, types)?;
        if lattice
            .iter()
            .chain(position)
            .flatten()
            .any(|x| !x.is_finite())
        {
            return Err(SymError::InvalidInput);
        }
        self.lattice = *lattice;
        for (dst, &src) in self.position.iter_mut().zip(position) {
            for (j, component) in dst.iter_mut().enumerate() {
                if aperiodic_axis.is_none_or(|ap| j != ap.axis_index()) {
                    *component = src[j] - src[j].round();
                } else {
                    *component = src[j];
                }
            }
        }
        self.types.copy_from_slice(types);
        self.aperiodic_axis = aperiodic_axis;
        Ok(())
    }

    /// 设置带张量的 Cell 数据（三维周期晶胞）。
    ///
    /// # Errors
    /// 位置/类型长度不匹配，或 `tensors` 长度不等于当前张量秩要求的长度
    /// （NoSpin 为 0，Collinear 为原子数，NonCollinear 为原子数 × 3）时
    /// 返回 [`SymError::InvalidInput`]。
    pub fn set_cell_with_tensors(
        &mut self,
        lattice: &Mat3,
        position: &[Vec3],
        types: &[i32],
        tensors: &[f64],
    ) -> Result<(), SymError> {
        self.validate_input_lengths(position, types)?;
        if tensors.len() != self.expected_tensor_len() || tensors.iter().any(|x| !x.is_finite()) {
            return Err(SymError::InvalidInput);
        }
        self.set_cell(lattice, position, types)?;
        self.tensors.copy_from_slice(tensors);
        Ok(())
    }

    /// 只更新磁性张量，不触碰晶格、位置和类型。
    ///
    /// # Errors
    /// `tensors` 长度不等于当前张量秩要求的长度时返回
    /// [`SymError::InvalidInput`]。
    pub fn set_tensors(&mut self, tensors: &[f64]) -> Result<(), SymError> {
        self.validate_receiver()?;
        if tensors.len() != self.expected_tensor_len() || tensors.iter().any(|x| !x.is_finite()) {
            return Err(SymError::InvalidInput);
        }
        self.tensors.copy_from_slice(tensors);
        Ok(())
    }

    fn validate_input_lengths(&self, position: &[Vec3], types: &[i32]) -> Result<(), SymError> {
        self.validate_receiver()?;
        if position.len() != self.len() || types.len() != self.len() {
            return Err(SymError::InvalidInput);
        }
        Ok(())
    }

    pub(crate) fn validate_search(&self, symprec: f64, angle: f64) -> Result<(), SymError> {
        self.validate_receiver()?;
        let volume = mat_get_determinant_d3(&self.lattice);
        if self.is_empty()
            || !volume.is_normal()
            || !symprec.is_finite()
            || symprec <= 0.0
            || !angle.is_finite()
            || self
                .position
                .iter()
                .flatten()
                .chain(&self.tensors)
                .any(|x| !x.is_finite())
        {
            return Err(SymError::InvalidInput);
        }
        Ok(())
    }

    fn validate_receiver(&self) -> Result<(), SymError> {
        if self.position.len() != self.types.len() {
            return Err(SymError::InvalidInput);
        }
        if self.tensors.len() != self.expected_tensor_len() {
            return Err(SymError::InvalidInput);
        }
        Ok(())
    }

    fn expected_tensor_len(&self) -> usize {
        match self.tensor_rank {
            TensorRank::NoSpin => 0,
            TensorRank::Collinear => self.len(),
            TensorRank::NonCollinear => self.len() * 3,
        }
    }
}

/// 检查两个原子位置是否重叠（考虑周期性边界）
/// 对应 C: cel_is_overlap
pub fn is_overlap(a: &Vec3, b: &Vec3, lattice: &Mat3, symprec: f64) -> bool {
    let mut v_diff = [0.0; 3];
    for i in 0..3 {
        v_diff[i] = a[i] - b[i];
        v_diff[i] -= mat_nint(v_diff[i]) as f64;
    }

    let v_diff = mat_multiply_matrix_vector_d3(lattice, &v_diff);
    mat_norm_squared_d3(&v_diff).sqrt() < symprec
}

/// 检查两个相同类型的原子是否重叠
/// 对应 C: cel_is_overlap_with_same_type
pub fn is_overlap_with_same_type(
    a: &Vec3,
    b: &Vec3,
    type_a: i32,
    type_b: i32,
    lattice: &Mat3,
    symprec: f64,
) -> bool {
    if type_a == type_b {
        is_overlap(a, b, lattice, symprec)
    } else {
        false
    }
}

/// 检查 Cell 中是否存在任何重叠原子
/// 对应 C: cel_any_overlap
pub fn any_overlap(cell: &Cell, symprec: f64) -> bool {
    // 使用 rayon 并行化可能在这里收益不大，因为通常 cell.len() 较小，且有早期返回
    for i in 0..cell.len() {
        for j in (i + 1)..cell.len() {
            if is_overlap(&cell.position[i], &cell.position[j], &cell.lattice, symprec) {
                return true;
            }
        }
    }
    false
}

/// 检查 Cell 中是否存在任何相同类型的重叠原子
/// 对应 C: cel_any_overlap_with_same_type
pub fn any_overlap_with_same_type(cell: &Cell, symprec: f64) -> bool {
    for i in 0..cell.len() {
        for j in (i + 1)..cell.len() {
            if is_overlap_with_same_type(
                &cell.position[i],
                &cell.position[j],
                cell.types[i],
                cell.types[j],
                &cell.lattice,
                symprec,
            ) {
                return true;
            }
        }
    }
    false
}

/// 层状结构的重叠检查（仅在两个周期性方向上应用周期性边界）
/// 对应 C: cel_layer_is_overlap
pub fn layer_is_overlap(
    a: &Vec3,
    b: &Vec3,
    lattice: &Mat3,
    aperiodic: AperiodicAxis,
    symprec: f64,
) -> bool {
    let pa = aperiodic.periodic_indices();
    let mut v_diff = [0.0; 3];
    v_diff[0] = a[0] - b[0];
    v_diff[1] = a[1] - b[1];
    v_diff[2] = a[2] - b[2];

    v_diff[pa[0]] -= mat_nint(v_diff[pa[0]]) as f64;
    v_diff[pa[1]] -= mat_nint(v_diff[pa[1]]) as f64;

    let v_diff = mat_multiply_matrix_vector_d3(lattice, &v_diff);
    mat_norm_squared_d3(&v_diff).sqrt() < symprec
}

/// 对应 C: cel_layer_is_overlap_with_same_type
pub fn layer_is_overlap_with_same_type(
    a: &Vec3,
    b: &Vec3,
    type_a: i32,
    type_b: i32,
    lattice: &Mat3,
    aperiodic: AperiodicAxis,
    symprec: f64,
) -> bool {
    if type_a == type_b {
        layer_is_overlap(a, b, lattice, aperiodic, symprec)
    } else {
        false
    }
}

/// 对应 C: cel_layer_any_overlap_with_same_type
pub fn layer_any_overlap_with_same_type(
    cell: &Cell,
    aperiodic: AperiodicAxis,
    symprec: f64,
) -> bool {
    for i in 0..cell.len() {
        for j in (i + 1)..cell.len() {
            if layer_is_overlap_with_same_type(
                &cell.position[i],
                &cell.position[j],
                cell.types[i],
                cell.types[j],
                &cell.lattice,
                aperiodic,
                symprec,
            ) {
                return true;
            }
        }
    }
    false
}

/// 裁剪晶胞 (Trim Cell)
/// 将较大的晶胞 (cell) 投影到较小的晶格 (trimmed_lattice) 上。
/// mapping_table: 输出参数，映射原原子索引到新原子索引
pub fn trim_cell(
    mapping_table: &mut [usize],
    trimmed_lattice: &Mat3,
    cell: &Cell,
    symprec: f64,
) -> Option<Cell> {
    debug::debug_print(format_args!("trim_cell\n"));

    cell.validate_search(symprec, -1.0).ok()?;
    if mapping_table.len() < cell.len() {
        return None;
    }
    let det_cell = mat_get_determinant_d3(&cell.lattice);
    let det_trimmed = mat_get_determinant_d3(trimmed_lattice);
    let ratio = (det_cell / det_trimmed).abs().round();
    if !(1.0..=cell.len() as f64).contains(&ratio) {
        return None;
    }
    let ratio = ratio as usize;
    let inv_trimmed = mat_inverse_matrix_d3(trimmed_lattice, symprec).ok()?;
    let tmp_mat = mat_multiply_matrix_d3(&inv_trimmed, &cell.lattice);
    let tmp_mat_int = mat_cast_matrix_3d_to_3i_checked(&tmp_mat)?;
    if mat_get_determinant_i3_wide(&tmp_mat_int).abs() != ratio as i128 {
        debug::info_print(format_args!(
            "spglib: Determinant of change of basis matrix has to be same as volume ratio.\n"
        ));
        return None;
    }

    // 检查原子数是否能被比率整除
    if !cell.len().is_multiple_of(ratio) {
        debug::info_print(format_args!("spglib: atom number ratio is inconsistent.\n"));
        return None;
    }

    let trimmed_size = cell.len() / ratio;
    let mut trimmed_cell = Cell::new(trimmed_size, cell.tensor_rank);

    // 将原子坐标转换到 trimmed_lattice 坐标系下
    // 对应 C: translate_atoms_in_trimmed_lattice
    let position_vec_dbl = translate_atoms_in_trimmed_lattice(cell, &tmp_mat_int)?;

    // 复制晶格和非周期轴信息
    trimmed_cell.lattice = *trimmed_lattice;
    trimmed_cell.aperiodic_axis = cell.aperiodic_axis;

    // 获取重叠表
    // 对应 C: get_overlap_table
    let overlap_table = get_overlap_table(
        &position_vec_dbl,
        cell.len(),
        &cell.types,
        &trimmed_cell,
        symprec,
    )?;

    // 构建 mapping_table 并设置 trimmed_cell 的类型
    let mut index_atom = 0;
    for i in 0..cell.len() {
        if overlap_table[i] == i {
            mapping_table[i] = index_atom;
            trimmed_cell.types[index_atom] = cell.types[i];
            index_atom += 1;
        } else {
            mapping_table[i] = mapping_table[overlap_table[i]];
        }
    }

    // 计算平均位置和张量
    // 对应 C: set_positions_and_tensors
    set_positions_and_tensors(
        &mut trimmed_cell,
        &position_vec_dbl,
        cell.tensor_rank,
        &cell.tensors,
        mapping_table,
        &overlap_table,
    );

    Some(trimmed_cell)
}

/// 平均重叠原子的位置和张量
/// 对应 C: set_positions_and_tensors
fn set_positions_and_tensors(
    trimmed_cell: &mut Cell,
    position: &[Vec3],
    tensor_rank: TensorRank,
    tensors: &[f64],
    mapping_table: &[usize],
    overlap_table: &[usize],
) {
    // 初始化位置和张量为 0
    for i in 0..trimmed_cell.len() {
        trimmed_cell.position[i] = [0.0; 3];
        match tensor_rank {
            TensorRank::Collinear => trimmed_cell.tensors[i] = 0.0,
            TensorRank::NonCollinear => {
                for j in 0..3 {
                    trimmed_cell.tensors[3 * i + j] = 0.0;
                }
            }
            _ => {}
        }
    }

    // 累加位置
    for i in 0..position.len() {
        let j = mapping_table[i];
        let k = overlap_table[i]; // k 是该组的代表原子索引
        // 边界处理：如果两个重叠原子分别在 0.01 和 0.99，
        // 它们的差值 > 0.5，需要将其中一个移位 1.0 后再求和，以保证平均值正确
        for ((&pi, &pk), target) in position[i]
            .iter()
            .zip(&position[k])
            .zip(&mut trimmed_cell.position[j])
        {
            if mat_dabs(pk - pi) > 0.5 {
                *target += if pi < pk { pi + 1.0 } else { pi - 1.0 };
            } else {
                *target += pi;
            }
        }
    }

    // 累加张量
    for i in 0..position.len() {
        let atom_idx = mapping_table[i];
        match tensor_rank {
            TensorRank::Collinear => {
                trimmed_cell.tensors[atom_idx] += tensors[i];
            }
            TensorRank::NonCollinear => {
                for j in 0..3 {
                    trimmed_cell.tensors[3 * atom_idx + j] += tensors[3 * i + j];
                }
            }
            _ => {}
        }
    }

    // 计算平均值
    let multi = (position.len() / trimmed_cell.len()) as f64;
    for i in 0..trimmed_cell.len() {
        for j in 0..3 {
            trimmed_cell.position[i][j] /= multi;
            if trimmed_cell
                .aperiodic_axis
                .is_none_or(|ap| j != ap.axis_index())
            {
                trimmed_cell.position[i][j] = mat_dmod1(trimmed_cell.position[i][j]);
            }
        }

        match tensor_rank {
            TensorRank::Collinear => {
                trimmed_cell.tensors[i] /= multi;
            }
            TensorRank::NonCollinear => {
                for j in 0..3 {
                    trimmed_cell.tensors[3 * i + j] /= multi;
                }
            }
            _ => {}
        }
    }
}

/// 将原子转换到 trimmed lattice 坐标系
/// 对应 C: translate_atoms_in_trimmed_lattice
fn translate_atoms_in_trimmed_lattice(cell: &Cell, tmat_p_i: &[[i32; 3]; 3]) -> Option<Vec<Vec3>> {
    let mut position = vec![[0.0; 3]; cell.len()];

    for (i, pos) in position.iter_mut().enumerate() {
        // 假设 mat_multiply_matrix_vector_id3 返回计算后的向量
        *pos = mat_multiply_matrix_vector_id3(tmat_p_i, &cell.position[i]);
        for (j, component) in pos.iter_mut().enumerate() {
            if cell.aperiodic_axis.is_none_or(|ap| j != ap.axis_index()) {
                *component = mat_dmod1(*component);
            }
        }
    }
    Some(position)
}

/// 获取重叠表，包含自适应容差调整逻辑
/// 对应 C: get_overlap_table
fn get_overlap_table(
    position: &[Vec3],
    cell_size: usize,
    cell_types: &[i32],
    trimmed_cell: &Cell,
    symprec: f64,
) -> Option<Vec<usize>> {
    let lattice_rank = match trimmed_cell.aperiodic_axis {
        Some(ap) => ap.lattice_rank(), // 2
        None => 3,
    };

    let mut trim_tolerance = symprec;
    let ratio = cell_size / trimmed_cell.len();
    // 预分配内存，避免在循环中重复分配
    let mut overlap_table = vec![0; cell_size];

    // 尝试循环，对应 C 代码中的 goto cont 逻辑
    for attempt in 0..NUM_ATTEMPT {
        // 初始化 overlap_table
        for i in 0..cell_size {
            overlap_table[i] = i;
            for j in 0..cell_size {
                if cell_types[i] == cell_types[j] {
                    let is_overlap = if lattice_rank == 3 {
                        is_overlap(
                            &position[i],
                            &position[j],
                            &trimmed_cell.lattice,
                            trim_tolerance,
                        )
                    } else {
                        layer_is_overlap(
                            &position[i],
                            &position[j],
                            &trimmed_cell.lattice,
                            trimmed_cell.aperiodic_axis?,
                            trim_tolerance,
                        )
                    };

                    if is_overlap && overlap_table[j] == j {
                        overlap_table[i] = j;
                        break;
                    }
                }
            }
        }

        // 检查重叠数量是否符合预期
        let mut success = true;
        let mut should_increase = false;
        let mut should_reduce = false;

        for i in 0..cell_size {
            if overlap_table[i] != i {
                continue;
            }

            let num_overlap = overlap_table.iter().filter(|&&mapped| mapped == i).count();

            if num_overlap == ratio {
                continue;
            }

            // 如果任何一组的重叠数不符合比率，标记失败并决定调整方向
            if num_overlap < ratio {
                should_increase = true;
                success = false;
                break; // 对应 C 的 goto cont
            }
            if num_overlap > ratio {
                should_reduce = true;
                success = false;
                break; // 对应 C 的 goto cont
            }
        }

        if success {
            return Some(overlap_table);
        }

        // 调整容差并重试
        if should_increase {
            trim_tolerance *= INCREASE_RATE;
            debug::debug_print(format_args!(
                "spglib: Increase tolerance to {}\n",
                trim_tolerance
            ));
        } else if should_reduce {
            trim_tolerance *= REDUCE_RATE;
            debug::debug_print(format_args!(
                "spglib: Reduce tolerance to {} ({})\n",
                trim_tolerance, attempt
            ));
        }
    }

    debug::info_print(format_args!("spglib: Could not trim cell well\n"));
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cell_creation() {
        let cell = Cell::new(2, TensorRank::NoSpin);
        assert_eq!(cell.len(), 2);
        assert_eq!(cell.tensors.len(), 0);

        let cell_col = Cell::new(2, TensorRank::Collinear);
        assert_eq!(cell_col.tensors.len(), 2);
    }

    #[test]
    fn set_cell_rejects_length_mismatches_without_partial_writes() {
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut cell = Cell::new(2, TensorRank::NoSpin);
        let empty_snapshot = cell.clone();

        assert!(matches!(
            cell.set_cell(&lattice, &[[0.0; 3]], &[1, 1]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            cell.set_cell(&lattice, &[[0.0; 3]; 2], &[1]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            cell.set_layer_cell(&lattice, &[[0.0; 3]], &[1, 1], Some(AperiodicAxis::Z)),
            Err(SymError::InvalidInput)
        ));
        assert_eq!(cell.lattice, empty_snapshot.lattice);
        assert_eq!(cell.position, empty_snapshot.position);
        assert_eq!(cell.types, empty_snapshot.types);
        assert_eq!(cell.tensors, empty_snapshot.tensors);
        assert_eq!(cell.tensor_rank, empty_snapshot.tensor_rank);
        assert_eq!(cell.aperiodic_axis, empty_snapshot.aperiodic_axis);

        let positions = [[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]];
        let other_lattice = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let other_positions = [[0.8, 0.8, 0.8], [0.9, 0.9, 0.9]];
        let mut magnetic = Cell::new(2, TensorRank::NonCollinear);
        magnetic
            .set_cell_with_tensors(&lattice, &positions, &[1, 1], &[0.5; 6])
            .unwrap();
        let snapshot = magnetic.clone();

        assert!(matches!(
            magnetic.set_cell_with_tensors(&other_lattice, &other_positions, &[6, 6], &[0.0; 5]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            magnetic.set_cell_with_tensors(&lattice, &[[0.0; 3]], &[1], &[0.0; 3]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            magnetic.set_tensors(&[0.0; 5]),
            Err(SymError::InvalidInput)
        ));
        assert_eq!(magnetic.lattice, snapshot.lattice);
        assert_eq!(magnetic.position, snapshot.position);
        assert_eq!(magnetic.types, snapshot.types);
        assert_eq!(magnetic.tensors, snapshot.tensors);
        assert_eq!(magnetic.tensor_rank, snapshot.tensor_rank);
        assert_eq!(magnetic.aperiodic_axis, snapshot.aperiodic_axis);

        magnetic.set_tensors(&[0.25; 6]).unwrap();
        assert_eq!(magnetic.tensors, vec![0.25; 6]);
    }

    #[test]
    fn set_cell_rejects_cells_whose_public_fields_were_resized() {
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

        let mut cell = Cell::new(2, TensorRank::NoSpin);
        cell.position.pop();
        assert!(matches!(
            cell.set_cell(&lattice, &[[0.0; 3]; 1], &[1]),
            Err(SymError::InvalidInput)
        ));

        let mut magnetic = Cell::new(2, TensorRank::NonCollinear);
        magnetic.tensors.clear();
        assert!(matches!(
            magnetic.set_tensors(&[0.0; 6]),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn periodic_setters_clear_aperiodic_axis() {
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut cell = Cell::new(1, TensorRank::NoSpin);
        cell.set_layer_cell(&lattice, &[[0.0; 3]], &[1], Some(AperiodicAxis::Z))
            .unwrap();
        assert_eq!(cell.aperiodic_axis, Some(AperiodicAxis::Z));
        cell.set_cell(&lattice, &[[0.0; 3]], &[1]).unwrap();
        assert_eq!(cell.aperiodic_axis, None);
    }

    #[test]
    fn test_overlap() {
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let a = [0.1, 0.1, 0.1];
        let b = [0.100000001, 0.1, 0.1];
        let c = [0.5, 0.5, 0.5];

        assert!(is_overlap(&a, &b, &lattice, 1e-5));
        assert!(!is_overlap(&a, &c, &lattice, 1e-5));

        // Periodic boundary
        let d = [1.1, 0.1, 0.1];
        assert!(is_overlap(&a, &d, &lattice, 1e-5));
    }

    #[test]
    fn test_trim_cell_simple() {
        // 构造一个 2x1x1 的超胞
        // Primitive: a=1, b=1, c=1. Atom at (0,0,0)
        // Supercell: a'=2, b'=1, c'=1. Atoms at (0,0,0) and (0.5, 0, 0)

        let trimmed_lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let super_lattice = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

        let mut cell = Cell::new(2, TensorRank::NoSpin);
        let positions = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]];
        let types = [1, 1];
        cell.set_cell(&super_lattice, &positions, &types).unwrap();

        let mut mapping_table = vec![0; 2];
        let trimmed = trim_cell(&mut mapping_table, &trimmed_lattice, &cell, 1e-5);

        assert!(trimmed.is_some());
        let t = trimmed.unwrap();
        assert_eq!(t.len(), 1);
        assert!((t.position[0][0] - 0.0).abs() < 1e-5);

        // Check mapping: both atoms map to 0
        assert_eq!(mapping_table[0], 0);
        assert_eq!(mapping_table[1], 0);
    }
}
