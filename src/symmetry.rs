//! 对称操作检测。
//!
//! 在给定精度下寻找晶胞的所有对称操作（旋转 + 平移）。
//! 核心函数 [`get_operation`] 返回包含旋转矩阵（i32）和平移向量（f64）的 [`Symmetry`] 结构体。

use crate::SymError;
use crate::cell::{
    AperiodicAxis, Cell, is_overlap_with_same_type, layer_is_overlap_with_same_type,
};
use crate::debug;
use crate::delaunay::{delaunay_reduce, layer_delaunay_reduce};
use crate::mathfunc::{
    Mat3, Mat3I, Vec3, mat_cast_matrix_3d_to_3i_checked, mat_cast_matrix_3i_to_3d,
    mat_check_identity_matrix_i3, mat_dabs, mat_dmod1, mat_get_determinant_d3,
    mat_get_determinant_i3, mat_get_determinant_i3_wide, mat_get_metric, mat_get_similar_matrix_d3,
    mat_inverse_matrix_d3, mat_is_int_matrix, mat_multiply_matrix_d3, mat_multiply_matrix_di3,
    mat_multiply_matrix_vector_di3, mat_multiply_matrix_vector_id3, mat_norm_squared_d3,
};
use crate::overlap::OverlapChecker;
use std::f64::consts::PI;

// 常量定义
const ANGLE_REDUCE_RATE: f64 = 0.95;
const SIN_DTHETA2_CUTOFF: f64 = 1e-12;
const NUM_ATTEMPT: i32 = 100;

// 相对轴向量，用于生成所有可能的晶格基矢量变换矩阵 (3x3x3 - 1 = 26 个方向)
static RELATIVE_AXES: [[i32; 3]; 26] = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    [-1, 0, 0],
    [0, -1, 0],
    [0, 0, -1],
    [0, 1, 1],
    [1, 0, 1],
    [1, 1, 0],
    [0, -1, -1],
    [-1, 0, -1],
    [-1, -1, 0],
    [0, 1, -1],
    [-1, 0, 1],
    [1, -1, 0],
    [0, -1, 1],
    [1, 0, -1],
    [-1, 1, 0],
    [1, 1, 1],
    [-1, -1, -1],
    [-1, 1, 1],
    [1, -1, 1],
    [1, 1, -1],
    [1, -1, -1],
    [-1, 1, -1],
    [-1, -1, 1],
];

static IDENTITY: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// 对称操作集合。
///
/// 包含 `size` 个对称操作 `(W, w)`，其中 W 是 3x3 整数旋转矩阵，
/// w 是分数平移向量。对原子坐标 x，操作后为 `W*x + w`。
#[derive(Clone, Debug, Default)]
pub struct Symmetry {
    /// 旋转矩阵列表（每个为 3x3 i32 矩阵）
    pub rot: Vec<Mat3I>,
    /// 平移向量列表（分数坐标）
    pub trans: Vec<Vec3>,
}

impl Symmetry {
    /// 创建一个空操作集合。
    pub fn new() -> Self {
        Symmetry {
            rot: Vec::new(),
            trans: Vec::new(),
        }
    }

    /// 预分配 `capacity` 个操作，不写入占位数据。
    pub fn with_capacity(capacity: usize) -> Self {
        Symmetry {
            rot: Vec::with_capacity(capacity),
            trans: Vec::with_capacity(capacity),
        }
    }

    /// 追加一个操作 `{R|t}`。
    pub fn push(&mut self, rot: Mat3I, trans: Vec3) {
        self.rot.push(rot);
        self.trans.push(trans);
    }

    /// 对称操作数量。
    pub fn len(&self) -> usize {
        self.rot.len()
    }

    /// 是否为空。
    pub fn is_empty(&self) -> bool {
        self.rot.is_empty()
    }
}

/// 点群对称性结构体
#[derive(Clone, Debug, Default)]
pub struct PointSymmetry {
    pub rot: Vec<Mat3I>,
}

impl PointSymmetry {
    /// 创建一个空点群。
    pub fn new() -> Self {
        PointSymmetry { rot: Vec::new() }
    }

    /// 预分配 `capacity` 个点操作，不写入占位数据。
    pub fn with_capacity(capacity: usize) -> Self {
        PointSymmetry {
            rot: Vec::with_capacity(capacity),
        }
    }

    /// 追加一个点操作。
    pub fn push(&mut self, rot: Mat3I) {
        self.rot.push(rot);
    }

    /// 点操作数量。
    pub fn len(&self) -> usize {
        self.rot.len()
    }

    /// 是否为空。
    pub fn is_empty(&self) -> bool {
        self.rot.is_empty()
    }
}

/// 磁性对称操作结构体
#[derive(Clone, Debug, Default)]
pub struct MagneticSymmetry {
    pub rot: Vec<Mat3I>,
    pub trans: Vec<Vec3>,
    pub timerev: Vec<bool>,
}

impl MagneticSymmetry {
    /// 创建一个空磁操作集合。
    pub fn new() -> Self {
        MagneticSymmetry {
            rot: Vec::new(),
            trans: Vec::new(),
            timerev: Vec::new(),
        }
    }

    /// 预分配 `capacity` 个磁操作，不写入占位数据。
    pub fn with_capacity(capacity: usize) -> Self {
        MagneticSymmetry {
            rot: Vec::with_capacity(capacity),
            trans: Vec::with_capacity(capacity),
            timerev: Vec::with_capacity(capacity),
        }
    }

    /// 追加一个磁操作 `{R|t}[θ]`。
    pub fn push(&mut self, rot: Mat3I, trans: Vec3, timerev: bool) {
        self.rot.push(rot);
        self.trans.push(trans);
        self.timerev.push(timerev);
    }

    /// 磁操作数量。
    pub fn len(&self) -> usize {
        self.rot.len()
    }

    /// 是否为空。
    pub fn is_empty(&self) -> bool {
        self.rot.is_empty()
    }
}

// --- Public API ---

/// 获取晶胞的对称操作
pub fn get_operation(
    primitive: &Cell,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Symmetry, SymError> {
    debug::debug_print(format_args!("get_operations:\n"));
    get_operations(primitive, symprec, angle_tolerance)
}

/// 约化对称操作
pub fn reduce_operation(
    primitive: &Cell,
    symmetry: &Symmetry,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Symmetry, SymError> {
    reduce_operations(primitive, symmetry, symprec, angle_tolerance, false)
        .ok_or(SymError::SymmetryOperationSearchFailed)
}

/// 获取纯平移操作
pub fn get_pure_translation(cell: &Cell, symprec: f64) -> Result<Vec<Vec3>, SymError> {
    debug::debug_print(format_args!(
        "get_pure_translation (tolerance = {}):\n",
        symprec
    ));

    let pure_trans = if cell.aperiodic_axis.is_none() {
        get_translation(&IDENTITY, cell, symprec, true)
    } else {
        get_layer_translation(&IDENTITY, cell, symprec, true)
    };

    if let Some(ref pt) = pure_trans {
        let multi = pt.len();
        // 检查原子数是否是平移重数的整数倍
        if (cell.len() / multi) * multi == cell.len() {
            debug::debug_print(format_args!(
                "spglib: get_pure_translation: pure_trans->size = {}\n",
                multi
            ));
        } else {
            debug::warning_print(format_args!(
                "spglib: Finding pure translation failed.\n        cell->size {}, multi {}\n",
                cell.len(),
                multi
            ));
        }
    } else {
        debug::debug_print(format_args!("spglib: get_translation failed.\n"));
    }

    pure_trans.ok_or(SymError::SymmetryOperationSearchFailed)
}

/// 约化纯平移操作
pub fn reduce_pure_translation(
    cell: &Cell,
    pure_trans: &[Vec3],
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Vec<Vec3>, SymError> {
    let multi = pure_trans.len();
    let mut symmetry = Symmetry::with_capacity(multi);
    for &pure_translation in pure_trans {
        symmetry.push(IDENTITY, pure_translation);
    }

    let symmetry_reduced = reduce_operations(cell, &symmetry, symprec, angle_tolerance, true)
        .ok_or(SymError::SymmetryOperationSearchFailed)?;

    Ok(symmetry_reduced.trans)
}

// --- Internal Functions ---

fn get_operations(
    primitive: &Cell,
    symprec: f64,
    angle_symprec: f64,
) -> Result<Symmetry, SymError> {
    debug::debug_print(format_args!("get_operations:\n"));

    let lattice_sym = get_lattice_symmetry(primitive, symprec, angle_symprec);
    if lattice_sym.is_empty() {
        return Err(SymError::SymmetryOperationSearchFailed);
    }

    get_space_group_operations(&lattice_sym, primitive, symprec)
        .ok_or(SymError::SymmetryOperationSearchFailed)
}

fn reduce_operations(
    primitive: &Cell,
    symmetry: &Symmetry,
    symprec: f64,
    angle_symprec: f64,
    is_pure_trans: bool,
) -> Option<Symmetry> {
    debug::debug_print(format_args!("reduce_operation:\n"));

    let point_symmetry = if is_pure_trans {
        let mut ps = PointSymmetry::with_capacity(1);
        ps.push(IDENTITY);
        ps
    } else {
        let ps = get_lattice_symmetry(primitive, symprec, angle_symprec);
        if ps.is_empty() {
            return None;
        }
        ps
    };

    let mut rot_list = Vec::new();
    let mut trans_list = Vec::new();
    let mut checker = OverlapChecker::new(primitive)?;

    for rot in &point_symmetry.rot {
        for j in 0..symmetry.len() {
            if mat_check_identity_matrix_i3(rot, &symmetry.rot[j])
                && check_overlap_all_atoms(
                    &mut checker,
                    &symmetry.trans[j],
                    &symmetry.rot[j],
                    primitive,
                    symprec,
                    false,
                ) == Ok(true)
            {
                rot_list.push(symmetry.rot[j]);
                trans_list.push(symmetry.trans[j]);
            }
        }
    }

    let sym_reduced = Symmetry {
        rot: rot_list,
        trans: trans_list,
    };

    Some(sym_reduced)
}

fn get_translation(rot: &Mat3I, cell: &Cell, symprec: f64, is_identity: bool) -> Option<Vec<Vec3>> {
    debug::debug_print(format_args!("get_translation (tolerance = {}):\n", symprec));
    let mut checker = OverlapChecker::new(cell)?;
    get_translation_with_checker(rot, cell, &mut checker, symprec, is_identity)
}

fn get_translation_with_checker(
    rot: &Mat3I,
    cell: &Cell,
    checker: &mut OverlapChecker,
    symprec: f64,
    is_identity: bool,
) -> Option<Vec<Vec3>> {
    debug::debug_print(format_args!("get_translation (tolerance = {}):\n", symprec));

    let Some(min_atom_index) = get_index_with_least_atoms(cell) else {
        debug::debug_print(format_args!("spglib: get_index_with_least_atoms failed.\n"));
        return None;
    };

    let origin = mat_multiply_matrix_vector_id3(rot, &cell.position[min_atom_index]);

    let (is_found, num_trans) = search_translation_part(
        cell,
        checker,
        rot,
        min_atom_index,
        &origin,
        symprec,
        is_identity,
    )?;

    if num_trans == 0 {
        return None;
    }

    let mut trans = Vec::with_capacity(num_trans);
    for (i, &found) in is_found.iter().enumerate().take(cell.len()) {
        if found {
            let mut t = [0.0; 3];
            for j in 0..3 {
                t[j] = cell.position[i][j] - origin[j];
                t[j] = mat_dmod1(t[j]);
            }
            trans.push(t);
        }
    }

    Some(trans)
}

fn search_translation_part(
    cell: &Cell,
    checker: &mut OverlapChecker,
    rot: &Mat3I,
    min_atom_index: usize,
    origin: &Vec3,
    symprec: f64,
    is_identity: bool,
) -> Option<(Vec<bool>, usize)> {
    let mut atoms_found = vec![false; cell.len()];
    let mut num_trans = 0;

    for i in 0..cell.len() {
        if atoms_found[i] {
            continue;
        }
        if cell.types[i] != cell.types[min_atom_index] {
            continue;
        }

        let mut trans = [0.0; 3];
        for j in 0..3 {
            trans[j] = cell.position[i][j] - origin[j];
        }

        match checker.check_total_overlap(&trans, rot, symprec, is_identity) {
            Err(_) => return None,
            Ok(true) => {
                atoms_found[i] = true;
                num_trans += 1;
                if is_identity {
                    num_trans += search_pure_translations(&mut atoms_found, cell, &trans, symprec);
                }
            }
            Ok(false) => {}
        }
    }
    Some((atoms_found, num_trans))
}

fn search_pure_translations(
    atoms_found: &mut [bool],
    cell: &Cell,
    trans: &Vec3,
    symprec: f64,
) -> usize {
    let mut num_trans = 0;
    let copy_atoms_found = atoms_found.to_vec();

    for (initial_atom, &copy_found) in copy_atoms_found.iter().enumerate().take(cell.len()) {
        if !copy_found {
            continue;
        }

        let mut i_atom = initial_atom;
        for _ in 0..cell.len() {
            let mut vec = [0.0; 3];
            for j in 0..3 {
                vec[j] = cell.position[i_atom][j] + trans[j];
            }

            for (j, atom_found) in atoms_found.iter_mut().enumerate().take(cell.len()) {
                if is_overlap_with_same_type(
                    &vec,
                    &cell.position[j],
                    cell.types[i_atom],
                    cell.types[j],
                    &cell.lattice,
                    symprec,
                ) {
                    if !*atom_found {
                        *atom_found = true;
                        num_trans += 1;
                    }
                    i_atom = j;
                    break;
                }
            }
            if i_atom == initial_atom {
                break;
            }
        }
    }
    num_trans
}

fn check_overlap_all_atoms(
    checker: &mut OverlapChecker,
    trans: &Vec3,
    rot: &Mat3I,
    cell: &Cell,
    symprec: f64,
    is_identity: bool,
) -> Result<bool, SymError> {
    if cell.aperiodic_axis.is_none() {
        checker.check_total_overlap(trans, rot, symprec, is_identity)
    } else {
        checker.check_layer_total_overlap(trans, rot, symprec, is_identity)
    }
}

fn get_index_with_least_atoms(cell: &Cell) -> Option<usize> {
    if cell.is_empty() {
        return None;
    }
    let mut mapping = vec![0; cell.len()];
    for i in 0..cell.len() {
        for (j, mapped_count) in mapping.iter_mut().enumerate().take(cell.len()) {
            if cell.types[i] == cell.types[j] {
                *mapped_count += 1;
                break;
            }
        }
    }

    let mut min = mapping[0];
    let mut min_index = 0;
    for (i, &mapped_count) in mapping.iter().enumerate().take(cell.len()) {
        if min > mapped_count && mapped_count > 0 {
            min = mapped_count;
            min_index = i;
        }
    }
    Some(min_index)
}

fn get_layer_translation(
    rot: &Mat3I,
    cell: &Cell,
    symprec: f64,
    is_identity: bool,
) -> Option<Vec<Vec3>> {
    debug::debug_print(format_args!("get_translation (tolerance = {}):\n", symprec));
    let mut checker = OverlapChecker::new(cell)?;
    get_layer_translation_with_checker(rot, cell, &mut checker, symprec, is_identity)
}

fn get_layer_translation_with_checker(
    rot: &Mat3I,
    cell: &Cell,
    checker: &mut OverlapChecker,
    symprec: f64,
    is_identity: bool,
) -> Option<Vec<Vec3>> {
    debug::debug_print(format_args!("get_translation (tolerance = {}):\n", symprec));

    let Some(min_atom_index) = get_index_with_least_atoms(cell) else {
        debug::debug_print(format_args!("spglib: get_index_with_least_atoms failed.\n"));
        return None;
    };

    let origin = mat_multiply_matrix_vector_id3(rot, &cell.position[min_atom_index]);

    let (is_found, num_trans) = search_layer_translation_part(
        cell,
        checker,
        rot,
        min_atom_index,
        &origin,
        symprec,
        is_identity,
    )?;

    if num_trans == 0 {
        return None;
    }

    let mut trans = Vec::with_capacity(num_trans);
    for (i, &found) in is_found.iter().enumerate().take(cell.len()) {
        if found {
            let mut t = [0.0; 3];
            for j in 0..3 {
                t[j] = cell.position[i][j] - origin[j];
                if cell.aperiodic_axis.is_none_or(|ap| j != ap.axis_index()) {
                    t[j] = mat_dmod1(t[j]);
                }
            }
            trans.push(t);
        }
    }
    Some(trans)
}

fn search_layer_translation_part(
    cell: &Cell,
    checker: &mut OverlapChecker,
    rot: &Mat3I,
    min_atom_index: usize,
    origin: &Vec3,
    symprec: f64,
    is_identity: bool,
) -> Option<(Vec<bool>, usize)> {
    let mut atoms_found = vec![false; cell.len()];
    let mut num_trans = 0;

    for i in 0..cell.len() {
        if atoms_found[i] {
            continue;
        }
        if cell.types[i] != cell.types[min_atom_index] {
            continue;
        }

        let mut trans = [0.0; 3];
        for j in 0..3 {
            trans[j] = cell.position[i][j] - origin[j];
        }

        match checker.check_layer_total_overlap(&trans, rot, symprec, is_identity) {
            Err(_) => return None,
            Ok(true) => {
                atoms_found[i] = true;
                num_trans += 1;
                if is_identity {
                    let aperiodic = cell.aperiodic_axis?;
                    num_trans += search_layer_pure_translations(
                        &mut atoms_found,
                        cell,
                        &trans,
                        aperiodic,
                        symprec,
                    );
                }
            }
            Ok(false) => {}
        }
    }
    Some((atoms_found, num_trans))
}

fn search_layer_pure_translations(
    atoms_found: &mut [bool],
    cell: &Cell,
    trans: &Vec3,
    aperiodic: AperiodicAxis,
    symprec: f64,
) -> usize {
    let mut num_trans = 0;
    let copy_atoms_found = atoms_found.to_vec();

    for (initial_atom, &copy_found) in copy_atoms_found.iter().enumerate().take(cell.len()) {
        if !copy_found {
            continue;
        }
        let mut i_atom = initial_atom;
        for _ in 0..cell.len() {
            let mut vec = [0.0; 3];
            for j in 0..3 {
                vec[j] = cell.position[i_atom][j] + trans[j];
            }
            for (j, atom_found) in atoms_found.iter_mut().enumerate().take(cell.len()) {
                if layer_is_overlap_with_same_type(
                    &vec,
                    &cell.position[j],
                    cell.types[i_atom],
                    cell.types[j],
                    &cell.lattice,
                    aperiodic,
                    symprec,
                ) {
                    if !*atom_found {
                        *atom_found = true;
                        num_trans += 1;
                    }
                    i_atom = j;
                    break;
                }
            }
            if i_atom == initial_atom {
                break;
            }
        }
    }
    num_trans
}

fn get_space_group_operations(
    lattice_sym: &PointSymmetry,
    primitive: &Cell,
    symprec: f64,
) -> Option<Symmetry> {
    debug::debug_print(format_args!(
        "get_space_group_operations (tolerance = {}):\n",
        symprec
    ));

    let mut trans_vecs: Vec<Option<Vec<Vec3>>> = Vec::with_capacity(lattice_sym.len());
    let mut total_num_sym = 0;
    let mut checker = OverlapChecker::new(primitive)?;

    for (i, rotation) in lattice_sym.rot.iter().enumerate().take(lattice_sym.len()) {
        let t = if primitive.aperiodic_axis.is_none() {
            get_translation_with_checker(rotation, primitive, &mut checker, symprec, false)
        } else {
            get_layer_translation_with_checker(rotation, primitive, &mut checker, symprec, false)
        };

        if let Some(ref v) = t {
            debug::debug_print(format_args!(
                "  match translation {}/{}; tolerance = {}\n",
                i + 1,
                lattice_sym.len(),
                symprec
            ));
            total_num_sym += v.len();
        }
        trans_vecs.push(t);
    }

    let mut symmetry = Symmetry::with_capacity(total_num_sym);
    for (rotation, translations) in lattice_sym
        .rot
        .iter()
        .zip(&trans_vecs)
        .take(lattice_sym.len())
    {
        if let Some(vecs) = translations {
            for v in vecs {
                symmetry.push(*rotation, *v);
            }
        }
    }

    Some(symmetry)
}

pub fn get_lattice_symmetry(cell: &Cell, symprec: f64, angle_symprec: f64) -> PointSymmetry {
    debug::debug_print(format_args!("get_lattice_symmetry:\n"));

    let mut lattice_sym = PointSymmetry::new();
    let aperiodic_axis = cell.aperiodic_axis;

    let Some(min_lattice) = (if aperiodic_axis.is_none() {
        delaunay_reduce(&cell.lattice, symprec)
    } else {
        layer_delaunay_reduce(&cell.lattice, aperiodic_axis, symprec)
    }) else {
        debug::debug_print(format_args!("get_lattice_symmetry failed.\n"));
        return lattice_sym;
    };

    let metric_orig = mat_get_metric(&min_lattice);
    let mut angle_tol = angle_symprec;
    let metric_reference = MetricReference::new(&metric_orig);
    let candidates = candidate_axes(&min_lattice, &metric_reference, symprec, aperiodic_axis);

    // 使用循环标签 'attempt_loop 来模拟 C 代码中的 goto next_attempt 逻辑
    'attempt_loop: for _attempt in 0..NUM_ATTEMPT {
        let mut rot_list = Vec::new();

        for axes in candidates.iter() {
            let lattice_trans = mat_multiply_matrix_di3(&min_lattice, axes);
            let metric = mat_get_metric(&lattice_trans);

            if metric_reference.matches(&metric, symprec, angle_tol) {
                if (aperiodic_axis.is_none() && rot_list.len() >= 48)
                    || (aperiodic_axis.is_some() && rot_list.len() >= 24)
                {
                    debug::debug_print(format_args!(
                        "spglib: Too many lattice symmetries were found.\n"
                    ));
                    if angle_tol > 0.0 {
                        angle_tol *= ANGLE_REDUCE_RATE;
                        debug::debug_print(format_args!(
                            "        Reducing angle tolerance to {}\n",
                            angle_tol
                        ));
                        // 重新开始外层循环
                        continue 'attempt_loop;
                    }
                    // angle_tol <= 0, continue collecting symmetries
                }
                rot_list.push(*axes);
            }
        }

        if !rot_list.is_empty()
            && ((aperiodic_axis.is_none() && rot_list.len() <= 48)
                || (aperiodic_axis.is_some() && rot_list.len() <= 24)
                || angle_tol < 0.0)
        {
            lattice_sym.rot = rot_list;
            return transform_pointsymmetry(&lattice_sym, &cell.lattice, &min_lattice);
        }
    }

    debug::debug_print(format_args!("get_lattice_symmetry failed.\n"));
    lattice_sym
}

struct MetricReference {
    lengths: [f64; 3],
    angles: [f64; 3],
    cosines: [f64; 3],
}

const METRIC_PAIRS: [[usize; 2]; 3] = [[0, 1], [0, 2], [1, 2]];

impl MetricReference {
    fn new(metric: &Mat3) -> Self {
        let lengths = std::array::from_fn(|i| metric[i][i].sqrt());
        let angles = std::array::from_fn(|index| {
            let [j, k] = METRIC_PAIRS[index];
            get_angle(metric, j, k)
        });
        let cosines = std::array::from_fn(|index| {
            let [j, k] = METRIC_PAIRS[index];
            metric[j][k] / lengths[j] / lengths[k]
        });
        Self {
            lengths,
            angles,
            cosines,
        }
    }

    fn matches(&self, metric_rotated: &Mat3, symprec: f64, angle_symprec: f64) -> bool {
        let length_rot: [f64; 3] = std::array::from_fn(|i| metric_rotated[i][i].sqrt());
        for i in 0..3 {
            if mat_dabs(self.lengths[i] - length_rot[i]) > symprec {
                return false;
            }
        }

        for (index, [j, k]) in METRIC_PAIRS.iter().enumerate() {
            let j = *j;
            let k = *k;
            if angle_symprec > 0.0 {
                if mat_dabs(self.angles[index] - get_angle(metric_rotated, j, k)) > angle_symprec {
                    return false;
                }
            } else {
                let cos1 = self.cosines[index];
                let cos2 = metric_rotated[j][k] / length_rot[j] / length_rot[k];
                let x = cos1 * cos2 + (1.0 - cos1 * cos1).sqrt() * (1.0 - cos2 * cos2).sqrt();
                let sin_dtheta2 = 1.0 - x * x;
                let length_ave2 =
                    ((self.lengths[j] + length_rot[j]) * (self.lengths[k] + length_rot[k])) / 4.0;
                if sin_dtheta2 > SIN_DTHETA2_CUTOFF && sin_dtheta2 * length_ave2 > symprec * symprec
                {
                    return false;
                }
            }
        }
        true
    }
}

// Each candidate column comes from the same 26 directions. Its norm does
// not depend on the other two columns or on the angle retry. Keep the dot
// products and the rejection predicate identical to MetricReference::matches.
fn candidate_axes(
    lattice: &Mat3,
    reference: &MetricReference,
    symprec: f64,
    layer: Option<AperiodicAxis>,
) -> std::borrow::Cow<'static, [Mat3I]> {
    let lengths = RELATIVE_AXES.map(|axis| {
        let column = mat_multiply_matrix_vector_di3(lattice, &axis);
        mat_norm_squared_d3(&column).sqrt()
    });
    let mut compatible = [Vec::new(), Vec::new(), Vec::new()];
    for (col, indices) in compatible.iter_mut().enumerate() {
        for (i, &length) in lengths.iter().enumerate() {
            if mat_dabs(reference.lengths[col] - length) > symprec {
                continue;
            }
            // A layer basis cannot mix the non-periodic axis with the plane,
            // in either direction. Filter columns before forming triples.
            if let Some(axis) = layer {
                let normal = axis.axis_index();
                let v = RELATIVE_AXES[i];
                if col == normal {
                    if axis.periodic_indices().iter().any(|&r| v[r] != 0) {
                        continue;
                    }
                } else if v[normal] != 0 {
                    continue;
                }
            }
            indices.push(i);
        }
    }

    // Very loose tolerances can admit all 26³ triples. Once there are more
    // triples than unimodular matrices, reuse the full catalogue and rely on
    // the unchanged metric check below. Layers must keep their axis filter.
    if layer.is_none() && compatible.iter().map(Vec::len).product::<usize>() > 6960 {
        static ALL: std::sync::LazyLock<Vec<Mat3I>> = std::sync::LazyLock::new(|| {
            let indices: Vec<_> = (0..RELATIVE_AXES.len()).collect();
            unimodular_relative_axes([&indices; 3])
        });
        return std::borrow::Cow::Borrowed(&ALL);
    }
    std::borrow::Cow::Owned(unimodular_relative_axes(
        compatible.each_ref().map(Vec::as_slice),
    ))
}

fn unimodular_relative_axes(compatible: [&[usize]; 3]) -> Vec<Mat3I> {
    let mut matrices = Vec::new();
    let mut axes = [[0; 3]; 3];
    for &i in compatible[0] {
        for &j in compatible[1] {
            for &k in compatible[2] {
                set_axes(&mut axes, i, j, k);
                if matches!(mat_get_determinant_i3(&axes), 1 | -1) {
                    matrices.push(axes);
                }
            }
        }
    }
    matrices
}

fn get_angle(metric: &Mat3, i: usize, j: usize) -> f64 {
    let length_i = metric[i][i].sqrt();
    let length_j = metric[j][j].sqrt();
    (metric[i][j] / length_i / length_j).acos() / PI * 180.0
}

fn transform_pointsymmetry(
    lat_sym_orig: &PointSymmetry,
    new_lattice: &Mat3,
    original_lattice: &Mat3,
) -> PointSymmetry {
    let mut lat_sym_new = PointSymmetry::new();
    let mut rot_list = Vec::new();

    let inv_mat = mat_inverse_matrix_d3(original_lattice, 0.0)
        .ok()
        .unwrap_or([[0.0; 3]; 3]);
    let trans_mat = mat_multiply_matrix_d3(&inv_mat, new_lattice);

    for rot in &lat_sym_orig.rot {
        let mut drot = mat_cast_matrix_3i_to_3d(rot);
        // 尝试获取相似矩阵，如果失败则跳过
        if let Ok(sim) = mat_get_similar_matrix_d3(&drot, &trans_mat, 0.0) {
            drot = sim;
            // Check before mat_is_int_matrix: that legacy predicate itself
            // rounds through i32 and would silently drop an out-of-range row.
            let Some(rot_i) = mat_cast_matrix_3d_to_3i_checked(&drot) else {
                return lat_sym_new; // Reject the whole search, never a saturated subset.
            };
            if mat_is_int_matrix(&drot, mat_dabs(mat_get_determinant_d3(&trans_mat)) / 10.0) {
                if mat_get_determinant_i3_wide(&rot_i).abs() != 1 {
                    debug::warning_print(format_args!(
                        "spglib: A point symmetry operation is not unimodular.\n"
                    ));
                    return lat_sym_new; // Return empty on error
                }
                rot_list.push(rot_i);
            }
        }
    }

    if lat_sym_orig.len() != rot_list.len() {
        debug::warning_print(format_args!(
            "spglib: Some of point symmetry operations were dropped.\n"
        ));
    }

    lat_sym_new.rot = rot_list;
    lat_sym_new
}

fn set_axes(axes: &mut Mat3I, a1: usize, a2: usize, a3: usize) {
    for i in 0..3 {
        axes[i][0] = RELATIVE_AXES[a1][i];
        axes[i][1] = RELATIVE_AXES[a2][i];
        axes[i][2] = RELATIVE_AXES[a3][i];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::TensorRank;

    #[test]
    fn length_prefilter_preserves_order_at_the_tolerance_boundary() {
        let eps = 1.0_f64 / 1024.0;
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0 + eps, 0.0], [0.0, 0.0, 1.0]];
        let reference = MetricReference::new(&mat_get_metric(&lattice));
        for tol in [eps.next_down(), eps, eps.next_up()] {
            let mut expected = Vec::new();
            for i in 0..26 {
                for j in 0..26 {
                    for k in 0..26 {
                        let mut axes = [[0; 3]; 3];
                        set_axes(&mut axes, i, j, k);
                        if mat_get_determinant_i3(&axes).abs() != 1 {
                            continue;
                        }
                        let metric = mat_get_metric(&mat_multiply_matrix_di3(&lattice, &axes));
                        if (0..3).all(|c| (reference.lengths[c] - metric[c][c].sqrt()).abs() <= tol)
                        {
                            expected.push(axes);
                        }
                    }
                }
            }
            assert_eq!(
                candidate_axes(&lattice, &reference, tol, None).as_ref(),
                expected
            );
        }
    }

    #[test]
    fn wide_tolerances_keep_the_layer_axis_and_retry_contract() {
        let mut cell = Cell::new(1, TensorRank::NoSpin);
        cell.lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let reference = MetricReference::new(&mat_get_metric(&cell.lattice));
        assert_eq!(
            candidate_axes(&cell.lattice, &reference, 0.8, None).len(),
            6960
        );
        for axis in [AperiodicAxis::X, AperiodicAxis::Y, AperiodicAxis::Z] {
            cell.aperiodic_axis = Some(axis);
            let rotations = get_lattice_symmetry(&cell, 0.8, -1.0).rot;
            assert_eq!(rotations.len(), 80);
            let n = axis.axis_index();
            for r in rotations {
                for j in axis.periodic_indices() {
                    assert_eq!((r[n][j], r[j][n]), (0, 0));
                }
            }
            assert!(get_lattice_symmetry(&cell, 0.8, 0.0).rot.is_empty());
        }
    }

    #[test]
    fn test_get_pure_translation_identity() {
        // 构造一个简单的立方晶胞
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [[0.0, 0.0, 0.0]];
        let types = [1];
        let mut cell = Cell::new(1, TensorRank::NoSpin);
        cell.set_cell(&lattice, &positions, &types).unwrap();

        let t = get_pure_translation(&cell, 1e-5).unwrap();
        assert_eq!(t.len(), 1);
        // 纯平移应包含 (0,0,0)
        assert!(t[0][0].abs() < 1e-5);
    }

    #[test]
    fn test_get_pure_translation_supercell() {
        // 构造一个 2x1x1 超胞
        let lattice = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]];
        let types = [1, 1];
        let mut cell = Cell::new(2, TensorRank::NoSpin);
        cell.set_cell(&lattice, &positions, &types).unwrap();

        let t = get_pure_translation(&cell, 1e-5).unwrap();
        assert_eq!(t.len(), 2);
        // 应包含 (0,0,0) 和 (0.5,0,0)
        let has_zero = t.iter().any(|v| v[0].abs() < 1e-5);
        let has_half = t.iter().any(|v| (v[0] - 0.5).abs() < 1e-5);
        assert!(has_zero);
        assert!(has_half);
    }

    #[test]
    fn test_empty_cell_has_no_pure_translation() {
        let cell = Cell::new(0, TensorRank::NoSpin);
        assert!(get_pure_translation(&cell, 1e-5).is_err());
    }
}
