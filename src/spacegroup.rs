//! 空间群搜索与识别。
//!
//! 本模块实现空间群识别的最后一步：对 Hall 符号匹配产生的候选编号，
//! 逐一尝试原点平移和常规晶胞变换，选择最佳匹配并返回完整的 [`Spacegroup`] 信息。
//!
//! # 入口函数
//!
//! - [`search_spacegroup`] — 从原胞出发的完整空间群搜索
//! - [`search_spacegroup_with_symmetry`] — 给定对称操作的空间群搜索
//! - [`transform_to_primitive`] / [`transform_from_primitive`] — 坐标变换辅助
//!
//! # 晶格矩阵约定
//!
//! 所有 [`Mat3`] 采用 `lattice[cart][vec]` 布局（行=笛卡尔分量, 列=晶格矢量）。
//! 详见 [`mathfunc`](crate::mathfunc) 模块文档。

use crate::SymError;
use crate::cell::{AperiodicAxis, Cell, TensorRank, trim_cell};
use crate::debug;
use crate::delaunay::{delaunay_reduce, layer_delaunay_reduce_2d};

use crate::hall_symbol::hal_match_hall_symbol_db;
use crate::mathfunc::{
    Mat3, Mat3I, Vec3, mat_cast_matrix_3d_to_3i, mat_cast_matrix_3i_to_3d, mat_get_determinant_d3,
    mat_get_determinant_i3, mat_get_invariant_lattice, mat_get_similar_matrix_d3,
    mat_inverse_matrix_d3, mat_is_int_matrix, mat_multiply_matrix_d3, mat_multiply_matrix_di3,
    mat_multiply_matrix_id3, mat_multiply_matrix_vector_d3,
};
use crate::niggli::reduce;
use crate::pointgroup::{Holohedry, Laue, get_pointsymmetry, get_transformation_matrix};
use crate::primitive::Primitive;
use crate::spg_database::{Centering, SpacegroupType, get_spacegroup_type};
use crate::symmetry::{Symmetry, get_operation, reduce_operation};

const REDUCE_RATE: f64 = 0.95;
const NUM_ATTEMPT: i32 = 100;
const INT_PREC: f64 = 0.1;

// --- Static Data (Matrices) ---

pub static M_BCC: Mat3I = [[0, 1, 1], [1, 0, 1], [1, 1, 0]];
pub static M_FCC: Mat3I = [[-1, 1, 1], [1, -1, 1], [1, 1, -1]];
pub static M_AC: Mat3I = [[1, 0, 0], [0, 1, 1], [0, -1, 1]];
pub static M_BC: Mat3I = [[1, 0, 1], [0, 1, 0], [-1, 0, 1]];
pub static M_CC: Mat3I = [[1, -1, 0], [1, 1, 0], [0, 0, 1]];
pub static M_RC: Mat3I = [[1, 0, 1], [-1, 1, 1], [0, -1, 1]];

static IDENTITY: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
static MONOCLI_I2C: Mat3 = [[1.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]];
static MONOCLI_A2C: Mat3 = [[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]];
static RHOMBO_OBVERSE: Mat3 = [
    [2. / 3., -1. / 3., -1. / 3.],
    [1. / 3., 1. / 3., -2. / 3.],
    [1. / 3., 1. / 3., 1. / 3.],
];
static RHOMBO_REVERSE: Mat3 = [
    [1. / 3., -2. / 3., 1. / 3.],
    [2. / 3., -1. / 3., -1. / 3.],
    [1. / 3., 1. / 3., 1. / 3.],
];
static A2C: Mat3 = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
static B2C: Mat3 = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];

static A_MAT: Mat3 = [[1.0, 0.0, 0.0], [0.0, 0.5, -0.5], [0.0, 0.5, 0.5]];
static C_MAT: Mat3 = [[0.5, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0, 0.0, 1.0]];
static R_MAT: Mat3 = [
    [2. / 3., -1. / 3., -1. / 3.],
    [1. / 3., 1. / 3., -2. / 3.],
    [1. / 3., 1. / 3., 1. / 3.],
];
static I_MAT: Mat3 = [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]];
static F_MAT: Mat3 = [[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];

static CHANGE_OF_BASIS_MONOCLI: [Mat3; 48] = [
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    [[0., 0., 1.], [0., -1., 0.], [1., 0., 0.]],
    [[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]],
    [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
    [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]],
    [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
    [[-1., 0., 1.], [0., 1., 0.], [-1., 0., 0.]],
    [[1., 0., -1.], [0., -1., 0.], [0., 0., -1.]],
    [[0., 1., -1.], [1., 0., 0.], [0., 0., -1.]],
    [[-1., -1., 0.], [0., 0., 1.], [-1., 0., 0.]],
    [[1., -1., 0.], [0., 0., 1.], [0., -1., 0.]],
    [[0., 1., 1.], [1., 0., 0.], [0., 1., 0.]],
    [[0., 0., -1.], [0., 1., 0.], [1., 0., -1.]],
    [[-1., 0., 0.], [0., -1., 0.], [-1., 0., 1.]],
    [[0., -1., 0.], [1., 0., 0.], [0., -1., 1.]],
    [[0., 1., 0.], [0., 0., 1.], [1., 1., 0.]],
    [[-1., 0., 0.], [0., 0., 1.], [-1., 1., 0.]],
    [[0., 0., -1.], [1., 0., 0.], [0., -1., -1.]],
    [[1., 0., 0.], [0., -1., 0.], [0., 0., -1.]],
    [[0., 0., -1.], [0., 1., 0.], [1., 0., 0.]],
    [[0., 0., 1.], [-1., 0., 0.], [0., -1., 0.]],
    [[-1., 0., 0.], [0., 0., -1.], [0., -1., 0.]],
    [[0., 1., 0.], [0., 0., -1.], [-1., 0., 0.]],
    [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
    [[-1., 0., -1.], [0., -1., 0.], [-1., 0., 0.]],
    [[1., 0., 1.], [0., 1., 0.], [0., 0., 1.]],
    [[0., -1., -1.], [-1., 0., 0.], [0., 0., -1.]],
    [[1., -1., 0.], [0., 0., -1.], [1., 0., 0.]],
    [[-1., -1., 0.], [0., 0., -1.], [0., -1., 0.]],
    [[0., -1., 1.], [-1., 0., 0.], [0., -1., 0.]],
    [[0., 0., 1.], [0., -1., 0.], [1., 0., 1.]],
    [[-1., 0., 0.], [0., 1., 0.], [-1., 0., -1.]],
    [[0., 1., 0.], [-1., 0., 0.], [0., 1., 1.]],
    [[0., 1., 0.], [0., 0., -1.], [-1., 1., 0.]],
    [[1., 0., 0.], [0., 0., -1.], [1., 1., 0.]],
    [[0., 0., -1.], [-1., 0., 0.], [0., 1., -1.]],
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    [[0., 1., 0.], [1., 0., 0.], [0., 0., -1.]],
    [[0., -1., 0.], [1., -1., 0.], [0., 0., 1.]],
    [[-1., 0., 0.], [-1., 1., 0.], [0., 0., -1.]],
    [[-1., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
    [[1., -1., 0.], [0., -1., 0.], [0., 0., -1.]],
    [[1., 0., 0.], [0., -1., 0.], [0., 0., -1.]],
    [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]],
    [[0., 1., 0.], [1., 1., 0.], [0., 0., -1.]],
    [[-1., 0., 0.], [-1., -1., 0.], [0., 0., 1.]],
    [[-1., -1., 0.], [-1., 0., 0.], [0., 0., -1.]],
    [[1., 1., 0.], [0., 1., 0.], [0., 0., 1.]],
];

// change_of_basis matrices for rhombohedral systems.
// C: spacegroup.c:241-252
static CHANGE_OF_BASIS_RHOMBO: [Mat3; 6] = [
    [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    [[0., 0., 1.], [1., 0., 0.], [0., 1., 0.]],
    [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]],
    [[0., 0., -1.], [0., -1., 0.], [-1., 0., 0.]],
    [[0., -1., 0.], [-1., 0., 0.], [0., 0., -1.]],
    [[-1., 0., 0.], [0., 0., -1.], [0., -1., 0.]],
];

static CHANGE_OF_BASIS_RHOMBO_HEX: [Mat3; 6] = [
    [[1., 0., 1.], [-1., 1., 1.], [0., -1., 1.]],
    [[0., -1., 1.], [1., 0., 1.], [-1., 1., 1.]],
    [[-1., 1., 1.], [0., -1., 1.], [1., 0., 1.]],
    [[0., 1., -1.], [1., -1., -1.], [-1., 0., -1.]],
    [[1., -1., -1.], [-1., 0., -1.], [0., 1., -1.]],
    [[-1., 0., -1.], [0., 1., -1.], [1., -1., -1.]],
];

/// Rhombohedral Hall numbers with hexagonal (hP) setting.
/// C: match_hall_symbol_db_rhombo, spacegroup.c:1562
const RHOMBO_HEX_SETTING: [i32; 7] = [433, 436, 444, 450, 452, 458, 460];

pub(crate) static SPACEGROUP_TO_HALL_NUMBER: [i32; 230] = [
    1, 2, 3, 6, 9, 18, 21, 30, 39, 57, 60, 63, 72, 81, 90, 108, 109, 112, 115, 116, 119, 122, 123,
    124, 125, 128, 134, 137, 143, 149, 155, 161, 164, 170, 173, 176, 182, 185, 191, 197, 203, 209,
    212, 215, 218, 221, 227, 228, 230, 233, 239, 245, 251, 257, 263, 266, 269, 275, 278, 284, 290,
    292, 298, 304, 310, 313, 316, 322, 334, 335, 337, 338, 341, 343, 349, 350, 351, 352, 353, 354,
    355, 356, 357, 358, 359, 361, 363, 364, 366, 367, 368, 369, 370, 371, 372, 373, 374, 375, 376,
    377, 378, 379, 380, 381, 382, 383, 384, 385, 386, 387, 388, 389, 390, 391, 392, 393, 394, 395,
    396, 397, 398, 399, 400, 401, 402, 404, 406, 407, 408, 410, 412, 413, 414, 416, 418, 419, 420,
    422, 424, 425, 426, 428, 430, 431, 432, 433, 435, 436, 438, 439, 440, 441, 442, 443, 444, 446,
    447, 448, 449, 450, 452, 454, 455, 456, 457, 458, 460, 462, 463, 464, 465, 466, 467, 468, 469,
    470, 471, 472, 473, 474, 475, 476, 477, 478, 479, 480, 481, 482, 483, 484, 485, 486, 487, 488,
    489, 490, 491, 492, 493, 494, 495, 497, 498, 500, 501, 502, 503, 504, 505, 506, 507, 508, 509,
    510, 511, 512, 513, 514, 515, 516, 517, 518, 520, 521, 523, 524, 525, 527, 529, 530,
];

static LAYER_GROUP_TO_HALL_NUMBER: [i32; 80] = [
    -1, -2, -3, -4, -5, -8, -9, -12, -14, -16, -18, -20, -22, -24, -26, -28, -30, -32, -34, -35,
    -37, -38, -39, -40, -42, -43, -44, -46, -48, -50, -52, -54, -56, -58, -60, -62, -64, -65, -67,
    -68, -70, -72, -74, -76, -77, -79, -80, -81, -82, -83, -84, -85, -87, -88, -89, -90, -91, -92,
    -93, -94, -95, -96, -98, -99, -101, -102, -103, -104, -105, -106, -107, -108, -109, -110, -111,
    -112, -113, -114, -115, -116,
];

// --- Structs ---

/// 空间群识别结果。
///
/// 包含标准晶体学信息：空间群编号、Hall 编号、国际符号（短/长/完整）、
/// Schoenflies 符号、Bravais 晶格矩阵和原点平移向量。
///
/// `bravais_lattice` 采用 `[cart][vec]` 布局（行=笛卡尔, 列=Bravais 基矢量）。
#[derive(Clone, Debug)]
pub struct Spacegroup {
    pub number: usize,
    pub hall_number: usize,
    pub pointgroup_number: usize,
    pub schoenflies: String,
    pub hall_symbol: String,
    pub international: String,
    pub international_long: String,
    pub international_short: String,
    pub choice: String,
    pub bravais_lattice: Mat3,
    pub origin_shift: Vec3,
}

impl Default for Spacegroup {
    fn default() -> Self {
        Self::new()
    }
}

impl Spacegroup {
    pub fn new() -> Self {
        Spacegroup {
            number: 0,
            hall_number: 0,
            pointgroup_number: 0,
            schoenflies: String::new(),
            hall_symbol: String::new(),
            international: String::new(),
            international_long: String::new(),
            international_short: String::new(),
            choice: String::new(),
            bravais_lattice: [[0.0; 3]; 3],
            origin_shift: [0.0; 3],
        }
    }

    pub(crate) fn from_spg_type(
        hall_number: usize,
        origin_shift: Vec3,
        bravais_lattice: Mat3,
        spg_type: &SpacegroupType,
    ) -> Self {
        Spacegroup {
            number: spg_type.number,
            hall_number,
            pointgroup_number: spg_type.pointgroup_number,
            schoenflies: spg_type.schoenflies.clone(),
            hall_symbol: spg_type.hall_symbol.clone(),
            international: spg_type.international.clone(),
            international_long: spg_type.international_full.clone(),
            international_short: spg_type.international_short.clone(),
            choice: spg_type.choice.clone(),
            bravais_lattice,
            origin_shift,
        }
    }
}

// --- Public Functions ---

pub fn search_spacegroup(
    primitive: &Primitive,
    hall_number: i32,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Spacegroup, SymError> {
    debug::debug_print(format_args!(
        "search_spacegroup (tolerance = {}):\n",
        symprec
    ));

    let cell = primitive
        .cell
        .as_ref()
        .ok_or(SymError::SpacegroupSearchFailed)?;
    let symmetry = get_operation(cell, symprec, angle_tolerance)?;

    let candidates = if hall_number != 0 {
        vec![hall_number]
    } else if cell.aperiodic_axis.is_none() {
        SPACEGROUP_TO_HALL_NUMBER.to_vec()
    } else {
        LAYER_GROUP_TO_HALL_NUMBER.to_vec()
    };

    search_spacegroup_with_symmetry_core(
        primitive,
        &candidates,
        &symmetry,
        symprec,
        angle_tolerance,
    )
}

/// Identify all supplied primitive-cell operations without discarding any.
/// The returned Bravais lattice is Cartesian in the input lattice's frame.
pub fn search_spacegroup_with_symmetry(
    symmetry: &Symmetry,
    prim_lat: &Mat3,
    symprec: f64,
) -> Result<Spacegroup, SymError> {
    let error = SymError::SpacegroupSearchFailed;
    let volume = mat_get_determinant_d3(prim_lat);
    if symmetry.is_empty()
        || symmetry.rot.len() != symmetry.trans.len()
        || !symprec.is_finite()
        || symprec <= 0.0
        || get_pointsymmetry(&symmetry.rot).len() != symmetry.len()
        || !volume.is_finite()
        || volume == 0.0
        || symmetry.trans.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(error);
    }
    // Keep all Hall settings and existing successful choices. Unlike the
    // structure-search path, an explicit operation list must not be reduced
    // to a smaller group during tolerance retries.
    let candidates: Vec<i32> = (1..=530).collect();
    let lookup = |operations: &Symmetry, lattice: Mat3| {
        let mut primitive = Primitive::new(1);
        let mut cell = Cell::new(1, TensorRank::NoSpin);
        cell.lattice = lattice;
        cell.position[0] = [0.0; 3];
        primitive.cell = Some(cell);
        let mut origin = [0.0; 3];
        let mut conventional = [[0.0; 3]; 3];
        let hall = search_hall_number(
            &mut origin,
            &mut conventional,
            &candidates,
            &primitive,
            operations,
            symprec,
        )?;
        get_spacegroup(hall, &origin, &conventional)
    };
    if let Some(spacegroup) = lookup(symmetry, *prim_lat) {
        return Ok(spacegroup);
    }

    // The finite axis catalog assumes a suitably reduced cell. Reuse an
    // invariant auxiliary metric and the existing Delaunay reducer, not guessed
    // axes. The metric is only a search aid (some callers use unit lattice for
    // coordinate-only identification); restore the caller's Cartesian frame.
    let mut metric = mat_get_invariant_lattice(&symmetry.rot).ok_or(error)?;
    // Preserve handedness: a coordinate reflection must not exchange P41/P43.
    if volume < 0.0 {
        metric = metric.map(|row| row.map(|x| -x));
    }
    // ponytail: bounded floating reduction; exact lattice normalization would
    // be needed to guarantee arbitrary ill-conditioned input bases.
    let reduced = delaunay_reduce(&metric, symprec).ok_or(error)?;
    let metric_inverse = mat_inverse_matrix_d3(&metric, 0.0)?;
    let u = mat_multiply_matrix_d3(&metric_inverse, &reduced);
    if !mat_is_int_matrix(&u, 1e-8) {
        return Err(error);
    }
    let u = mat_cast_matrix_3d_to_3i(&u);
    // A wide determinant keeps this unimodularity check safe for i32 entries.
    let w = u.map(|row| row.map(i128::from));
    let det = w[0][0] * (w[1][1] * w[2][2] - w[1][2] * w[2][1])
        - w[0][1] * (w[1][0] * w[2][2] - w[1][2] * w[2][0])
        + w[0][2] * (w[1][0] * w[2][1] - w[1][1] * w[2][0]);
    if det.abs() != 1 {
        return Err(error);
    }
    let u = mat_cast_matrix_3i_to_3d(&u);
    let inverse = mat_inverse_matrix_d3(&u, 0.0)?;
    let mut changed = Symmetry::with_capacity(symmetry.len());
    for (r, t) in symmetry.rot.iter().zip(&symmetry.trans) {
        let r = mat_get_similar_matrix_d3(&mat_cast_matrix_3i_to_3d(r), &u, 0.0)?;
        if !mat_is_int_matrix(&r, 1e-8) {
            return Err(error);
        }
        let t = mat_multiply_matrix_vector_d3(&inverse, t);
        if t.iter().any(|x| !x.is_finite()) {
            return Err(error);
        }
        changed.push(mat_cast_matrix_3d_to_3i(&r), t);
    }
    let mut spacegroup = lookup(&changed, mat_multiply_matrix_d3(&metric, &u)).ok_or(error)?;
    let basis = mat_multiply_matrix_d3(&metric_inverse, &spacegroup.bravais_lattice);
    spacegroup.bravais_lattice = mat_multiply_matrix_d3(prim_lat, &basis);
    Ok(spacegroup)
}

pub fn transform_to_primitive(
    mapping_table: &mut [usize],
    cell: &Cell,
    trans_mat: &Mat3,
    centering: Centering,
    symprec: f64,
) -> Option<Cell> {
    let tmat_inv = mat_inverse_matrix_d3(trans_mat, symprec).ok()?;

    let tmat = match centering {
        Centering::Primitive => tmat_inv,
        Centering::AFace => mat_multiply_matrix_d3(&tmat_inv, &A_MAT),
        Centering::CFace => mat_multiply_matrix_d3(&tmat_inv, &C_MAT),
        Centering::Face => mat_multiply_matrix_d3(&tmat_inv, &F_MAT),
        Centering::Body => mat_multiply_matrix_d3(&tmat_inv, &I_MAT),
        Centering::RCenter => mat_multiply_matrix_d3(&tmat_inv, &R_MAT),
        _ => return None,
    };

    let prim_lat = mat_multiply_matrix_d3(&cell.lattice, &tmat);

    let primitive = trim_cell(mapping_table, &prim_lat, cell, symprec);
    if primitive.is_none() {
        debug::warning_print(format_args!("spglib: trim_cell failed.\n"));
    }
    primitive
}

pub fn transform_from_primitive(
    primitive: &Cell,
    centering: Centering,
    symprec: f64,
) -> Option<Cell> {
    let (tmat, inv_tmat) = match centering {
        Centering::Primitive | Centering::BFace | Centering::Error => return None,
        Centering::AFace => (A_MAT, mat_inverse_matrix_d3(&A_MAT, 0.0).ok()?),
        Centering::CFace => (C_MAT, mat_inverse_matrix_d3(&C_MAT, 0.0).ok()?),
        Centering::Face => (F_MAT, mat_inverse_matrix_d3(&F_MAT, 0.0).ok()?),
        Centering::Body => (I_MAT, mat_inverse_matrix_d3(&I_MAT, 0.0).ok()?),
        Centering::RCenter => (R_MAT, mat_inverse_matrix_d3(&R_MAT, 0.0).ok()?),
    };

    let mut shift = [[0.0; 3]; 3];
    let multi = get_centering_shifts(&mut shift, centering);

    let mut mapping_table = vec![0; primitive.len() * multi];
    let mut positions = Vec::with_capacity(primitive.len() * multi);
    let mut types = Vec::with_capacity(primitive.len() * multi);

    for i in 0..primitive.len() {
        positions.push(mat_multiply_matrix_vector_d3(&tmat, &primitive.position[i]));
        types.push(primitive.types[i]);
    }

    for centering_shift in shift.iter().take(multi - 1) {
        for j in 0..primitive.len() {
            let mut position = positions[j];
            for (coordinate, offset) in position.iter_mut().zip(centering_shift) {
                *coordinate += offset;
            }
            positions.push(position);
            types.push(types[j]);
        }
    }

    let mut std_cell = Cell::new(positions.len(), primitive.tensor_rank);
    std_cell.lattice = mat_multiply_matrix_d3(&primitive.lattice, &inv_tmat);
    std_cell.position = positions;
    std_cell.types = types;

    trim_cell(&mut mapping_table, &std_cell.lattice, &std_cell, symprec)
}

// --- Internal Functions ---

fn search_spacegroup_with_symmetry_core(
    primitive: &Primitive,
    candidates: &[i32],
    symmetry: &Symmetry,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Spacegroup, SymError> {
    debug::debug_print(format_args!(
        "search_spacegroup (tolerance = {}):\n",
        symprec
    ));

    let mut origin_shift = [0.0; 3];
    let mut conv_lattice = [[0.0; 3]; 3];

    let pointsym = get_pointsymmetry(&symmetry.rot);
    if pointsym.len() < symmetry.len() {
        debug::info_print(format_args!(
            "spglib: Point symmetry of primitive cell is broken.\n"
        ));
        return Err(SymError::SpacegroupSearchFailed);
    }

    let hall_number = iterative_search_hall_number(
        &mut origin_shift,
        &mut conv_lattice,
        candidates,
        primitive,
        symmetry,
        symprec,
        angle_tolerance,
    )
    .ok_or(SymError::SpacegroupSearchFailed)?;

    get_spacegroup(hall_number, &origin_shift, &conv_lattice)
        .ok_or(SymError::SpacegroupSearchFailed)
}

fn get_spacegroup(
    hall_number: i32,
    origin_shift: &Vec3,
    conv_lattice: &Mat3,
) -> Option<Spacegroup> {
    let spg_type = get_spacegroup_type(hall_number as usize);
    Some(Spacegroup::from_spg_type(
        hall_number as usize,
        *origin_shift,
        *conv_lattice,
        &spg_type,
    ))
}

fn iterative_search_hall_number(
    origin_shift: &mut Vec3,
    conv_lattice: &mut Mat3,
    candidates: &[i32],
    primitive: &Primitive,
    symmetry: &Symmetry,
    symprec: f64,
    angle_tolerance: f64,
) -> Option<i32> {
    debug::debug_print(format_args!("iterative_search_hall_number:\n"));

    let cell = primitive.cell.as_ref()?;
    let mut hall_number = search_hall_number(
        origin_shift,
        conv_lattice,
        candidates,
        primitive,
        symmetry,
        symprec,
    );

    if hall_number.is_some() {
        return hall_number;
    }

    let mut tolerance = symprec;
    let mut current_symmetry = symmetry.clone();

    for attempt in 0..NUM_ATTEMPT {
        debug::debug_print(format_args!(
            "spglib: Attempt {} tolerance = {:e} failed",
            attempt, tolerance
        ));

        tolerance *= REDUCE_RATE;
        if let Ok(sym_reduced) =
            reduce_operation(cell, &current_symmetry, tolerance, angle_tolerance)
        {
            hall_number = search_hall_number(
                origin_shift,
                conv_lattice,
                candidates,
                primitive,
                &sym_reduced,
                symprec,
            );
            current_symmetry = sym_reduced;
        }

        // Reject Hall 1 when the original symmetry had non-trivial
        // operations — the tolerance retry must not reduce a genuine
        // subgroup down to just identity and then claim "SG1".
        if hall_number == Some(1) && symmetry.len() > 1 {
            hall_number = None;
        }

        if hall_number.is_some() {
            break;
        }
    }

    hall_number
}

fn search_hall_number(
    origin_shift: &mut Vec3,
    conv_lattice: &mut Mat3,
    candidates: &[i32],
    primitive: &Primitive,
    symmetry: &Symmetry,
    symprec: f64,
) -> Option<i32> {
    debug::debug_print(format_args!("search_hall_number:\n"));

    let cell = primitive.cell.as_ref()?;
    let aperiodic_axis = cell.aperiodic_axis;
    let (mut tmat_int, pointgroup) = get_transformation_matrix(&symmetry.rot, aperiodic_axis)?;

    if pointgroup.laue == Laue::Laue1 || pointgroup.laue == Laue::Laue2M {
        let conv_lattice_tmp = mat_multiply_matrix_di3(&cell.lattice, &tmat_int);

        if pointgroup.laue == Laue::Laue1
            && !change_basis_tricli(
                &mut tmat_int,
                &conv_lattice_tmp,
                &cell.lattice,
                symprec,
                aperiodic_axis,
            )
        {
            return None;
        }

        if pointgroup.laue == Laue::Laue2M
            && !change_basis_monocli(
                &mut tmat_int,
                &conv_lattice_tmp,
                &cell.lattice,
                symprec,
                aperiodic_axis,
            )
        {
            return None;
        }
    }

    let mut correction_mat = [[0.0; 3]; 3];
    let centering = get_centering(&mut correction_mat, &tmat_int, pointgroup.laue);
    if centering == Centering::Error {
        return None;
    }

    let tmat = mat_multiply_matrix_id3(&tmat_int, &correction_mat);
    *conv_lattice = mat_multiply_matrix_d3(&cell.lattice, &tmat);

    let conv_symmetry = get_initial_conventional_symmetry(centering, &tmat, symmetry)?;

    let holohedry = pointgroup.holohedry;
    let pg_number = pointgroup.number;
    let match_context = HallMatchContext {
        pointgroup_number: pg_number,
        holohedry,
        centering,
        conventional_symmetry: &conv_symmetry,
        symprec,
    };

    for &cand in candidates {
        if match_hall_symbol_db(origin_shift, conv_lattice, cand, &match_context) {
            debug::debug_print(format_args!("origin shift\n"));
            return Some(cand);
        }
    }

    None
}

fn change_basis_tricli(
    tmat_int: &mut Mat3I,
    conv_lattice: &Mat3,
    primitive_lattice: &Mat3,
    symprec: f64,
    aperiodic_axis: Option<AperiodicAxis>,
) -> bool {
    let mut niggli_cell = *conv_lattice;

    if reduce(&mut niggli_cell, symprec * symprec, aperiodic_axis).is_err() {
        return false;
    }

    let mut smallest_lattice = niggli_cell;
    if mat_get_determinant_d3(&smallest_lattice) < 0.0 {
        for row in &mut smallest_lattice {
            for value in row {
                *value = -*value;
            }
        }
    }

    let Ok(inv_lattice) = mat_inverse_matrix_d3(primitive_lattice, 0.0) else {
        return false;
    };
    let tmat = mat_multiply_matrix_d3(&inv_lattice, &smallest_lattice);
    *tmat_int = mat_cast_matrix_3d_to_3i(&tmat);

    true
}

fn change_basis_monocli(
    tmat_int: &mut Mat3I,
    conv_lattice: &Mat3,
    primitive_lattice: &Mat3,
    symprec: f64,
    aperiodic_axis_prim: Option<AperiodicAxis>,
) -> bool {
    let mut smallest_lattice = [[0.0; 3]; 3];
    let mut aperiodic_axis_conv: i32 = -1;
    let unique_axis;

    if let Some(aperiodic_axis) = aperiodic_axis_prim {
        let ap_idx = aperiodic_axis.axis_index();
        for (i, &value) in tmat_int[ap_idx].iter().enumerate() {
            if value != 0 {
                aperiodic_axis_conv = i as i32;
            }
        }
        unique_axis = 0;
    } else {
        unique_axis = 1;
    }

    if !layer_delaunay_reduce_2d(
        &mut smallest_lattice,
        conv_lattice,
        unique_axis,
        aperiodic_axis_conv,
        symprec,
    ) {
        return false;
    }

    if aperiodic_axis_conv == 0 {
        // CHANGE_OF_BASIS_MONOCLI[2] corresponds to index 2 in C array
        smallest_lattice = mat_multiply_matrix_d3(&smallest_lattice, &CHANGE_OF_BASIS_MONOCLI[2]);
    }

    let Ok(inv_lattice) = mat_inverse_matrix_d3(primitive_lattice, 0.0) else {
        return false;
    };
    let tmat = mat_multiply_matrix_d3(&inv_lattice, &smallest_lattice);
    *tmat_int = mat_cast_matrix_3d_to_3i(&tmat);

    true
}

pub(crate) fn get_initial_conventional_symmetry(
    centering: Centering,
    tmat: &Mat3,
    symmetry: &Symmetry,
) -> Option<Symmetry> {
    debug::debug_print(format_args!("get_initial_conventional_symmetry\n"));

    if centering == Centering::RCenter {
        get_conventional_symmetry(tmat, Centering::Primitive, symmetry)
    } else {
        get_conventional_symmetry(tmat, centering, symmetry)
    }
}

fn get_conventional_symmetry(
    tmat: &Mat3,
    centering: Centering,
    primitive_sym: &Symmetry,
) -> Option<Symmetry> {
    let size = primitive_sym.len();
    let capacity = match centering {
        Centering::Face => size * 4,
        Centering::RCenter => size * 3,
        Centering::Body | Centering::AFace | Centering::BFace | Centering::CFace => size * 2,
        Centering::Primitive | Centering::Error => size,
    };
    let mut symmetry = Symmetry::with_capacity(capacity);

    let inv_tmat = mat_inverse_matrix_d3(tmat, 0.0).ok()?;

    for i in 0..size {
        let primitive_sym_rot_d3 = mat_cast_matrix_3i_to_3d(&primitive_sym.rot[i]);

        // C*S*C^-1
        let mut symmetry_rot_d3 = [[0.0; 3]; 3];
        if let Ok(res) = mat_get_similar_matrix_d3(&primitive_sym_rot_d3, tmat, 0.0) {
            symmetry_rot_d3 = res;
        }
        let rot = mat_cast_matrix_3d_to_3i(&symmetry_rot_d3);

        // translation: C = B^-1*P
        let trans = mat_multiply_matrix_vector_d3(&inv_tmat, &primitive_sym.trans[i]);
        symmetry.push(rot, trans);
    }

    let mut shift = [[0.0; 3]; 3];
    let multi = get_centering_shifts(&mut shift, centering);

    if centering != Centering::Primitive {
        for centering_shift in shift.iter().take(multi - 1) {
            for j in 0..size {
                let mut trans = symmetry.trans[j];
                for (coordinate, offset) in trans.iter_mut().zip(centering_shift) {
                    *coordinate += offset;
                }
                symmetry.push(symmetry.rot[j], trans);
            }
        }
    }

    Some(symmetry)
}

pub(crate) fn get_centering(correction_mat: &mut Mat3, tmat: &Mat3I, laue: Laue) -> Centering {
    *correction_mat = IDENTITY;
    let det = mat_get_determinant_i3(tmat).abs();
    debug::debug_print(format_args!("laue class: {:?}\n", laue));
    debug::debug_print(format_args!("multiplicity: {}\n", det));

    match det {
        1 => Centering::Primitive,
        2 => {
            let mut centering = get_base_center(tmat);
            if centering == Centering::AFace {
                if laue == Laue::Laue2M {
                    debug::debug_print(format_args!("Monocli A to C\n"));
                    *correction_mat = MONOCLI_A2C;
                } else {
                    *correction_mat = A2C;
                }
                centering = Centering::CFace;
            }
            if centering == Centering::BFace {
                *correction_mat = B2C;
                centering = Centering::CFace;
            }
            if laue == Laue::Laue2M && centering == Centering::Body {
                debug::debug_print(format_args!("Monocli I to C\n"));
                *correction_mat = MONOCLI_I2C;
                centering = Centering::CFace;
            }
            centering
        }
        3 => {
            let mut trans_corr_mat = mat_multiply_matrix_id3(tmat, &RHOMBO_OBVERSE);
            if mat_is_int_matrix(&trans_corr_mat, INT_PREC) {
                *correction_mat = RHOMBO_OBVERSE;
                debug::debug_print(format_args!("R-center observe setting\n"));
                return Centering::RCenter;
            }
            trans_corr_mat = mat_multiply_matrix_id3(tmat, &RHOMBO_REVERSE);
            if mat_is_int_matrix(&trans_corr_mat, INT_PREC) {
                *correction_mat = RHOMBO_REVERSE;
                debug::debug_print(format_args!("R-center reverse setting\n"));
                return Centering::RCenter;
            }
            Centering::RCenter
        }
        4 => Centering::Face,
        _ => Centering::Error,
    }
}

/// For an index-two conventional cell, the nonzero translation class is v/2
/// with T v = 0 modulo 2. Its unique nonzero kernel vector does not depend on
/// a unimodular rebase of the primitive lattice (left multiplication of T).
fn get_base_center(tmat: &Mat3I) -> Centering {
    let half_class = (1..8).find(|&mask| {
        tmat.iter().all(|row| {
            row.iter()
                .enumerate()
                .map(|(i, x)| (x & 1) * ((mask >> i) & 1))
                .sum::<i32>()
                % 2
                == 0
        })
    });
    match half_class {
        Some(3) => Centering::CFace,
        Some(5) => Centering::BFace,
        Some(6) => Centering::AFace,
        Some(7) => Centering::Body,
        // A single-axis half translation describes a nonprimitive axis,
        // not one of the supported conventional centerings. Never silently
        // discard an index-two translation by reporting Primitive.
        _ => Centering::Error,
    }
}

fn get_centering_shifts(shift: &mut [[f64; 3]; 3], centering: Centering) -> usize {
    let mut multi = 1;
    shift.fill([0.0; 3]);

    if centering != Centering::Primitive {
        if centering != Centering::Face && centering != Centering::RCenter {
            shift[0].fill(0.5); // BODY
            if centering == Centering::AFace {
                shift[0][0] = 0.0;
            }
            if centering == Centering::BFace {
                shift[0][1] = 0.0;
            }
            if centering == Centering::CFace {
                shift[0][2] = 0.0;
            }
            multi = 2;
        }

        if centering == Centering::RCenter {
            shift[0][0] = 2.0 / 3.0;
            shift[0][1] = 1.0 / 3.0;
            shift[0][2] = 1.0 / 3.0;
            shift[1][0] = 1.0 / 3.0;
            shift[1][1] = 2.0 / 3.0;
            shift[1][2] = 2.0 / 3.0;
            multi = 3;
        }

        if centering == Centering::Face {
            shift[0][0] = 0.0;
            shift[0][1] = 0.5;
            shift[0][2] = 0.5;
            shift[1][0] = 0.5;
            shift[1][1] = 0.0;
            shift[1][2] = 0.5;
            shift[2][0] = 0.5;
            shift[2][1] = 0.5;
            shift[2][2] = 0.0;
            multi = 4;
        }
    }
    multi
}

// ============================================================================
// match_hall_symbol_db family — ported from C spacegroup.c:991-1679
// ============================================================================

/// Generic change-of-basis loop over candidate orientation matrices.
/// Expands symmetry with centering translations when `centering == RCenter`.
/// C: `match_hall_symbol_db_change_of_basis_loop`, spacegroup.c:1610
fn match_hall_symbol_db_change_of_basis_loop(
    origin_shift: &mut Vec3,
    conv_lattice: &mut Mat3,
    change_of_basis: &[Mat3],
    hall_number: i32,
    centering: Centering,
    conv_symmetry: &Symmetry,
    symprec: f64,
) -> bool {
    let centering_for_symmetry = if centering == Centering::RCenter {
        Centering::RCenter
    } else {
        Centering::Primitive
    };

    for cob in change_of_basis {
        // Expand symmetry with centering translations.
        // RCenter: 12 ops → 36 ops via get_conventional_symmetry.
        let Some(changed_sym) =
            get_conventional_symmetry(cob, centering_for_symmetry, conv_symmetry)
        else {
            continue;
        };
        let changed_lat = mat_multiply_matrix_d3(&*conv_lattice, cob);
        // Pass original `centering` (not `centering_for_symmetry`) to matching:
        // for RCenter this means the DB expects RCenter operations.
        if hal_match_hall_symbol_db(
            origin_shift,
            &changed_lat,
            hall_number,
            centering,
            &changed_sym,
            symprec,
        ) {
            *conv_lattice = changed_lat;
            return true;
        }
    }
    false
}

/// Rhombohedral Hall symbol matching.
/// Handles both hexagonal (hP) and rhombohedral (a=b=c) settings.
/// C: `match_hall_symbol_db_rhombo`, spacegroup.c:1554
fn match_hall_symbol_db_rhombo(
    origin_shift: &mut Vec3,
    conv_lattice: &mut Mat3,
    hall_number: i32,
    conv_symmetry: &Symmetry,
    symprec: f64,
) -> bool {
    if RHOMBO_HEX_SETTING.contains(&hall_number) {
        // Hexagonal setting: use rhombo_hex change-of-basis + RCenter expansion.
        // C: spacegroup.c:1565-1568
        match_hall_symbol_db_change_of_basis_loop(
            origin_shift,
            conv_lattice,
            &CHANGE_OF_BASIS_RHOMBO_HEX,
            hall_number,
            Centering::RCenter,
            conv_symmetry,
            symprec,
        )
    } else {
        // Rhombohedral (a=b=c) setting: primitive centering.
        // C: spacegroup.c:1576-1578
        match_hall_symbol_db_change_of_basis_loop(
            origin_shift,
            conv_lattice,
            &CHANGE_OF_BASIS_RHOMBO,
            hall_number,
            Centering::Primitive,
            conv_symmetry,
            symprec,
        )
    }
}

/// Top-level Hall symbol dispatcher with point-group filter and holohedry routing.
/// C: `match_hall_symbol_db`, spacegroup.c:991
struct HallMatchContext<'a> {
    pointgroup_number: usize,
    holohedry: Holohedry,
    centering: Centering,
    conventional_symmetry: &'a Symmetry,
    symprec: f64,
}

fn match_hall_symbol_db(
    origin_shift: &mut Vec3,
    conv_lattice: &mut Mat3,
    hall_number: i32,
    context: &HallMatchContext<'_>,
) -> bool {
    // Point-group filter: skip Hall numbers whose point group doesn't match.
    if context.pointgroup_number
        != crate::spg_database::get_spacegroup_pointgroup_number(hall_number as usize)
    {
        return false;
    }

    // Dispatch: rhombohedral RCenter cases get centering expansion;
    // all others delegate to hal_match_hall_symbol_db directly (as before).
    if context.holohedry == Holohedry::Trigo
        && context.centering == Centering::RCenter
        && RHOMBO_HEX_SETTING.contains(&hall_number)
    {
        match_hall_symbol_db_rhombo(
            origin_shift,
            conv_lattice,
            hall_number,
            context.conventional_symmetry,
            context.symprec,
        )
    } else {
        hal_match_hall_symbol_db(
            origin_shift,
            conv_lattice,
            hall_number,
            context.centering,
            context.conventional_symmetry,
            context.symprec,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::Cell;
    use crate::mathfunc::mat_multiply_matrix_i3;

    const SYMPREC: f64 = 1e-5;
    const ANGLE_TOL: f64 = -1.0;

    type ColouredOp = (Mat3I, Vec3, bool);

    fn ordinary_ops(symmetry: &Symmetry) -> Vec<ColouredOp> {
        symmetry
            .rot
            .iter()
            .zip(&symmetry.trans)
            .map(|(&r, &t)| (r, t, false))
            .collect()
    }

    // Independently compare both complete Seitz sets, including images of the
    // three unit translations. Centered database cells need not have the same
    // number of representatives as the primitive input.
    fn assert_same_affine_group(
        input: &[ColouredOp],
        target: &[ColouredOp],
        change: Mat3,
        shift: Vec3,
    ) {
        let inverse = mat_inverse_matrix_d3(&change, 1e-12).unwrap();
        let inverse_shift = mat_multiply_matrix_vector_d3(&inverse, &shift).map(|x| -x);
        for (from, to, c, s, ci) in [
            (input, target, change, shift, inverse),
            (target, input, inverse, inverse_shift, change),
        ] {
            let translations = (0..3).map(|axis| {
                let mut t = [0.; 3];
                t[axis] = 1.;
                ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], t, false)
            });
            for (r, t, anti) in from.iter().copied().chain(translations) {
                let rf = mat_multiply_matrix_d3(&mat_multiply_matrix_di3(&c, &r), &ci);
                let ri = mat_cast_matrix_3d_to_3i(&rf);
                assert!(
                    rf.iter()
                        .flatten()
                        .zip(ri.iter().flatten())
                        .all(|(a, b)| (a - f64::from(*b)).abs() < 1e-8)
                );
                let ct = mat_multiply_matrix_vector_d3(&c, &t);
                let rs = mat_multiply_matrix_vector_d3(&rf, &s);
                let tau: Vec3 = std::array::from_fn(|i| ct[i] + s[i] - rs[i]);
                assert!(
                    to.iter().any(|(dr, dt, da)| *dr == ri
                        && *da == anti
                        && (0..3).all(|i| {
                            let delta = tau[i] - dt[i];
                            (delta - delta.round()).abs() < 1e-8
                        })),
                    "unmatched operation {ri:?} {tau:?} anti={anti}"
                );
            }
        }
    }

    fn checked_symmetry_lookup(input: &Symmetry, lattice: Mat3, expected_sg: usize) -> Spacegroup {
        let result = search_spacegroup_with_symmetry(input, &lattice, SYMPREC).unwrap();
        assert_eq!(result.number, expected_sg);
        let basis = mat_multiply_matrix_d3(
            &mat_inverse_matrix_d3(&lattice, 1e-12).unwrap(),
            &result.bravais_lattice,
        );
        let change = mat_inverse_matrix_d3(&basis, 1e-12).unwrap();
        let database = crate::spg_database::get_spacegroup_operations(result.hall_number).unwrap();
        assert_same_affine_group(
            &ordinary_ops(input),
            &ordinary_ops(&database),
            change,
            result.origin_shift,
        );
        result
    }

    #[test]
    fn unreduced_reference_lookup_restores_the_cartesian_and_coordinate_frames() {
        let mut input = Symmetry::with_capacity(2);
        input.push([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.; 3]);
        input.push([[-1, 0, 0], [0, -3, -8], [0, 1, 3]], [0.; 3]);
        assert!(get_transformation_matrix(&input.rot, None).is_none());
        let known_basis = [[1., 0., 0.], [0., -2., -4.], [0., 1., 1.]];
        let conventional = [[2., 0., 0.3], [0., 3., 0.], [0., 0., 4.]];
        let lattice = mat_multiply_matrix_d3(
            &conventional,
            &mat_inverse_matrix_d3(&known_basis, 0.).unwrap(),
        );
        // Unit lattice is used by the coordinate-only magnetic reference client.
        for l in [lattice, IDENTITY] {
            checked_symmetry_lookup(&input, l, 5);
        }
        for l in [[[0.0; 3]; 3], [[f64::NAN; 3]; 3], [[f64::INFINITY; 3]; 3]] {
            assert!(search_spacegroup_with_symmetry(&input, &l, SYMPREC).is_err());
        }
        for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(search_spacegroup_with_symmetry(&input, &lattice, tolerance).is_err());
        }
        let mut malformed = input.clone();
        malformed.trans.pop();
        assert!(search_spacegroup_with_symmetry(&malformed, &lattice, SYMPREC).is_err());
        let mut incomplete = Symmetry::with_capacity(3);
        for r in [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        ] {
            incomplete.push(r, [0.; 3]);
        }
        assert!(search_spacegroup_with_symmetry(&incomplete, &IDENTITY, SYMPREC).is_err());
    }

    #[test]
    fn explicit_symmetry_lookup_does_not_drop_rotations() {
        let u = [[1, 4, 0], [0, 1, 0], [0, 0, 1]];
        let ui = [[1, -4, 0], [0, 1, 0], [0, 0, 1]];
        let mut input = Symmetry::with_capacity(4);
        for r in [
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
            [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        ] {
            input.push(
                mat_multiply_matrix_i3(&mat_multiply_matrix_i3(&u, &r), &ui),
                [0.; 3],
            );
        }
        assert!(get_transformation_matrix(&input.rot, None).is_none());
        // The old tolerance retry kept only the Euclidean rotations and returned SG3.
        checked_symmetry_lookup(&input, IDENTITY, 16);
    }

    #[test]
    fn unreduced_centered_and_screw_settings_keep_all_translations_and_origins() {
        let origin = [0.125, 0.25, 0.375];
        let mut shifted = 0;
        for (u, ui) in [
            (
                [[1, 4, 0], [0, 1, 3], [0, 0, 1]],
                [[1, -4, 12], [0, 1, -3], [0, 0, 1]],
            ),
            (
                [[-1, 4, 0], [0, 1, 3], [0, 0, 1]],
                [[-1, 4, -12], [0, 1, -3], [0, 0, 1]],
            ),
        ] {
            for hall in 1..=530 {
                let number = get_spacegroup_type(hall).number;
                let database = crate::spg_database::get_spacegroup_operations(hall).unwrap();
                let lattice = mat_get_invariant_lattice(&database.rot).unwrap();
                let (p, primitive) =
                    crate::primitive::get_primitive_symmetry(&database, SYMPREC).unwrap();
                let lattice =
                    mat_multiply_matrix_d3(&lattice, &mat_inverse_matrix_d3(&p, 0.).unwrap());
                let lattice = mat_multiply_matrix_di3(&lattice, &ui);
                let mut input = Symmetry::with_capacity(primitive.len());
                for (&r, t) in primitive.rot.iter().zip(&primitive.trans) {
                    let r = mat_multiply_matrix_i3(&mat_multiply_matrix_i3(&u, &r), &ui);
                    let ct = crate::mathfunc::mat_multiply_matrix_vector_id3(&u, t);
                    let rs = crate::mathfunc::mat_multiply_matrix_vector_id3(&r, &origin);
                    input.push(
                        r,
                        std::array::from_fn(|i| (ct[i] + origin[i] - rs[i]).rem_euclid(1.)),
                    );
                }
                let result = checked_symmetry_lookup(&input, lattice, number);
                shifted += usize::from(result.origin_shift.iter().any(|x| x.abs() > 1e-8));
            }
        }
        assert!(shifted > 0);
    }

    #[test]
    fn magnetic_reference_reduction_preserves_the_full_coloured_group() {
        use crate::symmetry::MagneticSymmetry;
        let r = [[3, 1, -1], [-4, -2, 1], [4, 1, -2]];
        let mut input = MagneticSymmetry::with_capacity(4);
        for anti in [false, true] {
            for r in [[[1, 0, 0], [0, 1, 0], [0, 0, 1]], r] {
                input.push(r, if anti { [0., 0.5, 0.5] } else { [0.; 3] }, anti);
            }
        }
        let basis = [[0., 1., 1.], [1., -1., -1.], [1., 1., 3.]];
        let lattice = mat_multiply_matrix_d3(
            &[[2., 0., 0.3], [0., 3., 0.], [0., 0., 4.]],
            &mat_inverse_matrix_d3(&basis, 0.).unwrap(),
        );
        let result =
            crate::magnetic_spacegroup::identify_with_parent_hall(&lattice, &input, None, SYMPREC)
                .unwrap();
        assert_eq!(result.uni_number, 23);
        let target =
            crate::msg_database::get_spacegroup_operations(result.uni_number, result.hall_number)
                .unwrap();
        let ops = |s: &MagneticSymmetry| {
            s.rot
                .iter()
                .zip(&s.trans)
                .zip(&s.timerev)
                .map(|((&r, &t), &a)| (r, t, a))
                .collect::<Vec<_>>()
        };
        assert_same_affine_group(
            &ops(&input),
            &ops(&target),
            result.transformation_matrix,
            result.origin_shift,
        );
    }

    #[cfg(feature = "irrep")]
    #[test]
    fn index_two_centering_matches_independent_rational_inverse_quotients() {
        use crate::irrep::subduction::{Mat3R, Rat};
        let mut count = 0;
        for mut code in 0..3_i32.pow(9) {
            let t = std::array::from_fn(|_| {
                std::array::from_fn(|_| {
                    let value = code % 3 - 1;
                    code /= 3;
                    value
                })
            });
            if mat_get_determinant_i3(&t).abs() != 2 {
                continue;
            }
            let centering = get_base_center(&t);
            assert_ne!(centering, Centering::Error, "T={t:?}");
            let mut shifts = [[0.0; 3]; 3];
            assert_eq!(get_centering_shifts(&mut shifts, centering), 2);
            let expected = shifts[0].map(|x| Rat::new((2.0 * x) as i128, 2).unwrap());
            let inverse = Mat3R::from_ints(t).inverse().unwrap();
            let mut nonzero = false;
            for j in 0..3 {
                let column = std::array::from_fn(|i| {
                    let x = inverse.rows()[i][j];
                    Rat::new(x.numerator().rem_euclid(x.denominator()), x.denominator()).unwrap()
                });
                if column != [Rat::ZERO; 3] {
                    assert_eq!(column, expected, "T={t:?}");
                    nonzero = true;
                }
            }
            assert!(nonzero);
            count += 1;
        }
        assert_eq!(count, 3792);
    }

    #[test]
    fn all_four_centerings_survive_unimodular_rebases_and_keep_corrections() {
        let cases = [
            ([[1, 1, 0], [-1, 1, 0], [0, 0, 1]], Centering::CFace),
            ([[1, 0, 1], [0, 1, 0], [-1, 0, 1]], Centering::BFace),
            ([[1, 0, 0], [0, 1, 1], [0, -1, 1]], Centering::AFace),
            ([[0, 1, 1], [1, 0, 1], [1, 1, 0]], Centering::Body),
        ];
        let mut count = 0;
        for bits in 0..512 {
            let u = std::array::from_fn(|i| std::array::from_fn(|j| (bits >> (3 * i + j)) & 1));
            if mat_get_determinant_i3(&u).abs() != 1 {
                continue;
            }
            for (t, expected) in cases {
                let rebased = mat_multiply_matrix_i3(&u, &t);
                assert_eq!(get_base_center(&rebased), expected);
                let mut correction = IDENTITY;
                assert_eq!(
                    get_centering(&mut correction, &rebased, Laue::Laue2M),
                    Centering::CFace
                );
                let corrected = mat_multiply_matrix_id3(&rebased, &correction);
                for row in corrected {
                    for x in row {
                        assert_eq!(x, x.round());
                    }
                    assert_eq!((row[0] + row[1]) / 2.0, ((row[0] + row[1]) / 2.0).round());
                }
                assert_eq!(mat_get_determinant_d3(&corrected).abs(), 2.0);
            }
            count += 1;
        }
        assert_eq!(count, 168);
        for wide in [i32::MIN, i32::MAX] {
            assert_eq!(
                get_base_center(&[[1, 1, 0], [0, 2, 0], [wide, wide, 1]]),
                Centering::CFace
            );
        }
        let mut correction = IDENTITY;
        assert_eq!(
            get_centering(
                &mut correction,
                &[[2, 0, 0], [0, 1, 0], [0, 0, 1]],
                Laue::Laue2M
            ),
            Centering::Error
        );
    }

    #[test]
    fn public_ordinary_and_magnetic_identification_keep_centering_after_rebasing() {
        use crate::symmetry::MagneticSymmetry;
        let r = [[0, 1, 0], [1, 0, 0], [-2, -2, -1]];
        // Cholesky factor of (I + R^T R)/2: this is a valid physical metric.
        let a = 3f64.sqrt();
        let b = 2.0 / a;
        let c = 1.0 / a;
        let d = (3.0 - b * b).sqrt();
        let e = (1.0 - b * c) / d;
        let f = (1.0 - c * c - e * e).sqrt();
        let lattice = [[a, b, c], [0.0, d, e], [0.0, 0.0, f]];
        let v = [[1, 0, 0], [0, 1, 0], [1, 1, 1]];
        let vi = [[1, 0, 0], [0, 1, 0], [-1, -1, 1]];
        assert_eq!(mat_get_determinant_i3(&v), 1);
        let r0 = mat_multiply_matrix_i3(&mat_multiply_matrix_i3(&v, &r), &vi);
        assert_eq!(r0, [[0, 1, 0], [1, 0, 0], [0, 0, -1]]);
        for (r, lattice) in [(r, lattice), (r0, mat_multiply_matrix_di3(&lattice, &vi))] {
            let mut ordinary = Symmetry::with_capacity(2);
            let mut magnetic = MagneticSymmetry::with_capacity(2);
            for (i, r) in [[[1, 0, 0], [0, 1, 0], [0, 0, 1]], r]
                .into_iter()
                .enumerate()
            {
                ordinary.push(r, [0.0; 3]);
                magnetic.push(r, [0.0; 3], i == 1);
            }
            let sg = search_spacegroup_with_symmetry(&ordinary, &lattice, SYMPREC).unwrap();
            assert_eq!(sg.number, 5);
            let msg = crate::magnetic_spacegroup::identify_with_parent_hall(
                &lattice, &magnetic, None, SYMPREC,
            )
            .unwrap();
            assert_eq!(msg.uni_number, 22);
        }
    }

    /// 辅助函数：根据晶格和原子位置搜索空间群
    /// 流程：Cell → get_primitive → search_spacegroup
    fn search_spacegroup_from_structure(
        lattice: &Mat3,
        positions: &[Vec3],
        types: &[i32],
    ) -> Option<Spacegroup> {
        let mut cell = Cell::new(types.len(), crate::cell::TensorRank::NoSpin);
        cell.set_cell(lattice, positions, types).ok()?;
        cell.aperiodic_axis = None;

        // 第一步：获取原胞 (Primitive)
        let primitive = crate::primitive::get_primitive(&cell, SYMPREC, ANGLE_TOL).ok()?;

        // 第二步：搜索空间群
        search_spacegroup(&primitive, 0, SYMPREC, ANGLE_TOL).ok()
    }

    /// 验证空间群识别结果
    fn assert_spacegroup(
        spg: &Spacegroup,
        expected_number: usize,
        expected_short: &str,
        label: &str,
    ) {
        assert_eq!(
            spg.number, expected_number,
            "[{}] Expected space group #{}, got #{}",
            label, expected_number, spg.number
        );
        let actual_short = spg.international_short.trim();
        assert_eq!(
            actual_short, expected_short,
            "[{}] Expected short symbol '{}', got '{}'",
            label, expected_short, actual_short
        );
        // 验证 bravais_lattice 非零
        let det = mat_get_determinant_d3(&spg.bravais_lattice);
        assert!(
            det.abs() > 1e-10,
            "[{}] bravais_lattice determinant is zero",
            label
        );
    }

    // ==================== 立方晶系测试 ====================

    #[test]
    fn test_cubic_simple_pm3m() {
        // 简单立方晶格，1个原子在原点 → Pm-3m (#221)
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [[0.0, 0.0, 0.0]];
        let types = [1];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Simple cubic: spacegroup search returned None");
        assert_spacegroup(&spg, 221, "Pm-3m", "simple cubic");
    }

    #[test]
    fn test_cubic_bcc_im3m() {
        // 体心立方：立方晶格 + 2个原子 → Im-3m (#229)
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]];
        let types = [1, 1];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("BCC: spacegroup search returned None");
        assert_spacegroup(&spg, 229, "Im-3m", "BCC");
    }

    #[test]
    fn test_cubic_fcc_fm3m() {
        // 面心立方：立方晶格 + 4个原子 → Fm-3m (#225)
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
        ];
        let types = [1, 1, 1, 1];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("FCC: spacegroup search returned None");
        assert_spacegroup(&spg, 225, "Fm-3m", "FCC");
    }

    #[test]
    fn test_cubic_diamond_fd3m() {
        // 金刚石结构：FCC + 2原子基元 → Fd-3m (#227)
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.25, 0.25, 0.25],
            [0.0, 0.5, 0.5],
            [0.25, 0.75, 0.75],
            [0.5, 0.0, 0.5],
            [0.75, 0.25, 0.75],
            [0.5, 0.5, 0.0],
            [0.75, 0.75, 0.25],
        ];
        let types = [1, 1, 1, 1, 1, 1, 1, 1];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Diamond: spacegroup search returned None");
        assert_spacegroup(&spg, 227, "Fd-3m", "diamond");
    }

    // ==================== 六方晶系测试 ====================

    /// 构建六方晶格矩阵（a=b, c 独立，γ=120°）
    /// 六方晶格在 cart×vec 约定下：每行是一个 Cartesian 分量，每列是一个晶格向量
    /// a = (a, 0, 0), b = (-a/2, a*sqrt(3)/2, 0), c = (0, 0, c)
    fn hexagonal_lattice(a: f64, c: f64) -> Mat3 {
        let sqrt3 = 3.0_f64.sqrt();
        [
            [a, -a / 2.0, 0.0],
            [0.0, a * sqrt3 / 2.0, 0.0],
            [0.0, 0.0, c],
        ]
    }

    #[test]
    fn test_graphene_p6mmm() {
        // 石墨烯：六方晶格，2个C原子，平面结构 → P6/mmm (#191)
        let a = 2.46;
        let c = 10.0;
        let lattice = hexagonal_lattice(a, c);
        // 蜂巢结构的两个原子：A 和 B 位点
        let positions = [[0.0, 0.0, 0.0], [1.0 / 3.0, 2.0 / 3.0, 0.0]];
        let types = [6, 6]; // 碳原子

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Graphene: spacegroup search returned None");
        assert_spacegroup(&spg, 191, "P6/mmm", "graphene");
    }

    #[test]
    fn test_silicene_p3m1() {
        // 硅烯：六方晶格，2个Si原子，low-buckled结构 → P-3m1 (#164)
        // AB子晶格在z方向作相反方向buckling，保留了反演对称性但打破了水平镜面
        let a = 3.86;
        let c = 20.0;
        let lattice = hexagonal_lattice(a, c);
        let delta = 0.44 / c; // buckling 在分数坐标中
        let positions = [
            [1.0 / 3.0, 2.0 / 3.0, -delta],
            [2.0 / 3.0, 1.0 / 3.0, delta],
        ];
        let types = [14, 14]; // 硅原子

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Silicene: spacegroup search returned None");
        // D6h → D3d（保留3重轴和反演，失去6重轴和水平镜面）
        assert_spacegroup(&spg, 164, "P-3m1", "silicene");
    }

    #[test]
    fn test_hcp_p63mmc() {
        // HCP 结构：六方晶格，2个原子 → P6_3/mmc (#194)
        let a = 2.5;
        let c = a * (8.0_f64 / 3.0_f64).sqrt(); // 理想 c/a 比
        let lattice = hexagonal_lattice(a, c);
        let positions = [[0.0, 0.0, 0.0], [1.0 / 3.0, 2.0 / 3.0, 0.5]];
        let types = [1, 1];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("HCP: spacegroup search returned None");
        assert_spacegroup(&spg, 194, "P6_3/mmc", "HCP");
    }

    // ==================== 超胞测试 ====================

    #[test]
    fn test_supercell_2x2x2_simple_cubic() {
        // 2x2x2 超胞的简单立方 → 应仍返回 Pm-3m (#221)
        let a_super = 2.0;
        let lattice = [
            [a_super, 0.0, 0.0],
            [0.0, a_super, 0.0],
            [0.0, 0.0, a_super],
        ];
        // 8个原子在超胞的各个角上
        let mut positions = Vec::new();
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    positions.push([i as f64 * 0.5, j as f64 * 0.5, k as f64 * 0.5]);
                }
            }
        }
        let types = vec![1; 8];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Supercell 2x2x2: spacegroup search returned None");
        assert_spacegroup(&spg, 221, "Pm-3m", "supercell 2x2x2 simple cubic");
    }

    #[test]
    fn test_supercell_2x2x2_cscl() {
        // 2x2x2 超胞的 CsCl 结构 → 应仍返回 Pm-3m (#221)
        let a_super = 2.0;
        let lattice = [
            [a_super, 0.0, 0.0],
            [0.0, a_super, 0.0],
            [0.0, 0.0, a_super],
        ];
        // CsCl: 2种原子，Cs在角上，Cl在体心
        // 2x2x2 超胞：8个Cs + 8个Cl = 16个原子
        let mut positions = Vec::new();
        let mut types = Vec::new();
        // Cs 原子在角上 (type=1)
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    positions.push([i as f64 * 0.5, j as f64 * 0.5, k as f64 * 0.5]);
                    types.push(1);
                }
            }
        }
        // Cl 原子在体心位置 (type=2)
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    positions.push([
                        i as f64 * 0.5 + 0.25,
                        j as f64 * 0.5 + 0.25,
                        k as f64 * 0.5 + 0.25,
                    ]);
                    types.push(2);
                }
            }
        }

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("Supercell 2x2x2 CsCl: spacegroup search returned None");
        assert_spacegroup(&spg, 221, "Pm-3m", "supercell 2x2x2 CsCl");
    }

    #[test]
    fn test_supercell_2x2x1_graphene() {
        // 2x2x1 超胞的石墨烯 → 应仍返回 P6/mmm (#191)
        let a = 2.46;
        let c = 10.0;
        // 超胞: 2a x 2b x c
        let super_lattice = [
            [2.0 * a, -a, 0.0],
            [0.0, a * 3.0_f64.sqrt(), 0.0],
            [0.0, 0.0, c],
        ];
        // 原始石墨烯的2个原子 × (2×2×1) = 8个原子
        let base_positions = [[0.0, 0.0, 0.0], [1.0 / 3.0, 2.0 / 3.0, 0.0]];
        let mut positions = Vec::new();
        let mut types = Vec::new();
        for i in 0..2 {
            for j in 0..2 {
                for (base_pos, &base_type) in base_positions.iter().zip([6, 6].iter()) {
                    positions.push([
                        (base_pos[0] + i as f64) / 2.0,
                        (base_pos[1] + j as f64) / 2.0,
                        base_pos[2],
                    ]);
                    types.push(base_type);
                }
            }
        }

        let spg = search_spacegroup_from_structure(&super_lattice, &positions, &types)
            .expect("Supercell 2x2x1 graphene: spacegroup search returned None");
        assert_spacegroup(&spg, 191, "P6/mmm", "supercell 2x2x1 graphene");
    }

    // ==================== 其他晶系测试 ====================

    #[test]
    fn test_rocksalt_fm3m() {
        // NaCl 岩盐结构 → Fm-3m (#225)
        let lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let positions = [
            [0.0, 0.0, 0.0], // Na
            [0.5, 0.5, 0.5], // Cl
            [0.0, 0.5, 0.5], // Na
            [0.5, 0.0, 0.5], // Na
            [0.5, 0.5, 0.0], // Na
            [0.0, 0.0, 0.5], // Cl
            [0.0, 0.5, 0.0], // Cl
            [0.5, 0.0, 0.0], // Cl
        ];
        let types = [1, 2, 1, 1, 1, 2, 2, 2];

        let spg = search_spacegroup_from_structure(&lattice, &positions, &types)
            .expect("NaCl: spacegroup search returned None");
        assert_spacegroup(&spg, 225, "Fm-3m", "NaCl");
    }
}
