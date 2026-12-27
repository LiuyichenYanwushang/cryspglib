//! k 点地址生成。
//!
//! 在不可约布里渊区内生成 k 点坐标和权重，用于态密度和能带计算。

use crate::SymError;
use crate::kgrid;
use crate::mathfunc::{
    Mat3I, mat_get_determinant_d3, mat_get_determinant_i3_wide, mat_multiply_matrix_vector_d3,
    mat_multiply_matrix_vector_i3, mat_multiply_matrix_vector_id3, mat_norm_squared_d3, mat_rem1,
    mat_transpose_matrix_i3,
};

const KPT_NUM_BZ_SEARCH_SPACE: usize = 125;

// 静态搜索空间数组：用于在倒易空间寻找最近邻的格点
static BZ_SEARCH_SPACE: [[i32; 3]; KPT_NUM_BZ_SEARCH_SPACE] = [
    [0, 0, 0],
    [0, 0, 1],
    [0, 0, 2],
    [0, 0, -2],
    [0, 0, -1],
    [0, 1, 0],
    [0, 1, 1],
    [0, 1, 2],
    [0, 1, -2],
    [0, 1, -1],
    [0, 2, 0],
    [0, 2, 1],
    [0, 2, 2],
    [0, 2, -2],
    [0, 2, -1],
    [0, -2, 0],
    [0, -2, 1],
    [0, -2, 2],
    [0, -2, -2],
    [0, -2, -1],
    [0, -1, 0],
    [0, -1, 1],
    [0, -1, 2],
    [0, -1, -2],
    [0, -1, -1],
    [1, 0, 0],
    [1, 0, 1],
    [1, 0, 2],
    [1, 0, -2],
    [1, 0, -1],
    [1, 1, 0],
    [1, 1, 1],
    [1, 1, 2],
    [1, 1, -2],
    [1, 1, -1],
    [1, 2, 0],
    [1, 2, 1],
    [1, 2, 2],
    [1, 2, -2],
    [1, 2, -1],
    [1, -2, 0],
    [1, -2, 1],
    [1, -2, 2],
    [1, -2, -2],
    [1, -2, -1],
    [1, -1, 0],
    [1, -1, 1],
    [1, -1, 2],
    [1, -1, -2],
    [1, -1, -1],
    [2, 0, 0],
    [2, 0, 1],
    [2, 0, 2],
    [2, 0, -2],
    [2, 0, -1],
    [2, 1, 0],
    [2, 1, 1],
    [2, 1, 2],
    [2, 1, -2],
    [2, 1, -1],
    [2, 2, 0],
    [2, 2, 1],
    [2, 2, 2],
    [2, 2, -2],
    [2, 2, -1],
    [2, -2, 0],
    [2, -2, 1],
    [2, -2, 2],
    [2, -2, -2],
    [2, -2, -1],
    [2, -1, 0],
    [2, -1, 1],
    [2, -1, 2],
    [2, -1, -2],
    [2, -1, -1],
    [-2, 0, 0],
    [-2, 0, 1],
    [-2, 0, 2],
    [-2, 0, -2],
    [-2, 0, -1],
    [-2, 1, 0],
    [-2, 1, 1],
    [-2, 1, 2],
    [-2, 1, -2],
    [-2, 1, -1],
    [-2, 2, 0],
    [-2, 2, 1],
    [-2, 2, 2],
    [-2, 2, -2],
    [-2, 2, -1],
    [-2, -2, 0],
    [-2, -2, 1],
    [-2, -2, 2],
    [-2, -2, -2],
    [-2, -2, -1],
    [-2, -1, 0],
    [-2, -1, 1],
    [-2, -1, 2],
    [-2, -1, -2],
    [-2, -1, -1],
    [-1, 0, 0],
    [-1, 0, 1],
    [-1, 0, 2],
    [-1, 0, -2],
    [-1, 0, -1],
    [-1, 1, 0],
    [-1, 1, 1],
    [-1, 1, 2],
    [-1, 1, -2],
    [-1, 1, -1],
    [-1, 2, 0],
    [-1, 2, 1],
    [-1, 2, 2],
    [-1, 2, -2],
    [-1, 2, -1],
    [-1, -2, 0],
    [-1, -2, 1],
    [-1, -2, 2],
    [-1, -2, -2],
    [-1, -2, -1],
    [-1, -1, 0],
    [-1, -1, 1],
    [-1, -1, 2],
    [-1, -1, -2],
    [-1, -1, -1],
];

/// 获取不可约倒易网格 (Irreducible Reciprocal Mesh)
///
/// # Arguments
/// * `grid_address` - 输出：网格点坐标
/// * `ir_mapping_table` - 输出：映射表，将每个网格点映射到其不可约代表点
/// * `mesh` - 网格尺寸 [Nx, Ny, Nz]
/// * `is_shift` - 网格位移 (Monkhorst-Pack shift)
/// * `rot_reciprocal` - 倒易空间中的点群旋转矩阵
pub(crate) fn get_irreducible_reciprocal_mesh(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    rot_reciprocal: &[Mat3I],
) -> Result<usize, SymError> {
    get_dense_irreducible_reciprocal_mesh(
        grid_address,
        ir_mapping_table,
        mesh,
        is_shift,
        rot_reciprocal,
    )
}

pub(crate) fn get_dense_irreducible_reciprocal_mesh(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    rot_reciprocal: &[Mat3I],
) -> Result<usize, SymError> {
    get_dense_ir_reciprocal_mesh(
        grid_address,
        ir_mapping_table,
        mesh,
        is_shift,
        rot_reciprocal,
    )
}

/// 获取考虑了时间反演和 q 点的稳定倒易网格
pub(crate) fn get_stabilized_reciprocal_mesh(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    is_time_reversal: i32,
    rotations: &[Mat3I],
    qpoints: &[[f64; 3]],
) -> Result<usize, SymError> {
    kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    let mut actions = get_point_group_reciprocal(rotations, is_time_reversal)?;
    if !qpoints.is_empty() {
        let mesh_sum = i64::from(mesh[0]) + i64::from(mesh[1]) + i64::from(mesh[2]);
        let tolerance = 0.01 / mesh_sum as f64;
        // Approximate q matching may retain a rotation but discard its inverse.
        let stabilizer = actions
            .into_iter()
            .filter(|action| preserves_qpoints(action, qpoints, tolerance));
        actions = checked_mesh_actions(stabilizer.map(Ok))?;
    }
    get_dense_ir_reciprocal_mesh(grid_address, ir_mapping_table, mesh, is_shift, &actions)
}

/// 将网格点重定位到第一布里渊区 (First Brillouin Zone)
pub(crate) fn relocate_bz_grid_address(
    bz_grid_address: &mut [[i32; 3]],
    bz_map: &mut [usize],
    grid_address: &[[i32; 3]],
    mesh: &[i32; 3],
    rec_lattice: &[[f64; 3]; 3],
    is_shift: &[i32; 3],
) -> Result<usize, SymError> {
    let total = kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    let num_bz_map = total.checked_mul(8).ok_or(SymError::ArraySizeShortage)?;
    if bz_grid_address.len() < num_bz_map || bz_map.len() < num_bz_map || grid_address.len() < total
    {
        return Err(SymError::ArraySizeShortage);
    }
    // 使用 vec! 宏分配内存，对应 C 的 malloc
    let mut dense_bz_map = vec![0; num_bz_map];

    let num_bzgp = relocate_dense_bz_grid_address(
        bz_grid_address,
        &mut dense_bz_map,
        grid_address,
        mesh,
        rec_lattice,
        is_shift,
    )?;

    for i in 0..num_bz_map {
        if dense_bz_map[i] == num_bz_map {
            bz_map[i] = usize::MAX; // 对应 C 中的 -1 (size_t)
        } else {
            bz_map[i] = dense_bz_map[i];
        }
    }

    Ok(num_bzgp)
}

/// 对原始网格地址应用旋转，获取所有旋转后的双倍网格点索引。
pub(crate) fn get_dense_grid_points_by_rotations(
    rot_grid_points: &mut [usize],
    address_orig: &[i32; 3],
    rot_reciprocal: &[Mat3I],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
) -> Result<(), SymError> {
    kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    if rot_grid_points.len() < rot_reciprocal.len() {
        return Err(SymError::ArraySizeShortage);
    }
    let mut address_double_orig = [0i32; 3];
    kgrid::get_grid_address_double_mesh(&mut address_double_orig, address_orig, mesh, is_shift)?;
    for (output, rotation) in rot_grid_points
        .iter_mut()
        .zip(rot_reciprocal)
        .take(rot_reciprocal.len())
    {
        let address_double = mat_multiply_matrix_vector_i3(rotation, &address_double_orig);
        *output = kgrid::get_dense_grid_point_double_mesh(&address_double, mesh)?;
    }
    Ok(())
}

/// 对原始网格地址应用旋转，获取旋转后在 BZ 映射中的双倍网格点索引。
pub(crate) fn get_dense_bz_grid_points_by_rotations(
    rot_grid_points: &mut [usize],
    address_orig: &[i32; 3],
    rot_reciprocal: &[Mat3I],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    bz_map: &[usize],
) -> Result<(), SymError> {
    let total = kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    let num_bz_map = total.checked_mul(8).ok_or(SymError::ArraySizeShortage)?;
    if rot_grid_points.len() < rot_reciprocal.len() || bz_map.len() < num_bz_map {
        return Err(SymError::ArraySizeShortage);
    }
    let mut address_double_orig = [0i32; 3];
    let bzmesh = [
        mesh[0].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
        mesh[1].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
        mesh[2].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
    ];
    kgrid::get_grid_address_double_mesh(&mut address_double_orig, address_orig, mesh, is_shift)?;
    for (output, rotation) in rot_grid_points
        .iter_mut()
        .zip(rot_reciprocal)
        .take(rot_reciprocal.len())
    {
        let address_double = mat_multiply_matrix_vector_i3(rotation, &address_double_orig);
        let bz_index = kgrid::get_dense_grid_point_double_mesh(&address_double, &bzmesh)?;
        *output = bz_map[bz_index];
    }
    Ok(())
}

// --- Internal Logic ---

pub(crate) fn negate_rotation(mut rotation: Mat3I) -> Result<Mat3I, SymError> {
    for entry in rotation.iter_mut().flatten() {
        *entry = entry.checked_neg().ok_or(SymError::InvalidInput)?;
    }
    Ok(rotation)
}

/// 获取倒易空间点群。
pub(crate) fn get_point_group_reciprocal(
    rotations: &[Mat3I],
    is_time_reversal: i32,
) -> Result<Vec<Mat3I>, SymError> {
    // 整群对求逆封闭，故 {Wᵀ} = {W⁻ᵀ}，逐个操作则不一定相同。
    let mut actions = Vec::new();
    for rotation in rotations {
        let action = mat_transpose_matrix_i3(rotation);
        if !actions.contains(&action) {
            actions.push(action);
        }
    }
    if is_time_reversal != 0 {
        for i in 0..actions.len() {
            let primed = negate_rotation(actions[i])?;
            if !actions.contains(&primed) {
                actions.push(primed);
            }
        }
    }
    Ok(actions)
}

fn preserves_qpoints(action: &Mat3I, qpoints: &[[f64; 3]], tolerance: f64) -> bool {
    qpoints.iter().all(|qpoint| {
        let image = mat_multiply_matrix_vector_id3(action, qpoint);
        qpoints
            .iter()
            .any(|candidate| (0..3).all(|i| mat_rem1(image[i] - candidate[i]).abs() < tolerance))
    })
}

pub(crate) fn checked_mesh_actions(
    input: impl Iterator<Item = Result<Mat3I, SymError>>,
) -> Result<Vec<Mat3I>, SymError> {
    // The 3D crystallographic bound applies to distinct signed actions, not Seitz entries.
    const MAX_POINT_GROUP_ORDER: usize = 48;
    let mut actions = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for action in input {
        let action = action?;
        if !seen.insert(action.map(|row| row.map(i128::from))) {
            continue;
        }
        if seen.len() > MAX_POINT_GROUP_ORDER || mat_get_determinant_i3_wide(&action).abs() != 1 {
            return Err(SymError::InvalidInput);
        }
        actions.push(action);
    }
    if actions.is_empty() {
        return Err(SymError::InvalidInput);
    }

    // A finite closed subset of GL(3,Z) contains inverses, so {Aᵀ} = {A⁻ᵀ} for A = ±W.
    for left in &seen {
        for right in &seen {
            let product: [[i128; 3]; 3] = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    left[i][0] * right[0][j] + left[i][1] * right[1][j] + left[i][2] * right[2][j]
                })
            });
            if !seen.contains(&product) {
                return Err(SymError::InvalidInput);
            }
        }
    }
    Ok(actions)
}

fn get_dense_ir_reciprocal_mesh(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    rot_reciprocal: &[Mat3I],
) -> Result<usize, SymError> {
    let total = kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    if grid_address.len() < total || ir_mapping_table.len() < total {
        return Err(SymError::ArraySizeShortage);
    }
    if check_mesh_symmetry(mesh, is_shift, rot_reciprocal) {
        get_dense_ir_reciprocal_mesh_normal(
            grid_address,
            ir_mapping_table,
            mesh,
            is_shift,
            rot_reciprocal,
        )
    } else {
        get_dense_ir_reciprocal_mesh_distortion(
            grid_address,
            ir_mapping_table,
            mesh,
            is_shift,
            rot_reciprocal,
        )
    }
}

/// 普通网格约化（适用于正交或高对称性网格）
fn get_dense_ir_reciprocal_mesh_normal(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    rot_reciprocal: &[Mat3I],
) -> Result<usize, SymError> {
    kgrid::get_all_grid_addresses(grid_address, mesh)?;

    let total_pts = kgrid::validate_mesh(mesh)?;

    // Serial implementation matching the currently supported feature set.
    for i in 0..total_pts {
        let mut address_double = [0; 3];
        kgrid::get_grid_address_double_mesh(&mut address_double, &grid_address[i], mesh, is_shift)?;

        ir_mapping_table[i] = i;

        for rot in rot_reciprocal {
            let address_double_rot = mat_multiply_matrix_vector_i3(rot, &address_double);
            let grid_point_rot =
                kgrid::get_dense_grid_point_double_mesh(&address_double_rot, mesh)?;

            if grid_point_rot < ir_mapping_table[i] {
                ir_mapping_table[i] = grid_point_rot;
                break;
            }
        }
    }

    get_dense_num_ir(ir_mapping_table, total_pts)
}

/// 畸变网格约化（适用于非正交网格或低对称性）
fn get_dense_ir_reciprocal_mesh_distortion(
    grid_address: &mut [[i32; 3]],
    ir_mapping_table: &mut [usize],
    mesh: &[i32; 3],
    is_shift: &[i32; 3],
    rot_reciprocal: &[Mat3I],
) -> Result<usize, SymError> {
    kgrid::get_all_grid_addresses(grid_address, mesh)?;

    let divisor = [
        i64::from(mesh[1]) * i64::from(mesh[2]),
        i64::from(mesh[2]) * i64::from(mesh[0]),
        i64::from(mesh[0]) * i64::from(mesh[1]),
    ];
    let total_pts = kgrid::validate_mesh(mesh)?;

    for i in 0..total_pts {
        let mut address_double = [0; 3];
        kgrid::get_grid_address_double_mesh(&mut address_double, &grid_address[i], mesh, is_shift)?;

        // Each scaled component is bounded by MAX_GRID_POINTS, so three i32 products fit i64.
        let mut long_address_double = [0i64; 3];
        for j in 0..3 {
            long_address_double[j] = address_double[j] as i64 * divisor[j];
        }

        ir_mapping_table[i] = i;

        for rot in rot_reciprocal {
            let mut long_address_double_rot = [0i64; 3];
            for (k, rotated) in long_address_double_rot.iter_mut().enumerate() {
                *rotated = rot[k][0] as i64 * long_address_double[0]
                    + rot[k][1] as i64 * long_address_double[1]
                    + rot[k][2] as i64 * long_address_double[2];
            }

            let mut indivisible = false;
            let mut address_double_rot = [0; 3];

            for k in 0..3 {
                if long_address_double_rot[k] % divisor[k] != 0 {
                    indivisible = true;
                    break;
                }
                // A large basis change can overflow i32 before reduction modulo two mesh lengths.
                let coordinate = long_address_double_rot[k] / divisor[k];
                address_double_rot[k] = i32::try_from(coordinate)
                    .unwrap_or_else(|_| (coordinate % (2 * i64::from(mesh[k]))) as i32);

                if (address_double_rot[k] % 2 != 0 && is_shift[k] == 0)
                    || (address_double_rot[k] % 2 == 0 && is_shift[k] == 1)
                {
                    indivisible = true;
                    break;
                }
            }

            if indivisible {
                continue;
            }

            let grid_point_rot =
                kgrid::get_dense_grid_point_double_mesh(&address_double_rot, mesh)?;

            if grid_point_rot < ir_mapping_table[i] {
                ir_mapping_table[i] = grid_point_rot;
                break;
            }
        }
    }

    get_dense_num_ir(ir_mapping_table, total_pts)
}

/// 统计不可约点数量并进行路径压缩
fn get_dense_num_ir(ir_mapping_table: &mut [usize], total_pts: usize) -> Result<usize, SymError> {
    if ir_mapping_table.len() < total_pts {
        return Err(SymError::ArraySizeShortage);
    }
    let mut num_ir = 0;

    for (i, &representative) in ir_mapping_table.iter().take(total_pts).enumerate() {
        if representative == i {
            num_ir += 1;
        }
    }

    // Full path compression: a single lookup is insufficient when symmetry
    // discovery creates chains such as 5 -> 3 -> 1 -> 0.
    let representatives = ir_mapping_table[..total_pts].to_vec();
    for representative in &mut ir_mapping_table[..total_pts] {
        let mut root = *representative;
        while representatives[root] != root {
            root = representatives[root];
        }
        *representative = root;
    }

    Ok(num_ir)
}

fn relocate_dense_bz_grid_address(
    bz_grid_address: &mut [[i32; 3]],
    bz_map: &mut [usize],
    grid_address: &[[i32; 3]],
    mesh: &[i32; 3],
    rec_lattice: &[[f64; 3]; 3],
    is_shift: &[i32; 3],
) -> Result<usize, SymError> {
    let total_num_gp = kgrid::validate_mesh(mesh)?;
    kgrid::validate_shift(is_shift)?;
    if rec_lattice.iter().flatten().any(|value| !value.is_finite())
        || mat_get_determinant_d3(rec_lattice).abs() <= f64::EPSILON
    {
        return Err(SymError::InvalidInput);
    }

    let num_bzmesh = total_num_gp
        .checked_mul(8)
        .ok_or(SymError::ArraySizeShortage)?;
    if bz_grid_address.len() < num_bzmesh
        || bz_map.len() < num_bzmesh
        || grid_address.len() < total_num_gp
    {
        return Err(SymError::ArraySizeShortage);
    }
    let tolerance = get_tolerance_for_bz_reduction(rec_lattice, mesh);
    let bzmesh = [
        mesh[0].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
        mesh[1].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
        mesh[2].checked_mul(2).ok_or(SymError::ArraySizeShortage)?,
    ];

    // 初始化 bz_map
    bz_map[..num_bzmesh].fill(num_bzmesh);

    let mut boundary_num_gp = 0usize;

    for (i, address) in grid_address.iter().take(total_num_gp).enumerate() {
        let mut distance = [0.0; KPT_NUM_BZ_SEARCH_SPACE];

        // 计算到所有邻近点的距离
        for (j, value) in distance.iter_mut().enumerate() {
            let mut q_vector = [0.0; 3];
            for k in 0..3 {
                let coordinate =
                    i64::from(address[k]) + i64::from(BZ_SEARCH_SPACE[j][k]) * i64::from(mesh[k]);
                q_vector[k] =
                    (coordinate * 2 + i64::from(is_shift[k])) as f64 / (mesh[k] as f64) / 2.0;
            }
            let q_vec_rec = mat_multiply_matrix_vector_d3(rec_lattice, &q_vector);
            *value = mat_norm_squared_d3(&q_vec_rec);
        }

        // 找到最小距离
        let mut min_distance = distance[0];
        let mut min_index = 0;
        for (j, &value) in distance.iter().enumerate().skip(1) {
            if value < min_distance {
                min_distance = value;
                min_index = j;
            }
        }

        // 标记所有在容差范围内的点（处理边界点）
        for (j, &value) in distance.iter().enumerate() {
            if value < min_distance + tolerance {
                let gp = if j == min_index {
                    i
                } else {
                    boundary_num_gp
                        .checked_add(total_num_gp)
                        .ok_or(SymError::ArraySizeShortage)?
                };
                if gp >= bz_grid_address.len() {
                    return Err(SymError::ArraySizeShortage);
                }

                let mut bz_address_double = [0; 3];
                for k in 0..3 {
                    let coordinate = i64::from(address[k])
                        + i64::from(BZ_SEARCH_SPACE[j][k]) * i64::from(mesh[k]);
                    bz_grid_address[gp][k] =
                        i32::try_from(coordinate).map_err(|_| SymError::InvalidInput)?;
                    let doubled = coordinate * 2 + i64::from(is_shift[k]);
                    bz_address_double[k] =
                        i32::try_from(doubled).map_err(|_| SymError::InvalidInput)?;
                }

                let bzgp = kgrid::get_dense_grid_point_double_mesh(&bz_address_double, &bzmesh)?;
                bz_map[bzgp] = gp;

                if j != min_index {
                    boundary_num_gp += 1;
                }
            }
        }
    }

    boundary_num_gp
        .checked_add(total_num_gp)
        .ok_or(SymError::ArraySizeShortage)
}

fn get_tolerance_for_bz_reduction(rec_lattice: &[[f64; 3]; 3], mesh: &[i32; 3]) -> f64 {
    let mut length = [0.0; 3];
    for (i, value) in length.iter_mut().enumerate() {
        *value = rec_lattice.iter().map(|row| row[i] * row[i]).sum::<f64>()
            / ((mesh[i] as f64) * (mesh[i] as f64));
    }

    let tolerance = length.into_iter().fold(f64::NEG_INFINITY, f64::max);
    tolerance * 0.01
}

/// 快路只适用于交换等间距、等偏移轴的带符号置换；其它情况逐点检查网格相容性。
fn check_mesh_symmetry(mesh: &[i32; 3], is_shift: &[i32; 3], rot_reciprocal: &[Mat3I]) -> bool {
    rot_reciprocal.iter().all(|rotation| {
        rotation.iter().enumerate().all(|(i, row)| {
            row.iter().map(|&v| i64::from(v).abs()).sum::<i64>() == 1
                && row
                    .iter()
                    .enumerate()
                    .all(|(j, &v)| v == 0 || (mesh[i] == mesh[j] && is_shift[i] == is_shift[j]))
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reciprocal_group_keeps_first_occurrences_then_new_primed_partners() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let mirror = [[1, 0, 0], [0, 1, 0], [0, 0, -1]];
        let twofold = [[-1, 0, 0], [0, -1, 0], [0, 0, 1]];
        let rotations = [mirror, identity, mirror, twofold];
        assert_eq!(
            get_point_group_reciprocal(&rotations, 1).unwrap(),
            [mirror, identity, twofold, inversion]
        );
    }

    #[test]
    fn test_check_mesh_symmetry() {
        let mesh = [4, 4, 4];
        let shift = [0, 0, 0];
        let mut rot = vec![[[0; 3]; 3]; 1];
        // Identity
        rot[0] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

        assert!(check_mesh_symmetry(&mesh, &shift, &rot));
    }

    #[test]
    fn test_get_irreducible_reciprocal_mesh_simple() {
        // 简单的 2x2x2 网格，无位移，只有恒等操作
        let mesh = [2, 2, 2];
        let shift = [0, 0, 0];
        let mut rot = vec![[[0; 3]; 3]; 1];
        rot[0] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

        let mut grid_address = vec![[0; 3]; 8];
        let mut map = vec![0; 8];

        let num_ir =
            get_irreducible_reciprocal_mesh(&mut grid_address, &mut map, &mesh, &shift, &rot)
                .unwrap();

        // 由于只有恒等操作，每个点都是不可约的
        assert_eq!(num_ir, 8);
        for (i, &representative) in map.iter().enumerate() {
            assert_eq!(representative, i);
        }
    }

    #[test]
    fn mesh_buffers_are_checked_before_indexing() {
        let mesh = [2, 2, 2];
        let shift = [0, 0, 0];
        let mut rot = vec![[[0; 3]; 3]; 1];
        rot[0] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

        let mut short_grid = vec![[0; 3]; 7];
        let mut map = vec![0; 8];
        assert!(matches!(
            get_irreducible_reciprocal_mesh(&mut short_grid, &mut map, &mesh, &shift, &rot,),
            Err(SymError::ArraySizeShortage)
        ));

        let mut no_points = [];
        assert!(matches!(
            get_dense_grid_points_by_rotations(&mut no_points, &[0, 0, 0], &rot, &mesh, &shift,),
            Err(SymError::ArraySizeShortage)
        ));
    }

    #[test]
    fn irreducible_mapping_is_fully_path_compressed() {
        let mut mapping = vec![0, 0, 1, 2, 4, 4];
        let count = get_dense_num_ir(&mut mapping, 6).unwrap();
        assert_eq!(count, 2);
        assert_eq!(mapping, vec![0, 0, 0, 0, 4, 4]);
    }
}
