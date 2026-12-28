use cryspglib::coordinates::{InputCell, KPoint};
use cryspglib::exact::Phase;
use cryspglib::mathfunc::{Mat3, Mat3I};
use cryspglib::mesh::{HalfShift, Mesh};
use cryspglib::{
    SymError, SymmetryOps, dense_bz_grid_points_by_rotations, dense_grid_points_by_rotations,
    relocate_bz_grid_address, stabilized_reciprocal_mesh,
};

const ID: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const CUBIC: Mat3 = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

fn pair(rotation: Mat3I, primed: bool) -> SymmetryOps {
    SymmetryOps::from_parallel(&[ID, rotation], &[[0.; 3]; 2], &[false, primed]).unwrap()
}

#[test]
fn dimensions_and_half_steps_are_checked_before_allocation() {
    assert_eq!(HalfShift::try_from([0; 3]).unwrap(), HalfShift::NONE);
    for bits in [[2, 0, 0], [0, -1, 0], [0, 0, i32::MAX]] {
        assert_eq!(HalfShift::try_from(bits), Err(SymError::InvalidInput));
    }
    let mesh = |dims| Mesh::try_new(dims, HalfShift::NONE);
    for dims in [[0, 1, 1], [1, -1, 1], [1, 1, i32::MIN]] {
        assert_eq!(mesh(dims), Err(SymError::InvalidInput));
    }
    assert_eq!(mesh([100; 3]).unwrap().size(), 1_000_000);
    for dims in [[1_000_001, 1, 1], [i32::MAX; 3]] {
        assert_eq!(mesh(dims), Err(SymError::ArraySizeShortage));
    }
}

#[test]
fn all_half_shifts_match_full_roots_weights_and_exact_phases() {
    let ops = SymmetryOps::from_database(517).unwrap();
    let dims = [4, 3, 5];
    let t = [i64::MIN, i64::MAX, -7];
    for mask in 0..8 {
        let bits = std::array::from_fn(|i| (mask >> i) & 1);
        let mesh = Mesh::try_new(dims, HalfShift::try_from(bits).unwrap()).unwrap();
        let raw = ops.irreducible_mesh(dims, bits).unwrap();
        let reduced = mesh.reduce(&ops).unwrap();
        assert_eq!(reduced.mesh().dimensions(), dims);
        assert_eq!(reduced.mesh().shift().bits(), bits);
        assert_eq!(reduced.num_ir(), raw.num_ir);
        reduced.with_scope(|g| {
            assert_eq!(g.points().len(), mesh.size());
            assert_eq!(g.representatives().count(), raw.num_ir);
            let mut counts = vec![0; mesh.size()];
            for (i, p) in g.points().enumerate() {
                assert_eq!(p.index(), i);
                let k = g.momentum(p);
                assert_eq!(k.address(), raw.grid_addresses[i]);
                assert_eq!(g.at_address(k.address()), p);
                let r = g.representative(p);
                assert_eq!(r.point().index(), raw.mapping_table[i]);
                assert_eq!(g.representative(r.point()), r);
                counts[r.point().index()] += 1;
                let expected =
                    std::array::from_fn(|j| (2 * raw.grid_addresses[i][j] + bits[j], 2 * dims[j]));
                assert_eq!(k.fractions(), expected);
                let approx: KPoint<InputCell> = k.approximate();
                assert_eq!(
                    approx.components(),
                    expected.map(|(n, d)| f64::from(n) / f64::from(d))
                );
                let mut phase = Phase::ONE;
                for ((n, d), exponent) in expected.into_iter().zip(t) {
                    let axis = Phase::from_turns(n.into(), d.into()).unwrap();
                    phase = phase.checked_mul(axis.pow(exponent.into())).unwrap();
                }
                assert_eq!(k.bloch_phase(t), phase);
            }
            for r in g.representatives() {
                assert_eq!(g.multiplicity(r), counts[r.point().index()]);
                assert!(g.multiplicity(r) > 0);
            }
            assert_eq!(g.at_address([i32::MIN, i32::MAX, 0]).index(), 4);
        });
        let exported = reduced.into_raw();
        assert_eq!(exported.mapping_table, raw.mapping_table);
        assert_eq!(exported.grid_addresses, raw.grid_addresses);
        assert_eq!(exported.num_ir, raw.num_ir);
    }
}

#[test]
fn unequal_axes_and_shifts_skip_off_grid_images_instead_of_rounding() {
    let swap = pair([[0, 1, 0], [1, 0, 0], [0, 0, 1]], false);
    let uneven = Mesh::try_new([4, 2, 1], HalfShift::NONE).unwrap();
    let reduced = uneven.reduce(&swap).unwrap();
    reduced.with_scope(|g| {
        let roots: Vec<_> = g
            .points()
            .map(|p| g.representative(p).point().index())
            .collect();
        assert_eq!(roots, [0, 1, 2, 3, 2, 5, 6, 7]);
        assert_eq!(g.momentum(g.at_address([0, 1, 0])).fractions()[1], (2, 4));
    });
    let shifted = Mesh::try_new([3, 3, 1], HalfShift::new([true, false, false])).unwrap();
    assert_eq!(shifted.reduce(&swap).unwrap().num_ir(), 9);
}

#[test]
fn stabilizer_preserves_operation_grading_and_the_whole_q_set() {
    let primed_mirror = pair([[1, 0, 0], [0, 1, 0], [0, 0, -1]], true);
    let signed = [ID, [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]];
    let mesh = Mesh::try_new([4, 3, 5], HalfShift::new([true, false, true])).unwrap();
    let x = [0.25, 0., 0.];
    for (q, expected) in [
        (vec![], 30),
        (vec![[0., 0., 0.25]], 30),
        (vec![x], 60),
        (vec![x, [0.75, 0., 0.]], 30),
    ] {
        let points: Vec<_> = q.iter().map(|&k| KPoint::try_new(k).unwrap()).collect();
        let reduced = mesh.stabilized(&primed_mirror, &points).unwrap();
        let raw = stabilized_reciprocal_mesh([4, 3, 5], [1, 0, 1], false, &signed, &q).unwrap();
        assert_eq!(reduced.num_ir(), expected);
        assert_eq!(reduced.num_ir(), raw.num_ir);
        let export = reduced.into_raw();
        assert_eq!(export.mapping_table, raw.mapping_table);
        assert_eq!(export.grid_addresses, raw.grid_addresses);
    }
    let translated = KPoint::try_new([f64::MAX, 0., -0.25]).unwrap();
    let shifted_q = mesh.stabilized(&primed_mirror, &[translated]).unwrap();
    assert_eq!(shifted_q.num_ir(), 30);
}

#[test]
fn reject_incomplete_signed_groups_and_tolerance_split_stabilizers() {
    let mesh = Mesh::try_new([3, 3, 1], HalfShift::NONE).unwrap();
    let c3 = [[0, -1, 0], [1, -1, 0], [0, 0, 1]];
    let q = |x| KPoint::try_new([x, 0., 0.]).unwrap();
    for invalid in [
        SymmetryOps::default(),
        pair(c3, false),
        pair([[0; 3]; 3], false),
        pair([[1, i32::MIN, 0], [0, -1, 0], [0, 0, 1]], true),
    ] {
        assert_eq!(mesh.reduce(&invalid).unwrap_err(), SymError::InvalidInput);
        for qs in [&[][..], &[q(0.25)]] {
            assert_eq!(
                mesh.stabilized(&invalid, qs).unwrap_err(),
                SymError::InvalidInput
            );
        }
    }
    let rotations = [ID, c3, [[-1, 1, 0], [-1, 0, 0], [0, 0, 1]]];
    let group = SymmetryOps::from_parallel(&rotations, &[[0.; 3]; 3], &[false; 3]).unwrap();
    let reduce = |x| mesh.stabilized(&group, &[q(x)]);
    assert_eq!(reduce(0.001).unwrap_err(), SymError::InvalidInput);
    assert_eq!(reduce(0.0005).unwrap().num_ir(), 5);
    assert_eq!(reduce(0.01 / 7.).unwrap().num_ir(), 9);
}

#[test]
fn large_shear_keeps_the_small_reciprocal_residual() {
    let w = [[1, 1 << 30, 0], [0, -1, 0], [0, 0, 1]];
    let ops = pair(w, false);
    let dims = [1, 1 << 18, 1];
    let mesh = Mesh::try_new(dims, HalfShift::NONE).unwrap();
    // Wᵀq − q has second component ±2²⁹ − 2y, compared to 0.01 / (2¹⁸ + 2).
    for (e, expected) in [(-25, 262144), (-26, 131073)] {
        let q = [0.5, 2f64.powi(e), 0.];
        let typed = mesh
            .stabilized(&ops, &[KPoint::try_new(q).unwrap()])
            .unwrap();
        assert_eq!(typed.num_ir(), expected);
        let raw = stabilized_reciprocal_mesh(dims, [0; 3], false, &[ID, w], &[q]).unwrap();
        assert_eq!(raw.num_ir, expected);
    }
}

#[test]
fn wide_actions_use_scaled_integer_images_and_stabilize_beyond_i32() {
    let mesh = Mesh::try_new([5, 5, 1], HalfShift::NONE).unwrap();
    let a = i32::MAX - 1;
    let ops = pair([[a, a + 1, 0], [1 - a, -a, 0], [0, 0, 1]], false);
    mesh.reduce(&ops).unwrap().with_scope(|g| {
        for p in g.points() {
            let i = p.index();
            let (x, y) = (i % 5, i / 5);
            let image = x + 5 * ((2 * x + 5 - y) % 5);
            assert_eq!(g.representative(p).point().index(), i.min(image));
        }
    });
    let skew = pair([[1, 0, 0], [i32::MIN, -1, 0], [i32::MIN, 0, -1]], false);
    let q = KPoint::try_new([-0.5, 0.5, 0.5]).unwrap();
    // The x image is −2³¹ − 1/2, still congruent to the original x.
    let fixed = mesh.stabilized(&skew, &[q]).unwrap();
    assert_eq!(fixed.num_ir(), 15);
    assert_eq!(
        fixed.into_raw().mapping_table,
        mesh.reduce(&skew).unwrap().into_raw().mapping_table
    );
}

#[test]
fn dense_rotations_rescale_axes_distinguish_bz_sides_and_reject_off_grid_images() {
    let turns = [
        ID,
        [[0, 1, 0], [-1, 0, 0], ID[2]],
        [[0, -1, 0], ID[0], ID[2]],
    ];
    let slots: Vec<_> = (0..72).collect();
    let full = |p, dims, s| dense_grid_points_by_rotations(p, &turns, dims, s);
    let bz = |p, dims, s| dense_bz_grid_points_by_rotations(p, &turns, dims, s, &slots);
    // The centered source is (0, +1/2, 0). The two rotations give opposite faces.
    assert_eq!(full([0, -1, 0], [4, 2, 1], [0; 3]).unwrap(), [4, 2, 2]);
    assert_eq!(bz([0, -1, 0], [4, 2, 1], [0; 3]).unwrap(), [8, 2, 6]);
    for (dims, shift) in [
        ([3, 2, 1], [0; 3]),
        ([4, 2, 1], [0; 3]),
        ([3, 3, 1], [1, 0, 0]),
    ] {
        assert_eq!(full([1, 0, 0], dims, shift), Err(SymError::InvalidInput));
        assert_eq!(bz([1, 0, 0], dims, shift), Err(SymError::InvalidInput));
    }
}

#[test]
fn dense_rotations_widen_both_the_starting_address_and_the_products() {
    let wide = |a| [[1, a, 0], [0, -1, 0], ID[2]];
    let rotations = [wide(i32::MAX), wide(i32::MIN)];
    let slots: Vec<_> = (0..200).collect();
    let dims = [5, 5, 1];
    let p = [0, 1, 0];
    let full = dense_grid_points_by_rotations(p, &rotations, dims, [0; 3]).unwrap();
    let bz = dense_bz_grid_points_by_rotations(p, &rotations, dims, [0; 3], &slots).unwrap();
    assert_eq!(full, [22, 22]);
    assert_eq!(bz, [97, 92]);
    let extreme = [i32::MIN, i32::MAX, 0];
    let shift = [1, 1, 0];
    let signs = [ID, ID.map(|row| row.map(|x| -x))];
    let full = dense_grid_points_by_rotations(extreme, &signs, dims, shift).unwrap();
    let bz = dense_bz_grid_points_by_rotations(extreme, &signs, dims, shift, &slots).unwrap();
    assert_eq!(full, [12, 12]);
    assert_eq!(bz, [22, 77]);
}

#[test]
fn bz_boundary_images_and_empty_slots_match_the_legacy_prefix() -> Result<(), SymError> {
    let ops = SymmetryOps::from_database(1).unwrap();
    let skew = [[1., 0.25, -0.2], [0., 1.1, 0.125], [0., 0., 1.5]];
    for (dims, bits, lattice) in [([2; 3], [0; 3], CUBIC), ([4, 3, 2], [1, 0, 1], skew)] {
        let mesh = Mesh::try_new(dims, HalfShift::try_from(bits).unwrap()).unwrap();
        let reduced = mesh.reduce(&ops).unwrap();
        let old = ops.irreducible_mesh(dims, bits).unwrap();
        let raw = relocate_bz_grid_address(&old.grid_addresses, dims, &lattice, bits).unwrap();
        reduced.with_bz(&lattice, |bz| {
            let g = bz.grid();
            assert_eq!(bz.points().len(), raw.num_bz);
            assert!(raw.num_bz < raw.grid_addresses.len());
            for p in g.points() {
                assert_eq!(bz.source(bz.primary(p)), p);
            }
            for (i, p) in bz.points().enumerate() {
                let k = bz.momentum(p);
                assert_eq!(p.index(), i);
                assert_eq!(k.address(), raw.grid_addresses[i]);
                assert_eq!(bz.at_address(k.address()), Some(p));
                let source = g.momentum(bz.source(p));
                let t = [i64::MAX, -3, i64::MIN];
                assert_eq!(k.bloch_phase(t), source.bloch_phase(t));
            }
            let [nx, ny, _] = dims.map(|d| 2 * d);
            for (i, &expected) in raw.bz_map.iter().enumerate() {
                let j = i as i32;
                let address = [j % nx, j / nx % ny, j / (nx * ny)];
                let result = bz.at_address(address).map(|p| p.index());
                assert_eq!(result, (expected != usize::MAX).then_some(expected));
            }
            if lattice == CUBIC {
                assert_eq!(bz.points().len(), 27);
                assert!(bz.at_address([2, 0, 0]).is_none());
                let left = bz.at_address([-1, 0, 0]).unwrap();
                let right = bz.at_address([1, 0, 0]).unwrap();
                assert_ne!(left, right);
                assert_eq!(bz.source(left), bz.source(right));
                assert_eq!(bz.momentum(left).approximate().components(), [-0.5, 0., 0.]);
            }
        })?;
    }
    Ok(())
}

#[test]
fn singular_nonfinite_and_ambiguous_bz_results_do_not_open_a_scope() {
    let ops = SymmetryOps::from_database(1).unwrap();
    let mesh = Mesh::try_new([1; 3], HalfShift::NONE).unwrap();
    let reduced = mesh.reduce(&ops).unwrap();
    let relocate = |basis: Mat3| reduced.with_bz(&basis, |_| panic!("unexpected BZ view"));
    for scale in [0., f64::NAN, f64::INFINITY, 1e-300] {
        assert_eq!(
            relocate([CUBIC[0], CUBIC[1], [0., 0., scale]]),
            Err(SymError::InvalidInput)
        );
    }
    assert_eq!(
        relocate([CUBIC[0], CUBIC[0], CUBIC[2]]),
        Err(SymError::InvalidInput)
    );
    let singular = [[1., 2., 3.], [1., 2., 3.], [2., 3., 5.]].map(|r| r.map(|v| 1e11 * v));
    assert_eq!(relocate(singular), Err(SymError::InvalidInput));
    let ambiguous = [CUBIC[0], CUBIC[1], [0., 0., 0.01]];
    assert_eq!(relocate(ambiguous), Err(SymError::MathFailed));
    let too_many = [CUBIC[0], [0., 0.01, 0.], [0., 0., 0.01]];
    assert_eq!(relocate(too_many), Err(SymError::ArraySizeShortage));
    let shifted = Mesh::try_new([1; 3], HalfShift::new([true, false, false])).unwrap();
    let huge = [[f64::MAX, 0., 0.], CUBIC[1], CUBIC[2]];
    let invalid = shifted.reduce(&ops).unwrap().with_bz(&huge, |_| ());
    assert!(invalid.is_err());
}
