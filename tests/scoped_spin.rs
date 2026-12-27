//! External oracle for the scoped coplanar SSG. The chain sites carry an
//! affine action i -> s*i + k (mod n); no multiplication table is the oracle.

use cryspglib::Crystal;
use cryspglib::spin_group::scoped::{Elem, Full, Product, Spatial, Spin};
use cryspglib::spin_group::{
    CoplanarAction, CoplanarSpinSpaceGroup, SpinOperation, SpinTolerances,
    detect_coplanar_spin_space_group, validate_coplanar_spin_space_group,
};

const LATTICE: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]];
type Op = SpinOperation<CoplanarAction>;

// Same three-site 120-degree chain as the public coplanar detection tests.
fn fixture() -> (Crystal, Vec<[f64; 3]>) {
    let crystal = Crystal::new(
        LATTICE,
        vec![[0.0; 3], [1.0 / 3.0, 0.0, 0.0], [2.0 / 3.0, 0.0, 0.0]],
        vec![26; 3],
    )
    .unwrap();
    let moments = (0..3)
        .map(|i| {
            let angle = std::f64::consts::TAU * f64::from(i) / 3.0;
            [angle.cos(), angle.sin(), 0.0]
        })
        .collect();
    (crystal, moments)
}

fn key(op: &Op, n: i32) -> (i32, i32, bool) {
    let s = op.rotation[0][0];
    assert_eq!(op.rotation, [[s, 0, 0], [0, s, 0], [0, 0, s]]);
    let step = (op.translation[0] * f64::from(n)).round() as i32;
    (s, step.rem_euclid(n), op.kind.is_antiunitary())
}

fn full_indices<'id>(elements: impl Iterator<Item = Elem<'id, Full>>) -> Vec<usize> {
    elements.map(|x| x.index()).collect()
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
}

fn check_chain(
    ssg: &CoplanarSpinSpaceGroup,
    crystal: &Crystal,
    moments: &[[f64; 3]],
    lifts: usize,
) {
    let n = i32::try_from(moments.len()).unwrap();
    let keys: Vec<_> = ssg.operations().iter().map(|op| key(op, n)).collect();
    assert_eq!(ssg.len(), 2 * moments.len() * lifts);
    assert_eq!(ssg.spatial_space_group().len(), 2 * moments.len());
    // On two sites +i and -i induce the same permutation and spin matrix.
    let spin_order = if n == 2 { 2 * lifts } else { ssg.len() };
    assert_eq!(ssg.spin_point_group().len(), spin_order);
    for s in [-1, 1] {
        for k in 0..n {
            assert!(keys.contains(&(s, k, false)));
            assert_eq!(keys.contains(&(s, k, true)), lifts == 2);
        }
    }
    let fiber = |s, k| {
        keys.iter()
            .enumerate()
            .filter_map(|(i, &(t, l, _))| ((s, k) == (t, l)).then_some(i))
            .collect::<Vec<_>>()
    };
    ssg.with_scope(|g| {
        assert_eq!(
            full_indices(g.elements()),
            (0..ssg.len()).collect::<Vec<_>>()
        );
        let e = g.identity();
        assert_eq!(keys[e.index()], (1, 0, false));
        let kernel = full_indices(g.kernel());
        assert_eq!(kernel, fiber(1, 0));
        for x in g.elements() {
            let (s, k, anti) = keys[x.index()];
            let inv = g.inverse(x);
            assert_eq!(keys[inv.index()], (s, (-s * k).rem_euclid(n), anti));
            assert_eq!(g.product(x, inv).rep(), e);
            assert_eq!(g.product(inv, x).rep(), e);
            let px = g.spatial(x);
            let ax = g.spin(x);
            let op = g.operation(x);
            assert_eq!(op, &ssg.operations()[x.index()]);
            let spatial = ssg.spatial_space_group().operations()[px.index()];
            assert_eq!(spatial.rotation, op.rotation);
            for (a, b) in spatial.translation.into_iter().zip(op.translation) {
                assert!((a - b - (a - b).round()).abs() < 1e-6);
            }
            let spin = ssg.spin_point_group().operations()[ax.index()];
            assert_eq!(spin.kind, op.kind);
            assert_eq!(spin.action.matrix(), op.action.matrix());
            let expected = fiber(s, k);
            assert_eq!(full_indices(g.lifts(px)), expected);
            // Lifts retain input order; only the two translated cosets may permute it.
            for mut coset in [
                full_indices(g.kernel().map(|h| g.product(x, h).rep())),
                full_indices(g.kernel().map(|h| g.product(h, x).rep())),
            ] {
                coset.sort_unstable();
                assert_eq!(coset, expected);
            }
            for y in g.elements() {
                let (t, l, other_anti) = keys[y.index()];
                let same_space = (s, k) == (t, l);
                assert_eq!(px == g.spatial(y), same_space);
                assert_eq!(
                    kernel.contains(&g.product(inv, y).rep().index()),
                    same_space
                );
                let same_spin = k == l && (s == t || n == 2) && anti == other_anti;
                assert_eq!(ax == g.spin(y), same_spin);
                let xy = g.product(x, y).rep();
                let composed = (s * t, (k + s * l).rem_euclid(n), anti ^ other_anti);
                assert_eq!(keys[xy.index()], composed);
                assert_eq!(g.spatial_product(px, g.spatial(y)), g.spatial(xy));
                assert_eq!(g.spin_product(ax, g.spin(y)), g.spin(xy));
            }
        }
    });
    check_atoms(ssg, crystal, moments);
    check_products(ssg);
}

fn check_atoms(ssg: &CoplanarSpinSpaceGroup, crystal: &Crystal, moments: &[[f64; 3]]) {
    let basis = ssg.order().plane_basis();
    let positions = crystal.positions();
    let n = i32::try_from(moments.len()).unwrap();
    ssg.with_scope(|g| {
        for x in g.elements() {
            let op = g.operation(x);
            let (s, k, _) = key(op, n);
            let atoms = g.atom_mappings(x);
            assert_eq!(atoms.len(), moments.len());
            for (i, atom) in atoms.iter().enumerate() {
                let target = (s * i as i32 + k).rem_euclid(n) as usize;
                assert_eq!(atom.target, target);
                // A is already the net action, including for anti-unitary lifts.
                let m = moments[i];
                let [u, v] = basis.map(|b| b[0] * m[0] + b[1] * m[1] + b[2] * m[2]);
                let [a, b] = op.action.matrix().map(|row| row[0] * u + row[1] * v);
                for (j, t) in op.translation.into_iter().enumerate() {
                    let delta = f64::from(s) * positions[i][j] + t - positions[target][j];
                    assert_eq!(atom.cell_shift[j], delta.round() as i64);
                    close(atom.position_residual[j], delta - delta.round());
                    assert!(atom.position_residual[j].abs() < 1e-6);
                    let predicted = a * basis[0][j] + b * basis[1][j];
                    close(atom.moment_residual[j], moments[target][j] - predicted);
                    assert!(atom.moment_residual[j].abs() < 1e-6);
                }
            }
        }
    });
}

fn action_defect(x: &Op, y: &Op, xy: &Op) -> f64 {
    let [p, q] = y.action.matrix();
    let mut defect = 0.0_f64;
    for ([u, v], row) in x.action.matrix().into_iter().zip(xy.action.matrix()) {
        for (j, value) in row.into_iter().enumerate() {
            defect = defect.max((u * p[j] + v * q[j] - value).abs());
        }
    }
    defect
}

fn check_products(ssg: &CoplanarSpinSpaceGroup) {
    ssg.with_scope(|g| {
        for x in g.elements() {
            let a = g.operation(x);
            let sign = a.rotation[0][0]; // W = sign * I on both fixtures.
            for y in g.elements() {
                let xy = g.product(x, y);
                let b = g.operation(y);
                let c = g.operation(xy.rep());
                close(xy.action_residual(), action_defect(a, b, c));
                assert!(xy.action_residual() < 1e-6);
                for (j, t) in a.translation.into_iter().enumerate() {
                    let delta = t + f64::from(sign) * b.translation[j] - c.translation[j];
                    assert_eq!(xy.cell_shift()[j], delta.round() as i64);
                    close(xy.translation_residual()[j], delta - delta.round());
                }
                for (h, p) in g.atom_mappings(y).iter().zip(g.atom_mappings(xy.rep())) {
                    let f = g.atom_mappings(x)[h.target];
                    assert_eq!(f.target, p.target);
                    for j in 0..3 {
                        assert_eq!(
                            f.cell_shift[j] + i64::from(sign) * h.cell_shift[j],
                            p.cell_shift[j] + xy.cell_shift()[j]
                        );
                        close(
                            f.position_residual[j] + f64::from(sign) * h.position_residual[j],
                            p.position_residual[j] + xy.translation_residual()[j],
                        );
                    }
                }
                for z in g.elements() {
                    let yz = g.product(y, z);
                    let left = g.product(xy.rep(), z);
                    let right = g.product(x, yz.rep());
                    assert_eq!(left.rep(), right.rep());
                    // Test integer and fractional cocycles separately, not just their sum.
                    for j in 0..3 {
                        assert_eq!(
                            xy.cell_shift()[j] + left.cell_shift()[j],
                            i64::from(sign) * yz.cell_shift()[j] + right.cell_shift()[j]
                        );
                        close(
                            xy.translation_residual()[j] + left.translation_residual()[j],
                            f64::from(sign) * yz.translation_residual()[j]
                                + right.translation_residual()[j],
                        );
                    }
                }
            }
        }
    });
}

#[test]
fn scoped_elements_and_borrowed_products_are_one_machine_word() {
    let word = size_of::<usize>();
    assert_eq!(size_of::<Elem<'_, Full>>(), word);
    assert_eq!(size_of::<Elem<'_, Spatial>>(), word);
    assert_eq!(size_of::<Elem<'_, Spin>>(), word);
    assert_eq!(size_of::<Product<'_>>(), word);
}

#[test]
fn three_site_chain_and_reordered_lifts_obey_the_same_affine_law() {
    let (crystal, moments) = fixture();
    let tol = SpinTolerances::default();
    let detected = detect_coplanar_spin_space_group(&crystal, &moments, tol).unwrap();
    check_chain(&detected, &crystal, &moments, 2);

    let mut ops = detected.operations().to_vec();
    ops.sort_by_key(|op| {
        let (s, k, anti) = key(op, 3);
        (s, k, !anti) // interleave the two lifts, anti-unitary first
    });
    assert_ne!(ops.as_slice(), detected.operations());
    let reordered = validate_coplanar_spin_space_group(&crystal, &moments, &ops, tol).unwrap();
    assert_eq!(reordered.operations(), ops.as_slice());
    check_chain(&reordered, &crystal, &moments, 2);

    ops.retain(|op| op.kind.is_unitary());
    let unitary = validate_coplanar_spin_space_group(&crystal, &moments, &ops, tol).unwrap();
    check_chain(&unitary, &crystal, &moments, 1);
}

#[test]
fn kernel_is_a_fiber_of_full_elements_even_when_the_spin_projection_folds() {
    let crystal = Crystal::new(LATTICE, vec![[0.0; 3], [0.5, 0.0, 0.0]], vec![26; 2]).unwrap();
    let moments = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let tol = SpinTolerances::default();
    let detected = detect_coplanar_spin_space_group(&crystal, &moments, tol).unwrap();
    let mut ops = detected.operations().to_vec();
    ops.sort_by_key(|op| matches!(key(op, 2), (1, 0, _)));
    let reordered = validate_coplanar_spin_space_group(&crystal, &moments, &ops, tol).unwrap();
    // Both full indices are outside the entire four-element spin image.
    assert_eq!(reordered.with_scope(|g| full_indices(g.kernel())), [6, 7]);
    check_chain(&reordered, &crystal, &moments, 2);
}

#[test]
fn noncanonical_identity_preserves_nonzero_witnesses() {
    let (crystal, moments) = fixture();
    let tol = SpinTolerances::default();
    let detected = detect_coplanar_spin_space_group(&crystal, &moments, tol).unwrap();
    let mut ops = detected.operations().to_vec();
    let identity = ops
        .iter_mut()
        .find(|op| key(op, 3) == (1, 0, false))
        .unwrap();
    let d = 1e-7_f64;
    identity.translation = [2.0 + d, -1.0 - 2.0 * d, 3.0 + 3.0 * d];
    let (s, c) = d.sin_cos();
    identity.action = CoplanarAction::from_matrix([[c, -s], [s, c]]);
    let shifted = validate_coplanar_spin_space_group(&crystal, &moments, &ops, tol).unwrap();
    check_chain(&shifted, &crystal, &moments, 2);
    shifted.with_scope(|g| {
        let ee = g.product(g.identity(), g.identity());
        assert_eq!(ee.cell_shift(), [2, -1, 3]);
        for (actual, expected) in ee
            .translation_residual()
            .into_iter()
            .zip([d, -2.0 * d, 3.0 * d])
        {
            close(actual, expected);
        }
        close(ee.action_residual(), d);
    });
}

// E and a reflection fixing both sites. Their independent spins fix the
// action on the order plane, so the spatial image must have order two.
fn reflection_projection(
    lattice: [[f64; 3]; 3],
    rotation: [[i32; 3]; 3],
    shift: f64,
    position: f64,
) -> Result<CoplanarSpinSpaceGroup, cryspglib::spin_group::CoplanarSpinSpaceGroupError> {
    let x = shift * 0.5;
    let cell = Crystal::new(lattice, vec![[x, 0., 0.], [x, 0., 0.5]], vec![1, 2]).unwrap();
    let operations = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]], rotation]
        .into_iter()
        .zip([0., shift])
        .map(|(rotation, t)| Op {
            rotation,
            translation: [t, 0., 0.],
            kind: cryspglib::OperationKind::Unitary,
            action: CoplanarAction::IDENTITY,
        })
        .collect::<Vec<_>>();
    validate_coplanar_spin_space_group(
        &cell,
        &[[1., 0., 0.], [0., 1., 0.]],
        &operations,
        SpinTolerances {
            position,
            ..SpinTolerances::default()
        },
    )
}

#[test]
fn projection_does_not_erase_a_small_but_resolved_offset() {
    let t = 2.0_f64.powi(-41);
    let lattice = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let reflection = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]];
    for (input, expected) in [(t, t), (-t, 1. - t)] {
        let ssg = reflection_projection(lattice, reflection, input, 1e-13).unwrap();
        ssg.with_scope(|g| {
            let s = g.spatial(g.elements().nth(1).unwrap());
            let r = ssg.spatial_space_group().operations()[s.index()];
            assert_eq!(r.translation, [expected, 0., 0.]);
            assert_eq!(g.spatial_product(s, s), g.spatial(g.identity()));
        });
    }
}

#[test]
fn projection_checks_loss_when_rounding_up_to_one() {
    use cryspglib::spin_group::{CoplanarSpinSpaceGroupError, SpinGroupError};
    let t = -2.0_f64.powi(-55);
    let lattice = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let reflection = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]];
    assert!(reflection_projection(lattice, reflection, t, 1e-13).is_ok());
    assert!(
        matches!(reflection_projection(lattice, reflection, t, 1e-18),
            Err(CoplanarSpinSpaceGroupError::SpinGroup(SpinGroupError::NumericalRange{context})) if context.contains("normalizing a spatial representative")
        )
    );
}

#[test]
fn projection_allows_cancellation_in_a_skew_basis() {
    // W^2 = I, L W = diag(1,-1,1) L, but W_11^2 alone exceeds i32::MAX.
    let ssg = reflection_projection(
        [[50001., 49999., 0.], [50000., 50000., 0.], [0., 0., 1.]],
        [[50000, 49999, 0], [-50001, -50000, 0], [0, 0, 1]],
        0.,
        1e-5,
    )
    .unwrap();
    ssg.with_scope(|g| {
        let s = g.spatial(g.elements().nth(1).unwrap());
        assert_ne!(s, g.spatial(g.identity()));
        assert_eq!(g.spatial_product(s, s), g.spatial(g.identity()));
    });
}
