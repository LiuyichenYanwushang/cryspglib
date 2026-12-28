use cryspglib::characters::{CharacterError, WignerType, bloch::WaveVector};
use cryspglib::exact::{ExactComplex, Phase};
use cryspglib::mesh::{HalfShift, Mesh};
use cryspglib::spin_group::{
    CollinearAction, CollinearMoments, SpinOperation, SpinTolerances, validate_collinear_spin_group,
};
use cryspglib::{
    Crystal,
    OperationKind::{Antiunitary, Unitary},
    SymmetryOp, SymmetryOps, ValidatedMagneticOperationSet,
};

const ID: [[i32; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const FLIP: [[i32; 3]; 3] = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]];

#[test]
fn screw_characters_are_square_roots_of_the_translation_phase()
-> Result<(), Box<dyn std::error::Error>> {
    let ops = SymmetryOps::from_database(6)?;
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    let grid = Mesh::try_new([1, 3, 1], HalfShift::NONE)?.reduce(&ops)?;
    let k = grid.with_scope(|s| WaveVector::from(s.momentum(s.at_address([0, 1, 0]))));
    assert_eq!(k, WaveVector::new([0, 4, 0], 3)?);
    set.with_scope(|g| {
        let screw = g.elements().find(|&x| x != g.identity()).unwrap();
        g.with_bloch_characters(k, |t| {
            assert_eq!((t.order(), t.period(), t.rows().len()), (2, 3, 2));
            assert!(t.corepresentations().is_none());
            let x = t.element(screw).unwrap();
            let xx = t.product(x, x);
            assert_eq!(xx.rep(), t.identity());
            assert_eq!(xx.cell_shift(), [0, 1, 0]);
            assert_eq!(xx.factor(), Phase::from_turns(1, 3)?);
            let s = t.linear(x).unwrap();
            for r in t.rows() {
                let z = r.character(s);
                assert_eq!(z.checked_mul(z)?, xx.factor().exact_value().unwrap());
            }
            for n in [1, 4] {
                let root = Phase::from_turns(n, 6)?.exact_value().unwrap();
                assert!(t.rows().any(|r| r.character(s) == root));
            }
            Ok(())
        })?;
        assert!(matches!(
            g.with_bloch_characters(WaveVector::new([0, 1, 0], 5)?, |_| Ok(())),
            Err(CharacterError::UnsupportedMultiplier { order: 5, .. })
        ));
        g.with_bloch_characters(WaveVector::new([1, 0, 0], 5)?, |t| {
            assert_eq!(t.order(), 1);
            assert!(t.element(screw).is_none());
            Ok(())
        })
    })?;
    Ok(())
}

#[test]
fn filtered_errors_refer_to_the_original_operations() -> Result<(), Box<dyn std::error::Error>> {
    let ops = SymmetryOps {
        operations: vec![
            SymmetryOp::new(FLIP, [0.; 3], Unitary),
            SymmetryOp::new(ID, [0.; 3], Unitary),
            SymmetryOp::new(ID, [0.5, 0., 0.], Unitary),
            SymmetryOp::new(FLIP, [0.5, 0., 0.], Unitary),
        ],
    };
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    let k = WaveVector::new([1, 0, 0], 5)?;
    assert_eq!(
        set.with_scope(|g| g.with_bloch_characters(k, |_| Ok(()))),
        Err(CharacterError::UnsupportedMultiplier {
            left: 2,
            right: 2,
            order: 5
        })
    );
    Ok(())
}

#[test]
fn a_partial_primed_little_group_pairs_opposite_half_translations()
-> Result<(), Box<dyn std::error::Error>> {
    let mirror = [[1, 0, 0], [0, -1, 0], [0, 0, 1]];
    let mut operations = Vec::new();
    for r in [ID, mirror] {
        for kind in [Unitary, Antiunitary] {
            for x in [0., 0.5] {
                operations.push(SymmetryOp::new(r, [x, 0., 0.], kind));
            }
        }
    }
    let set =
        ValidatedMagneticOperationSet::try_from_symmetry_ops(&SymmetryOps { operations }, 1e-8)?;
    let k = WaveVector::new([3, 2, 0], 6)?;
    set.with_scope(|g| {
        g.with_bloch_characters(k, |t| {
            assert_eq!((t.order(), t.period(), t.rows().len()), (4, 2, 2));
            let x = t
                .elements()
                .find(|&x| x != t.identity() && t.kind(x) == Unitary)
                .unwrap();
            let h = t.linear(x).unwrap();
            assert_eq!(t.product(x, x).factor(), Phase::NEG_ONE);
            let mut coreps = t.corepresentations().unwrap();
            assert_eq!(coreps.len(), 1);
            let pair = coreps.next().unwrap();
            assert_eq!((pair.kind(), pair.dimension()), (WignerType::C, 2));
            assert_eq!(pair.character(h)?, ExactComplex::ZERO);
            for sign in [-1, 1] {
                let value = ExactComplex::I.checked_scale(sign)?;
                assert!(pair.restriction().any(|row| row.character(h) == value));
            }
            Ok(())
        })
    })?;
    Ok(())
}

#[test]
fn commuting_rotations_anticommute_at_the_zone_corner() -> Result<(), Box<dyn std::error::Error>> {
    let ops = SymmetryOps::from_database(115)?;
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    set.with_scope(|g| {
        g.with_bloch_characters(WaveVector::GAMMA, |t| {
            assert_eq!(t.rows().len(), 4);
            assert!(t.rows().all(|r| r.dimension() == 1));
            Ok(())
        })?;
        g.with_bloch_characters(WaveVector::new([1; 3], 2)?, |t| {
            assert_eq!(t.rows().len(), 1);
            let row = t.rows().next().unwrap();
            assert_eq!(row.dimension(), 2);
            let mut opposite = false;
            for x in t.elements() {
                if x != t.identity() {
                    assert_eq!(row.character(t.linear(x).unwrap()), ExactComplex::ZERO);
                }
                for y in t.elements() {
                    let (xy, yx) = (t.product(x, y), t.product(y, x));
                    assert_eq!(xy.rep(), yx.rep());
                    opposite |= xy.factor() != yx.factor();
                }
            }
            assert!(opposite);
            Ok(())
        })
    })?;
    Ok(())
}

#[test]
fn anti_translation_has_a_momentum_dependent_wigner_sign() -> Result<(), Box<dyn std::error::Error>>
{
    let mut ops = SymmetryOps::from_magnetic_database(3)?;
    ops.operations.reverse();
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    for (k, kind, phase) in [
        (WaveVector::GAMMA, WignerType::A, Phase::ONE),
        (
            WaveVector::new([0, 0, 1], 2)?,
            WignerType::B,
            Phase::NEG_ONE,
        ),
    ] {
        set.with_scope(|g| {
            g.with_bloch_characters(k, |t| {
                let a = t.element(g.antiunitary_coset().next().unwrap()).unwrap();
                assert!(t.linear(a).is_none());
                assert_eq!(t.product(a, a).factor(), phase);
                let mut coreps = t.corepresentations().unwrap();
                assert_eq!(coreps.len(), 1);
                let c = coreps.next().unwrap();
                assert_eq!(c.kind(), kind);
                assert_eq!(c.dimension(), if kind == WignerType::A { 1 } else { 2 });
                assert_eq!(c.restriction().count(), c.dimension());
                assert_eq!(
                    c.character(t.linear(t.identity()).unwrap())?,
                    ExactComplex::from_integer(c.dimension() as i64)
                );
                Ok(())
            })
        })?;
    }
    set.with_scope(|g| {
        g.with_bloch_characters(WaveVector::new([0, 0, 1], 3)?, |t| {
            assert!(t.corepresentations().is_none());
            assert_eq!(t.order(), 1);
            Ok(())
        })
    })?;
    Ok(())
}

#[test]
fn primed_reflection_conjugates_a_nonreal_multiplier() -> Result<(), Box<dyn std::error::Error>> {
    let ops = SymmetryOps {
        operations: vec![
            SymmetryOp::new(FLIP, [0.; 3], Antiunitary),
            SymmetryOp::new(ID, [0.5, 0., 0.], Unitary),
            SymmetryOp::new(ID, [0.; 3], Unitary),
            SymmetryOp::new(FLIP, [0.5, 0., 0.], Antiunitary),
        ],
    };
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8)?;
    let k = WaveVector::new([1, 0, 0], 3)?;
    set.with_scope(|g| {
        g.with_bloch_characters(k, |t| {
            assert_eq!(t.order(), 4);
            assert_eq!(t.period(), 3);
            let mut coreps = t.corepresentations().unwrap();
            assert_eq!(coreps.len(), 2);
            assert!(coreps.all(|c| c.kind() == WignerType::A));
            let mut nonreal = false;
            for x in t.elements() {
                for y in t.elements() {
                    for z in t.elements() {
                        let xy = t.product(x, y);
                        let yz = t.product(y, z);
                        let lhs = xy.factor().checked_mul(t.product(xy.rep(), z).factor())?;
                        let rhs = t.product(x, yz.rep()).factor();
                        let factor = if t.kind(x) == Antiunitary {
                            yz.factor().conjugate()
                        } else {
                            yz.factor()
                        };
                        assert_eq!(lhs, rhs.checked_mul(factor)?);
                        nonreal |= factor != yz.factor();
                    }
                }
            }
            assert!(nonreal);
            Ok(())
        })
    })?;
    Ok(())
}

#[test]
fn a_closed_quotient_does_not_prove_its_shift_cocycle() -> Result<(), Box<dyn std::error::Error>> {
    let ops = SymmetryOps {
        operations: vec![
            SymmetryOp::new(ID, [0.; 3], Unitary),
            SymmetryOp::new([[1, 0, 0], [1, -1, 0], [0, 0, 1]], [0.35, 0., 0.], Unitary),
        ],
    };
    let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 0.4)?;
    set.with_scope(|g| {
        g.with_characters(|t| {
            assert_eq!(t.order(), 2);
            Ok(())
        })?;
        assert!(matches!(
            g.with_bloch_characters(WaveVector::GAMMA, |_| Ok(())),
            Err(CharacterError::InvalidCellShift { .. })
        ));
        Ok::<_, CharacterError>(())
    })?;
    Ok(())
}

#[test]
fn a_spin_group_keeps_the_unreduced_identity_representative()
-> Result<(), Box<dyn std::error::Error>> {
    let crystal = Crystal::new(ID.map(|r| r.map(f64::from)), vec![[0.; 3]], vec![26])?;
    let ops = [Unitary, Antiunitary].map(|kind| SpinOperation {
        rotation: ID,
        translation: [1., 0., 0.],
        action: CollinearAction::Preserve,
        kind,
    });
    let group = validate_collinear_spin_group(
        &crystal,
        CollinearMoments::Signed(&[1.]),
        &ops,
        SpinTolerances::default(),
    )?;
    group.with_scope(|g| {
        g.with_bloch_characters(WaveVector::new([1, 0, 0], 2)?, |t| {
            let e = t.identity();
            let lift = t.product(e, e);
            assert_eq!(
                lift.cell_shift(),
                g.product(g.identity(), g.identity()).cell_shift()
            );
            assert_eq!(lift.factor(), Phase::NEG_ONE);
            let row = t.rows().next().unwrap();
            assert_eq!(
                row.character(t.linear(e).unwrap()),
                ExactComplex::from_integer(-1)
            );
            assert_eq!(
                t.corepresentations().unwrap().next().unwrap().kind(),
                WignerType::A
            );
            Ok(())
        })
    })?;
    Ok(())
}
