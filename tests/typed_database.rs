use cryspglib::database::{DatabaseOperation, TRANSLATION_DENOMINATOR, UniHall};
use cryspglib::mathfunc::mat_get_determinant_i3;
use cryspglib::{HallNumber, LayerHallNumber, OperationKind, SymmetryOps, UniNumber};
use cryspglib::{msg_database as msg, spg_database as spg};

fn reencode<S: Copy>(row: DatabaseOperation<S>) -> i32 {
    let rotation = row.rotation();
    let digits = row.translation_numerator();
    assert_eq!(mat_get_determinant_i3(&rotation).abs(), 1);
    let mut packed = match row.kind() {
        OperationKind::Unitary => 0,
        OperationKind::Antiunitary => 1,
    };
    for n in digits {
        assert!((0..12).contains(&n));
        packed = packed * 12 + n;
    }
    for entry in rotation.into_iter().flatten() {
        assert!((-1..=1).contains(&entry));
        packed = packed * 3 + entry + 1;
    }
    let numerical = row.to_symmetry_op();
    assert_eq!(numerical.rotation, rotation);
    assert_eq!(numerical.kind(), row.kind());
    assert_eq!(numerical.translation, digits.map(|n| f64::from(n) / 12.0));
    packed
}

#[test]
fn arithmetic_classes_follow_the_group_not_the_setting() {
    use cryspglib::{SpaceGroupNumber, SpaceGroupType};
    let mut classes = std::collections::BTreeMap::new();
    for h in 1..=530 {
        let info = SpaceGroupType::from_hall(h).unwrap();
        let class = SpaceGroupNumber::try_from(info.number)
            .unwrap()
            .arithmetic_class();
        assert_eq!(
            info.arithmetic_crystal_class_number,
            i32::from(class.number())
        );
        assert_eq!(info.arithmetic_crystal_class_symbol, class.symbol());
        assert!(!class.symbol().is_empty());
        classes.insert(class.number(), class.symbol());
    }
    assert!(classes.keys().copied().eq(1..=73));
    for (hall, number, symbol) in [
        (1, 1, "1P"),
        (517, 71, "m-3mP"),
        (523, 72, "m-3mF"),
        (530, 73, "m-3mI"),
    ] {
        let info = SpaceGroupType::from_hall(hall).unwrap();
        assert_eq!(
            (
                info.arithmetic_crystal_class_number,
                info.arithmetic_crystal_class_symbol.as_str()
            ),
            (number, symbol)
        );
    }
}

#[test]
fn ordinary_and_layer_rows_cover_the_shared_table_in_order() {
    assert_eq!(TRANSLATION_DENOMINATOR, 12);
    let mut index = 1;
    for number in 1..=530 {
        let hall = HallNumber::try_from(number).unwrap();
        let operations = hall.operations();
        let numeric = SymmetryOps::from_hall_number(hall).unwrap();
        assert_eq!(operations.len(), numeric.len());
        assert_eq!(spg::get_operation_index(number), (operations.len(), index));
        for (row, op) in operations.zip(numeric.iter()) {
            assert_eq!(row.setting(), hall);
            assert_eq!(row.kind(), OperationKind::Unitary);
            assert_eq!(reencode(row), spg::SYMMETRY_OPERATIONS[index]);
            assert_eq!(row.rotation(), op.rotation);
            assert_eq!(row.translation_f64(), op.translation);
            assert_eq!(row.kind(), op.kind());
            index += 1;
        }
    }
    assert_eq!(index, 7389);
    for number in 1..=116 {
        let layer = LayerHallNumber::try_from(number).unwrap();
        let [count, start] = spg::LAYER_SYMMETRY_OPERATION_INDEX[number];
        assert_eq!(start as usize, index);
        assert_eq!(layer.operations().len(), count as usize);
        for row in layer.operations() {
            assert_eq!(row.setting(), layer);
            assert_eq!(row.kind(), OperationKind::Unitary);
            assert_eq!(row.translation_numerator()[2], 0);
            assert_eq!(reencode(row), spg::SYMMETRY_OPERATIONS[index]);
            assert_eq!(
                spg::get_operation_by_index(index),
                Some((row.rotation(), row.translation_f64()))
            );
            index += 1;
        }
    }
    assert_eq!(index, 8147);
    assert_eq!(index, spg::SYMMETRY_OPERATIONS.len());
}

#[test]
fn joint_settings_match_the_reverse_mapping_and_every_magnetic_row() {
    let mut pairs = 0;
    let mut anti = 0;
    let mut visited = vec![false; msg::MAGNETIC_SYMMETRY_OPERATIONS.len()];
    for number in 1..=1651 {
        let uni = UniNumber::try_from(number).unwrap();
        let mut settings = uni.settings();
        let first = uni.first_setting();
        assert_eq!(first.uni(), uni);
        let mut offset = 0;
        for h in 1..=530 {
            let hall = HallNumber::try_from(h).unwrap();
            let [lo, hi] = msg::get_uni_candidates(h).unwrap();
            let pair = UniHall::new(uni, hall);
            assert_eq!(pair.is_some(), (lo..=hi).contains(&number));
            let Some(pair) = pair else { continue };
            assert_eq!(settings.next(), Some(pair));
            assert_eq!(pair.uni(), uni);
            assert_eq!(pair.hall(), hall);
            assert_eq!(pair == first, offset == 0);
            let [count, start] = msg::MAGNETIC_SPACEGROUP_OPERATION_INDEX[number][offset];
            let numeric = SymmetryOps::from_magnetic_database_with_numbers(uni, hall).unwrap();
            assert!(count > 0 && start > 0);
            assert_eq!(pair.operations().len(), count as usize);
            assert_eq!(numeric.len(), count as usize);
            for (i, row) in pair.operations().enumerate() {
                let index = start as usize + i;
                assert!(!visited[index]);
                visited[index] = true;
                assert_eq!(row.setting(), pair);
                assert_eq!(reencode(row), msg::MAGNETIC_SYMMETRY_OPERATIONS[index]);
                assert_eq!(row.rotation(), numeric[i].rotation);
                assert_eq!(row.translation_f64(), numeric[i].translation);
                assert_eq!(row.kind(), numeric[i].kind());
                anti += usize::from(row.kind().is_antiunitary());
            }
            pairs += 1;
            offset += 1;
        }
        assert_eq!(settings.next(), None);
        assert_ne!(offset, 0);
    }
    assert_eq!(pairs, 4479);
    assert_eq!(anti, 34647);
    assert_eq!(visited.len(), 76683);
    assert!(!visited[0] && visited[1..].iter().all(|&seen| seen));
}

#[test]
fn identical_representatives_do_not_erase_their_setting() {
    let left = HallNumber::new(322).unwrap();
    let right = HallNumber::new(324).unwrap();
    assert_eq!(left.operations().len(), right.operations().len());
    for (a, b) in left.operations().zip(right.operations()) {
        assert_eq!(reencode(a), reencode(b));
        assert_ne!(a, b);
    }
}

#[test]
fn sentinels_are_not_settings_or_operations() {
    assert!(spg::get_operation_by_index(0).is_none());
    assert!(spg::get_operation_by_index(8147).is_none());
    assert!(spg::get_operation_by_index(usize::MAX).is_none());
    assert_eq!(spg::get_operation_index(0), (0, 0));
    assert!(spg::get_spacegroup_operations(0).is_none());
    assert_eq!(msg::get_uni_candidates(0), Some([0, 0]));
    assert!(msg::get_uni_candidates(531).is_none());
    assert!(SymmetryOps::from_magnetic_database_with_hall(8, 0).is_err());
    for (u, h) in [(0, 0), (0, 1), (1, 530), (1652, 1), (1, usize::MAX)] {
        assert!(msg::get_spacegroup_operations(u, h).is_none());
        assert!(msg::get_std_transformations(u, h).is_none());
    }
    for u in 1..=1651 {
        let first = UniNumber::try_from(u).unwrap().first_setting();
        let default = msg::get_spacegroup_operations(u, 0).unwrap();
        assert_eq!(default.len(), first.operations().len());
        for (i, row) in first.operations().enumerate() {
            assert_eq!(default.rot[i], row.rotation());
            assert_eq!(default.trans[i], row.translation_f64());
            assert_eq!(default.timerev[i], row.kind().is_antiunitary());
        }
        let alias = msg::get_std_transformations(u, 0).unwrap();
        let explicit = msg::get_std_transformations(u, first.hall().get()).unwrap();
        assert_eq!(alias.rot, explicit.rot);
        assert_eq!(alias.trans, explicit.trans);
    }
}
