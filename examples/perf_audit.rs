use std::hint::black_box;
use std::time::{Duration, Instant};

#[cfg(feature = "irrep")]
use cryspglib::irrep::LabelConvention;
#[cfg(feature = "irrep")]
use cryspglib::irrep::query::{
    format_character_table, format_isotropy_table, irreps_with_subgroup,
};
use cryspglib::spin_group::{
    CollinearMoments, SpinTolerances, coplanar_spin_space_group, detect_collinear_spin_group,
    detect_coplanar_spin_group, detect_coplanar_spin_space_group,
    identify_collinear_spin_space_group, validate_coplanar_spin_group,
};
use cryspglib::{CellChoice, Crystal, Idealization, SpaceGroupType};

fn bench<T>(name: &str, iterations: usize, mut run: impl FnMut() -> T) -> Duration {
    // warm up
    black_box(run());
    let start = Instant::now();
    for _ in 0..iterations {
        black_box(run());
    }
    let elapsed = start.elapsed();
    let per_iter = elapsed / iterations as u32;
    println!("{name:<28} total={elapsed:>12?} per_iter={per_iter:>12?} n={iterations}");
    elapsed
}

fn fcc() -> Crystal {
    Crystal::new(
        [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
        ],
        vec![13, 13, 13, 13],
    )
    .unwrap()
}

fn bcc_afm() -> Crystal {
    Crystal::new(
        [[2.87, 0.0, 0.0], [0.0, 2.87, 0.0], [0.0, 0.0, 2.87]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
    )
    .unwrap()
    .with_magnetic(vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]])
    .unwrap()
}

fn coplanar_fixture() -> (Crystal, Vec<[f64; 3]>) {
    let crystal = Crystal::new(
        [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
        vec![
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 0.0, 0.0],
            [2.0 / 3.0, 0.0, 0.0],
        ],
        vec![26, 26, 26],
    )
    .unwrap();
    let angles = [
        0.0,
        2.0 * std::f64::consts::PI / 3.0,
        4.0 * std::f64::consts::PI / 3.0,
    ];
    let moments = angles
        .into_iter()
        .map(|angle| [angle.cos(), angle.sin(), 0.0])
        .collect();
    (crystal, moments)
}

fn coplanar_helix(sites: usize) -> (Crystal, Vec<[f64; 3]>) {
    let crystal = Crystal::new(
        [[1.0, 0.0, 0.0], [0.17, 1.37, 0.0], [0.23, 0.31, 1.91]],
        (0..sites)
            .map(|k| [k as f64 / sites as f64, 0.0, 0.0])
            .collect(),
        vec![26; sites],
    )
    .unwrap();
    let moments = (0..sites)
        .map(|k| {
            let angle = 2.0 * std::f64::consts::PI * k as f64 / sites as f64;
            [angle.cos(), angle.sin(), 0.0]
        })
        .collect();
    (crystal, moments)
}

fn collinear_fixture() -> (Crystal, CollinearMoments<'static>) {
    let crystal = Crystal::new(
        [[2.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
        vec![26, 26],
    )
    .unwrap();
    static MOMENTS: [f64; 2] = [2.0, -2.0];
    (crystal, CollinearMoments::Signed(&MOMENTS))
}

fn main() {
    let fcc = fcc();
    let bcc = bcc_afm();
    let (coplanar_crystal, coplanar_moments) = coplanar_fixture();
    let (collinear_crystal, collinear_moments) = collinear_fixture();
    let tol = SpinTolerances::default();

    bench("dataset_fcc4", 100, || {
        fcc.analyze().dataset().unwrap().spacegroup_number
    });
    bench("symmetry_fcc4", 100, || {
        fcc.analyze().symmetry().unwrap().len()
    });
    bench("magnetic_bcc2", 100, || {
        bcc.analyze().magnetic_dataset().unwrap().uni_number
    });
    bench("standardize_fcc4", 50, || {
        fcc.analyze()
            .standardize(CellChoice::Primitive, Idealization::Refine)
            .unwrap()
            .natom()
    });
    bench("delaunay_fcc4", 100, || {
        fcc.delaunay_reduce(1e-5).unwrap()[0][0]
    });
    bench("mesh_fcc4_8", 20, || {
        fcc.analyze()
            .irreducible_mesh([8, 8, 8], [0, 0, 0], true)
            .unwrap()
            .num_ir
    });

    bench("coplanar_detect_fixture", 200, || {
        detect_coplanar_spin_group(&coplanar_crystal, &coplanar_moments, tol)
            .unwrap()
            .len()
    });
    bench("coplanar_validate_fixture", 200, || {
        let group = detect_coplanar_spin_group(&coplanar_crystal, &coplanar_moments, tol).unwrap();
        validate_coplanar_spin_group(
            &coplanar_crystal,
            &coplanar_moments,
            group.operations(),
            tol,
        )
        .unwrap()
        .len()
    });
    bench("coplanar_ssg_fixture", 200, || {
        let ssg =
            detect_coplanar_spin_space_group(&coplanar_crystal, &coplanar_moments, tol).unwrap();
        ssg.spatial_space_group().len() + ssg.spin_point_group().len()
    });
    bench("coplanar_ssg_build_fixture", 200, || {
        let group = detect_coplanar_spin_group(&coplanar_crystal, &coplanar_moments, tol).unwrap();
        coplanar_spin_space_group(&coplanar_crystal, &group)
            .unwrap()
            .len()
    });
    let (helix24_crystal, helix24_moments) = coplanar_helix(24);
    bench("coplanar_detect_helix24", 20, || {
        detect_coplanar_spin_group(&helix24_crystal, &helix24_moments, tol)
            .unwrap()
            .len()
    });
    let (helix48_crystal, helix48_moments) = coplanar_helix(48);
    bench("coplanar_detect_helix48", 5, || {
        detect_coplanar_spin_group(&helix48_crystal, &helix48_moments, tol)
            .unwrap()
            .len()
    });

    bench("collinear_detect_afm", 500, || {
        detect_collinear_spin_group(&collinear_crystal, collinear_moments, tol)
            .unwrap()
            .len()
    });
    bench("collinear_identify", 10, || {
        let group =
            detect_collinear_spin_group(&collinear_crystal, collinear_moments, tol).unwrap();
        identify_collinear_spin_space_group(&collinear_crystal, &group)
            .unwrap()
            .identifier()
            .len()
    });

    #[cfg(feature = "irrep")]
    {
        bench("irreps_with_subgroup_sg1", 5, || {
            irreps_with_subgroup(1, LabelConvention::Cdml).len()
        });
        bench("character_table_sg221", 100, || {
            format_character_table(221, 0, 0, 0, 1).len()
        });
        bench("isotropy_table_sg221", 100, || {
            format_isotropy_table(221, 0, 0, 0, 1).len()
        });
    }
    bench("spacegroup_type_all_hall", 20, || {
        let mut sum = 0usize;
        for hall in 1..=530 {
            sum += SpaceGroupType::from_hall(hall).unwrap().number;
        }
        sum
    });
}
