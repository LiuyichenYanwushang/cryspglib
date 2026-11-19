//! Native scalar gamma sources in Pmm2, Pmc2_1 and Pcc2.

use super::{LittleCharacterTable, LittleOperation, PhysicalLineSource};

type Offset = [(i128, i128); 3];
const GAMMA: Offset = [(0, 1), (0, 1), (0, 1)];
const X: Offset = [(1, 2), (0, 1), (0, 1)];
const Y: Offset = [(0, 1), (1, 2), (0, 1)];
const XY: Offset = [(1, 2), (1, 2), (0, 1)];

const fn operations(sg: u8, mx: i32, my: i32) -> [LittleOperation; 4] {
    // Native irtranslation equals Seitz translation. The shared kernel thus
    // evaluates the full t, including the axial half-translation.
    let c2_half = sg == 26;
    let mx_half = sg == 27;
    let my_half = sg != 25;
    [
        LittleOperation {
            element: "x,y,z",
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: ["0", "0", "0"],
            character: [1, 0],
        },
        LittleOperation {
            element: if c2_half { "-x,-y,z+1/2" } else { "-x,-y,z" },
            rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
            translation: ["0", "0", if c2_half { "1/2" } else { "0" }],
            character: [mx * my, 0],
        },
        LittleOperation {
            element: if mx_half { "-x,y,z+1/2" } else { "-x,y,z" },
            rotation: [[-1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: ["0", "0", if mx_half { "1/2" } else { "0" }],
            character: [mx, 0],
        },
        LittleOperation {
            element: if my_half { "x,-y,z+1/2" } else { "x,-y,z" },
            rotation: [[1, 0, 0], [0, -1, 0], [0, 0, 1]],
            translation: ["0", "0", if my_half { "1/2" } else { "0" }],
            character: [my, 0],
        },
    ]
}

macro_rules! source {
    ($sg:literal, $pir:literal, $cir:literal, $label:literal, $seed:literal, $family:literal, $offset:ident, $mx:expr, $my:expr) => {
        PhysicalLineSource {
            label: $label,
            pir_irnumber: $pir,
            seed_irnumber: $cir,
            dimension: 2,
            offset: $offset,
            seed: &LittleCharacterTable {
                space_group: $sg,
                label: $seed,
                k_label: $family,
                direction: ["0", "0", "1"],
                dimension: 1,
                operations: &operations($sg, $mx, $my),
            },
        }
    };
}

// PIR and CIR number spaces are independent, including at equal wave vectors.
pub(super) static SOURCES: &[PhysicalLineSource] = &[
    source!(25, 711, 761, "LD1LE1", "LD1", "LD", GAMMA, 1, 1),
    source!(25, 712, 762, "LD2LE2", "LD2", "LD", GAMMA, -1, -1),
    source!(25, 713, 763, "LD3LE3", "LD3", "LD", GAMMA, 1, -1),
    source!(25, 714, 764, "LD4LE4", "LD4", "LD", GAMMA, -1, 1),
    source!(25, 755, 805, "Q1QA1", "Q1", "Q", XY, 1, 1),
    source!(25, 756, 806, "Q2QA2", "Q2", "Q", XY, -1, -1),
    source!(25, 757, 807, "Q3QA3", "Q3", "Q", XY, 1, -1),
    source!(25, 758, 808, "Q4QA4", "Q4", "Q", XY, -1, 1),
    source!(25, 761, 811, "G1GA1", "G1", "G", X, 1, 1),
    source!(25, 762, 812, "G2GA2", "G2", "G", X, -1, -1),
    source!(25, 763, 813, "G3GA3", "G3", "G", X, 1, -1),
    source!(25, 764, 814, "G4GA4", "G4", "G", X, -1, 1),
    source!(25, 765, 815, "H1HA1", "H1", "H", Y, 1, 1),
    source!(25, 766, 816, "H2HA2", "H2", "H", Y, -1, -1),
    source!(25, 767, 817, "H3HA3", "H3", "H", Y, 1, -1),
    source!(25, 768, 818, "H4HA4", "H4", "H", Y, -1, 1),
    source!(26, 786, 836, "LD1LE1", "LD1", "LD", GAMMA, 1, 1),
    source!(26, 787, 837, "LD2LE2", "LD2", "LD", GAMMA, -1, -1),
    source!(26, 788, 838, "LD3LE3", "LD3", "LD", GAMMA, 1, -1),
    source!(26, 789, 839, "LD4LE4", "LD4", "LD", GAMMA, -1, 1),
    source!(26, 821, 880, "Q1QA1", "Q1", "Q", XY, 1, 1),
    source!(26, 822, 881, "Q2QA2", "Q2", "Q", XY, -1, -1),
    source!(26, 823, 882, "Q3QA3", "Q3", "Q", XY, 1, -1),
    source!(26, 824, 883, "Q4QA4", "Q4", "Q", XY, -1, 1),
    source!(26, 826, 886, "G1GA1", "G1", "G", X, 1, 1),
    source!(26, 827, 887, "G2GA2", "G2", "G", X, -1, -1),
    source!(26, 828, 888, "G3GA3", "G3", "G", X, 1, -1),
    source!(26, 829, 889, "G4GA4", "G4", "G", X, -1, 1),
    source!(26, 830, 890, "H1HA1", "H1", "H", Y, 1, 1),
    source!(26, 831, 891, "H2HA2", "H2", "H", Y, -1, -1),
    source!(26, 832, 892, "H3HA3", "H3", "H", Y, 1, -1),
    source!(26, 833, 893, "H4HA4", "H4", "H", Y, -1, 1),
    source!(27, 851, 911, "LD1LE1", "LD1", "LD", GAMMA, 1, 1),
    source!(27, 852, 912, "LD2LE2", "LD2", "LD", GAMMA, -1, -1),
    source!(27, 853, 913, "LD3LE3", "LD3", "LD", GAMMA, 1, -1),
    source!(27, 854, 914, "LD4LE4", "LD4", "LD", GAMMA, -1, 1),
    source!(27, 884, 955, "Q1QA1", "Q1", "Q", XY, 1, 1),
    source!(27, 885, 956, "Q2QA2", "Q2", "Q", XY, -1, -1),
    source!(27, 886, 957, "Q3QA3", "Q3", "Q", XY, 1, -1),
    source!(27, 887, 958, "Q4QA4", "Q4", "Q", XY, -1, 1),
    source!(27, 889, 961, "G1GA1", "G1", "G", X, 1, 1),
    source!(27, 890, 962, "G2GA2", "G2", "G", X, -1, -1),
    source!(27, 891, 963, "G3GA3", "G3", "G", X, 1, -1),
    source!(27, 892, 964, "G4GA4", "G4", "G", X, -1, 1),
    source!(27, 893, 965, "H1HA1", "H1", "H", Y, 1, 1),
    source!(27, 894, 966, "H2HA2", "H2", "H", Y, -1, -1),
    source!(27, 895, 967, "H3HA3", "H3", "H", Y, 1, -1),
    source!(27, 896, 968, "H4HA4", "H4", "H", Y, -1, 1),
];
