//! 空间群确定的主流程。
//!
//! 组合原胞查找、空间群搜索和结构精细化，
//! 通过递减容差的重试机制提高搜索成功率。

use crate::SymError;
use crate::cell::Cell;
use crate::debug;
use crate::primitive::{Primitive, get_primitive};
use crate::refinement::{ExactStructure, get_exact_structure_and_symmetry};
use crate::spacegroup::{Spacegroup, search_spacegroup};

const REDUCE_RATE_OUTER: f64 = 0.9;
const NUM_ATTEMPT_OUTER: i32 = 10;
const REDUCE_RATE: f64 = 0.95;
const ANGLE_REDUCE_RATE: f64 = 0.95;
const NUM_ATTEMPT: i32 = 20;

/// Successful determination; all three stages refer to the same search.
pub struct Determination {
    pub(crate) spacegroup: Spacegroup,
    pub(crate) primitive: Primitive,
    pub(crate) exact_structure: ExactStructure,
}

impl Determination {
    pub fn spacegroup(&self) -> &Spacegroup {
        &self.spacegroup
    }

    pub fn primitive(&self) -> &Primitive {
        &self.primitive
    }

    pub fn refined(&self) -> &ExactStructure {
        &self.exact_structure
    }
}

/// 确定空间群的主入口。
///
/// 先通过 `get_spacegroup_and_primitive` 找到空间群和原胞，
/// 再通过 `get_exact_structure_and_symmetry` 精细化结构。
/// 如果失败，逐步降低容差重试。
pub fn determine_all(
    cell: &Cell,
    hall_number: i32,
    symprec: f64,
    angle_symprec: f64,
) -> Result<Determination, SymError> {
    if !(0..=530).contains(&hall_number) {
        return Err(SymError::SpacegroupSearchFailed);
    }
    cell.validate_search(symprec, angle_symprec)?;
    let mut tolerance = symprec;
    for _ in 0..NUM_ATTEMPT_OUTER {
        if let Ok((mut spacegroup, primitive)) =
            get_spacegroup_and_primitive(cell, hall_number, tolerance, angle_symprec)
        {
            if let Some(exact_structure) =
                get_exact_structure_and_symmetry(&mut spacegroup, &primitive, cell)
            {
                return Ok(Determination {
                    spacegroup,
                    primitive,
                    exact_structure,
                });
            }
            debug::debug_print(format_args!(
                "spglib: get_exact_structure_and_symmetry failed.\n"
            ));
        }
        tolerance *= REDUCE_RATE_OUTER;
    }

    Err(SymError::SpacegroupSearchFailed)
}

/// 在递减容差下寻找空间群和原胞。
fn get_spacegroup_and_primitive(
    cell: &Cell,
    hall_number: i32,
    symprec: f64,
    angle_symprec: f64,
) -> Result<(Spacegroup, Primitive), SymError> {
    debug::debug_print(format_args!(
        "get_spacegroup_and_primitive (tolerance = {}):\n",
        symprec
    ));

    let mut tolerance = symprec;
    let mut angle_tolerance = angle_symprec;

    for attempt in 0..NUM_ATTEMPT {
        if let Ok(primitive) = get_primitive(cell, tolerance, angle_tolerance)
            && let Ok(spacegroup) = search_spacegroup(
                &primitive,
                hall_number,
                primitive.tolerance(),
                primitive.angle_tolerance(),
            )
        {
            return Ok((spacegroup, primitive));
        }

        debug::debug_print(format_args!(
            "spglib: Attempt {} tolerance = {} failed.\n",
            attempt, tolerance
        ));

        tolerance *= REDUCE_RATE;
        if angle_tolerance > 0.0 {
            angle_tolerance *= ANGLE_REDUCE_RATE;
        }
    }

    Err(SymError::SpacegroupSearchFailed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::Cell;

    #[test]
    fn test_det_hall_number_out_of_range() {
        let cell = Cell::new(1, crate::cell::TensorRank::NoSpin);
        let result = determine_all(&cell, 999, 1e-5, -1.0);
        assert!(result.is_err());
    }
}
