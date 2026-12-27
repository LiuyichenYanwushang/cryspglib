//! Detection results bound to their original cell and settings. The public
//! [`SpaceGroup`] export can be edited but cannot mint one of these results.
//!
//! ```
//! use cryspglib::Crystal;
//! let iron = Crystal::new([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
//!     vec![[0.;3],[0.5;3]], vec![26,26])?;
//! let ds = iron.analyze().detected_dataset()?;
//! assert_eq!(ds.group().get(), 229);
//! ds.with_sites(|s| {
//!     assert_eq!(s.input().len(), 2);
//!     assert_eq!(s.primitive().len(), 1);
//!     for atom in s.input() {
//!         assert_eq!(s.input_image(atom).index(), 0);
//!         assert_eq!(s.wyckoff(atom).letter().as_char(), 'a');
//!     }
//! });
//! # Ok::<(), cryspglib::SymError>(())
//! ```

use std::marker::PhantomData;

use crate::cell::Cell;
use crate::coordinates::{
    FrameError, InputCell, Lattice, Point, PrimitiveCell, StandardCell, Transform,
};
#[cfg(feature = "irrep")]
use crate::irrep::{
    magnetic_summary::MagneticHall,
    setting::{DataHallError, DataHallSetting},
};
use crate::sitesym_database::{WyckoffRow, WyckoffSetting};
use crate::{
    Crystal, HallNumber, InvalidIdentifier, MagneticGroupIdentification, MagneticOperationSetError,
    SpaceGroup, SpaceGroupNumber, SymError, SymmetryOp, SymmetryOps, UniNumber,
    ValidatedMagneticOperationSet,
};

/// A complete 3D structural detection. Site equivalence and Wyckoff labels are
/// structural; neither applied fields nor spin order restrict these orbits.
#[derive(Debug)]
pub struct DetectedDataset<'input> {
    crystal: &'input Crystal,
    raw: SpaceGroup,
    primitive: Cell,
    group: SpaceGroupNumber,
    hall: HallNumber,
    input: Lattice<InputCell>,
    standard: Lattice<StandardCell>,
    reduced: Lattice<PrimitiveCell>,
    transform: Transform<InputCell, StandardCell>,
    wyckoffs: Vec<WyckoffRow>,
}

impl<'input> DetectedDataset<'input> {
    pub(crate) fn new(
        crystal: &'input Crystal,
        raw: SpaceGroup,
        primitive: Cell,
    ) -> Result<Self, SymError> {
        let group = SpaceGroupNumber::try_from(raw.spacegroup_number)
            .map_err(|_| SymError::SpacegroupSearchFailed)?;
        let hall =
            HallNumber::try_from(raw.hall_number).map_err(|_| SymError::SpacegroupSearchFailed)?;
        let setting = WyckoffSetting::Hall(hall);
        if crate::spg_database::SPACEGROUP_TYPES[hall.get()].number != group.get() {
            return Err(SymError::SpacegroupSearchFailed);
        }
        let _ = raw.symmetry_ops().iter()?;
        for (i, &species) in crystal.types().iter().enumerate() {
            let p = raw.mapping_to_primitive[i].ok_or(SymError::CellStandardizationFailed)?;
            if primitive.types.get(p) != Some(&species)
                || crystal.types().get(raw.equivalent_atoms[i]) != Some(&species)
                || crystal.types().get(raw.crystallographic_orbits[i]) != Some(&species)
            {
                return Err(SymError::CellStandardizationFailed);
            }
        }
        for (i, &species) in raw.std_types.iter().enumerate() {
            if primitive.types.get(raw.std_mapping_to_primitive[i]) != Some(&species) {
                return Err(SymError::CellStandardizationFailed);
            }
        }
        let wyckoffs = raw
            .wyckoffs
            .iter()
            .map(|&letter| setting.row(letter).ok_or(SymError::SpacegroupSearchFailed))
            .collect::<Result<_, _>>()?;
        let input = Lattice::try_new(crystal.lattice()).map_err(|_| SymError::MathFailed)?;
        let standard = Lattice::try_new(raw.std_lattice).map_err(|_| SymError::MathFailed)?;
        let reduced = Lattice::try_new(primitive.lattice).map_err(|_| SymError::MathFailed)?;
        let transform = raw.input_to_standard().map_err(|_| SymError::MathFailed)?;
        if raw
            .std_positions
            .iter()
            .chain(&primitive.position)
            .flatten()
            .any(|x| !x.is_finite())
        {
            return Err(SymError::MathFailed);
        }
        Ok(Self {
            crystal,
            raw,
            primitive,
            group,
            hall,
            input,
            standard,
            reduced,
            transform,
            wyckoffs,
        })
    }

    pub fn group(&self) -> SpaceGroupNumber {
        self.group
    }
    pub fn hall(&self) -> HallNumber {
        self.hall
    }
    pub fn crystal(&self) -> &'input Crystal {
        self.crystal
    }
    pub fn input_lattice(&self) -> &Lattice<InputCell> {
        &self.input
    }
    pub fn standard_lattice(&self) -> &Lattice<StandardCell> {
        &self.standard
    }
    pub fn primitive_lattice(&self) -> &Lattice<PrimitiveCell> {
        &self.reduced
    }
    pub fn input_to_standard(&self) -> Transform<InputCell, StandardCell> {
        self.transform
    }

    #[cfg(feature = "irrep")]
    pub fn data_hall_setting(&self) -> Result<DataHallSetting, DataHallError> {
        DataHallSetting::verify(self.group, self.hall)
    }

    /// Detection order, without a change of coordinates or column permutation.
    pub fn operations(
        &self,
    ) -> impl ExactSizeIterator<Item = SymmetryOp> + DoubleEndedIterator + '_ {
        self.raw
            .symmetry_ops()
            .iter()
            .expect("complete detection columns")
    }

    pub fn raw(&self) -> &SpaceGroup {
        &self.raw
    }
    pub fn into_raw(self) -> SpaceGroup {
        self.raw
    }

    /// Issue site handles for one detection. A symmetry-equivalent representative
    /// and a crystallographic orbit representative can differ in a supercell.
    ///
    /// ```compile_fail
    /// use cryspglib::dataset::DetectedDataset;
    /// fn wrong(a: &DetectedDataset<'_>, b: &DetectedDataset<'_>) {
    ///     a.with_sites(|x| b.with_sites(|y| {
    ///         let _ = x.equivalent(y.input().next().unwrap());
    ///     }));
    /// }
    /// ```
    /// ```compile_fail,E0308
    /// use cryspglib::dataset::Sites;
    /// fn wrong(s: Sites<'_>) { let _ = s.wyckoff(s.standard().next().unwrap()); }
    /// ```
    pub fn with_sites<R>(&self, run: impl for<'d> FnOnce(Sites<'d>) -> R) -> R {
        run(Sites {
            data: self,
            brand: PhantomData,
        })
    }
}

type Brand<'d> = PhantomData<fn(&'d ()) -> &'d ()>;

/// Site and position in a given cell of one dataset, not a free array index.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Site<'d, F> {
    index: usize,
    position: Point<F>,
    species: i32,
    brand: Brand<'d>,
}

impl<F> Site<'_, F> {
    pub fn index(&self) -> usize {
        self.index
    }
    pub fn position(&self) -> Point<F> {
        self.position
    }
    pub fn species(&self) -> i32 {
        self.species
    }
}

#[derive(Clone, Copy)]
pub struct Sites<'d> {
    data: &'d DetectedDataset<'d>,
    brand: Brand<'d>,
}

impl<'d> Sites<'d> {
    fn site<F>(self, index: usize, positions: &[[f64; 3]], types: &[i32]) -> Site<'d, F> {
        Site {
            index,
            position: Point::try_new(positions[index]).expect("finite site"),
            species: types[index],
            brand: self.brand,
        }
    }

    fn input_site(self, index: usize) -> Site<'d, InputCell> {
        let cell = self.data.crystal;
        self.site(index, cell.positions(), cell.types())
    }

    fn primitive_site(self, index: usize) -> Site<'d, PrimitiveCell> {
        let cell = &self.data.primitive;
        self.site(index, &cell.position, &cell.types)
    }

    /// Supplied positions, before any reduction modulo cell translations.
    pub fn input(self) -> impl ExactSizeIterator<Item = Site<'d, InputCell>> + DoubleEndedIterator {
        (0..self.data.crystal.natom()).map(move |i| self.input_site(i))
    }

    pub fn primitive(
        self,
    ) -> impl ExactSizeIterator<Item = Site<'d, PrimitiveCell>> + DoubleEndedIterator {
        (0..self.data.primitive.len()).map(move |i| self.primitive_site(i))
    }

    pub fn standard(
        self,
    ) -> impl ExactSizeIterator<Item = Site<'d, StandardCell>> + DoubleEndedIterator {
        let raw = &self.data.raw;
        (0..raw.n_std_atoms).map(move |i| self.site(i, &raw.std_positions, &raw.std_types))
    }

    pub fn input_image(self, atom: Site<'d, InputCell>) -> Site<'d, PrimitiveCell> {
        self.primitive_site(
            self.data.raw.mapping_to_primitive[atom.index].expect("total reduction"),
        )
    }

    pub fn standard_image(self, atom: Site<'d, StandardCell>) -> Site<'d, PrimitiveCell> {
        self.primitive_site(self.data.raw.std_mapping_to_primitive[atom.index])
    }

    pub fn equivalent(self, atom: Site<'d, InputCell>) -> Site<'d, InputCell> {
        self.input_site(self.data.raw.equivalent_atoms[atom.index])
    }

    pub fn crystallographic_orbit(self, atom: Site<'d, InputCell>) -> Site<'d, InputCell> {
        self.input_site(self.data.raw.crystallographic_orbits[atom.index])
    }

    pub fn wyckoff(self, atom: Site<'d, InputCell>) -> WyckoffRow {
        self.data.wyckoffs[atom.index]
    }
}

/// Failure of a structural search, quotient certification, or setting identification.
#[derive(Debug, thiserror::Error)]
pub enum DetectionError {
    #[error(transparent)]
    Search(#[from] SymError),
    #[error(transparent)]
    Group(#[from] MagneticOperationSetError),
    #[error(transparent)]
    Identifier(#[from] InvalidIdentifier),
    #[error(transparent)]
    Frame(#[from] FrameError),
}

/// Operations before external fields, certified modulo input-cell translations.
#[derive(Debug)]
pub struct DetectedMagnetic {
    structural_group: SpaceGroupNumber,
    structural_hall: HallNumber,
    operations: ValidatedMagneticOperationSet,
    magnetic: Option<MagneticSetting>,
}

/// Matched magnetic setting, which need not be the first setting of this UNI.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchedMagneticHall {}

/// A magnetic identification derived from the spatial image of the operation set.
#[derive(Debug)]
pub struct MagneticSetting {
    identification: MagneticGroupIdentification,
    uni: UniNumber,
    family: SpaceGroupNumber,
    family_hall: HallNumber,
    hall: HallNumber,
    transform: Transform<InputCell, MatchedMagneticHall>,
}

impl DetectedMagnetic {
    pub(crate) fn new(
        crystal: &Crystal,
        structure: crate::spacegroup::Spacegroup,
        ops: crate::symmetry::MagneticSymmetry,
        symprec: f64,
        tolerance: f64,
    ) -> Result<Self, DetectionError> {
        let structural_group = SpaceGroupNumber::try_from(structure.number)?;
        let structural_hall = HallNumber::try_from(structure.hall_number)?;
        let input = SymmetryOps::from_parallel_owned(ops.rot, ops.trans, ops.timerev)?;
        let operations = ValidatedMagneticOperationSet::try_from_symmetry_ops(&input, tolerance)?;
        let magnetic = if crystal.moments().is_some() {
            let id = operations.identify_with_hall_number(
                &crystal.lattice(),
                Some(structural_hall),
                symprec,
            )?;
            Some(MagneticSetting {
                uni: UniNumber::try_from(id.uni_number)?,
                family: SpaceGroupNumber::try_from(id.spacegroup_number)?,
                family_hall: HallNumber::try_from(id.family_hall_number)?,
                hall: HallNumber::try_from(id.hall_number)?,
                transform: Transform::try_new(id.transformation_matrix, id.origin_shift)?,
                identification: id,
            })
        } else {
            None
        };
        Ok(Self {
            structural_group,
            structural_hall,
            operations,
            magnetic,
        })
    }

    pub fn structural_group(&self) -> SpaceGroupNumber {
        self.structural_group
    }
    pub fn structural_hall(&self) -> HallNumber {
        self.structural_hall
    }
    pub fn operations(&self) -> &ValidatedMagneticOperationSet {
        &self.operations
    }

    /// `None` means that no moments were supplied. An explicitly zero moment
    /// pattern can have a grey group, with a real UNI and time reversal.
    pub fn magnetic(&self) -> Option<&MagneticSetting> {
        self.magnetic.as_ref()
    }
}

impl MagneticSetting {
    pub fn uni(&self) -> UniNumber {
        self.uni
    }
    pub fn family(&self) -> SpaceGroupNumber {
        self.family
    }
    pub fn family_hall(&self) -> HallNumber {
        self.family_hall
    }
    pub fn matched_hall(&self) -> HallNumber {
        self.hall
    }
    pub fn input_to_matched(&self) -> Transform<InputCell, MatchedMagneticHall> {
        self.transform
    }
    pub fn identification(&self) -> &MagneticGroupIdentification {
        &self.identification
    }

    /// Only reinterpret the matched frame when its setting agrees. A subsequent
    /// `bind_irreps` still checks the actual operations and the change of cell.
    #[cfg(feature = "irrep")]
    pub fn input_to_first(
        &self,
    ) -> Result<Option<Transform<InputCell, MagneticHall>>, DetectionError> {
        if self.hall != crate::api::find_first_hall_for_uni_number(self.uni)? {
            return Ok(None);
        }
        Ok(Some(Transform::try_new(
            *self.transform.matrix(),
            *self.transform.origin_shift(),
        )?))
    }
}
