//! Rust-idiomatic public API for cryspglib.
//!
//! # Quick start
//!
//! ```no_run
//! use cryspglib::{Crystal, SymError};
//!
//! let cry = Crystal::new(
//!     [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
//!     vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
//!     vec![26, 26],
//! )?;
//! let ds = cry.analyze().symprec(1e-5).dataset()?;
//! println!("Space group #{}: {}", ds.spacegroup_number, ds.international_symbol);
//! # Ok::<(), SymError>(())
//! ```

use crate::cell::{AperiodicAxis, Cell, TensorRank};
use crate::coordinates::{FrameError, InputCell, StandardCell, Transform};
use crate::debug;
use crate::delaunay::delaunay_reduce;
use crate::determination::determine_all;
use crate::mathfunc::{
    Mat3, Mat3I, Vec3, mat_get_determinant_d3, mat_inverse_matrix_d3, mat_multiply_matrix_d3,
    mat_transpose_matrix_i3,
};
use crate::niggli::reduce;
use crate::pointgroup::get_pointgroup;
use crate::primitive::Primitive;
use crate::spacegroup::Spacegroup;
use crate::spg_database::{Centering, get_spacegroup_type};
use crate::{HallNumber, MagneticSymmetry, SpaceGroup, SpaceGroupNumber, SymError, UniNumber};

// ── Crystal ──────────────────────────────────────────────────────────────────

/// Crystal structure: lattice + atomic positions + optional magnetic moments.
///
/// This is the primary entry point for all symmetry analysis.
///
/// # Lattice convention
/// `lattice[cart][vec]`: rows = Cartesian components (x, y, z), columns = lattice vectors (a, b, c).
///
/// # Examples
///
/// ```
/// use cryspglib::Crystal;
///
/// let si = Crystal::new(
///     [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
///     vec![[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]],
///     vec![14, 14],
/// )?;
/// # Ok::<(), cryspglib::SymError>(())
/// ```
#[derive(Debug, Clone)]
pub struct Crystal {
    /// Lattice matrix, layout `[cart][vec]`
    lattice: Mat3,
    /// Atomic positions in fractional coordinates
    positions: Vec<Vec3>,
    /// Atomic numbers (e.g., 14 for Si, 26 for Fe)
    types: Vec<i32>,
    /// Magnetic moments per atom (`[mx, my, mz]`). `None` = non-magnetic.
    moments: Option<Vec<[f64; 3]>>,
    /// Aperiodic axis for 2D slabs. `None` = full 3D periodicity.
    aperiodic_axis: Option<AperiodicAxis>,
}

impl Crystal {
    /// Create a non-magnetic 3D crystal.
    ///
    /// # Errors
    /// Returns [`SymError::InvalidInput`] when `positions.len() != types.len()`.
    pub fn new(lattice: Mat3, positions: Vec<Vec3>, types: Vec<i32>) -> Result<Self, SymError> {
        if positions.len() != types.len() {
            return Err(SymError::InvalidInput);
        }
        Ok(Crystal {
            lattice,
            positions,
            types,
            moments: None,
            aperiodic_axis: None,
        })
    }

    /// Add collinear magnetic moments (one `[mx, my, mz]` per atom).
    ///
    /// # Errors
    /// Returns [`SymError::InvalidInput`] when `moments.len()` does not match
    /// the number of atoms.
    pub fn with_magnetic(mut self, moments: Vec<[f64; 3]>) -> Result<Self, SymError> {
        if moments.len() != self.positions.len() {
            return Err(SymError::InvalidInput);
        }
        self.moments = Some(moments);
        Ok(self)
    }

    /// Mark as a 2D slab with the given aperiodic axis.
    pub fn with_layer(mut self, axis: AperiodicAxis) -> Self {
        self.aperiodic_axis = Some(axis);
        self
    }

    /// Number of atoms.
    pub fn natom(&self) -> usize {
        self.positions.len()
    }

    /// Lattice matrix, layout `[cart][vec]`.
    pub fn lattice(&self) -> Mat3 {
        self.lattice
    }

    /// Atomic positions in fractional coordinates.
    pub fn positions(&self) -> &[Vec3] {
        &self.positions
    }

    /// Atomic numbers (e.g., 14 for Si, 26 for Fe).
    pub fn types(&self) -> &[i32] {
        &self.types
    }

    /// Magnetic moments per atom; `None` for a non-magnetic crystal.
    pub fn moments(&self) -> Option<&[[f64; 3]]> {
        self.moments.as_deref()
    }

    /// Aperiodic axis for 2D slabs; `None` means full 3D periodicity.
    pub fn aperiodic_axis(&self) -> Option<AperiodicAxis> {
        self.aperiodic_axis
    }

    /// Begin symmetry analysis with default settings.
    ///
    /// Returns a [`SymmetryAnalysis`] builder that can be configured before
    /// executing any terminal operation.
    pub fn analyze(&self) -> SymmetryAnalysis<'_> {
        SymmetryAnalysis {
            crystal: self,
            symprec: 1e-5,
            angle_tolerance: -1.0,
            external_fields: ExternalFields::default(),
            field_tolerance: 1e-10,
        }
    }

    /// Delaunay lattice reduction.
    pub fn delaunay_reduce(&self, symprec: f64) -> Result<Mat3, SymError> {
        delaunay_reduce(&self.lattice, symprec).ok_or(SymError::DelaunayFailed)
    }

    /// Niggli lattice reduction.
    pub fn niggli_reduce(&self, symprec: f64) -> Result<Mat3, SymError> {
        let mut reduced = self.lattice;
        reduce(&mut reduced, symprec, None)?;
        Ok(reduced)
    }

    // ── Internal: convert to Cell ──────────────────────────────────────────

    pub(crate) fn to_cell(&self) -> Result<Cell, SymError> {
        if self.positions.is_empty()
            || self.types.len() != self.positions.len()
            || self
                .moments
                .as_ref()
                .is_some_and(|moments| moments.len() != self.positions.len())
        {
            return Err(SymError::InvalidInput);
        }
        let tensor_rank = self.tensor_rank();
        let mut cell = Cell::new(self.positions.len(), tensor_rank);
        let tensors = self.moments.as_ref().map(|moments| {
            moments
                .iter()
                .flat_map(|m| [m[0], m[1], m[2]])
                .collect::<Vec<_>>()
        });
        match (self.aperiodic_axis(), tensors) {
            (None, None) => cell.set_cell(&self.lattice, &self.positions, &self.types)?,
            (Some(axis), None) => {
                cell.set_layer_cell(&self.lattice, &self.positions, &self.types, Some(axis))?
            }
            (None, Some(tensors)) => {
                cell.set_cell_with_tensors(&self.lattice, &self.positions, &self.types, &tensors)?
            }
            (Some(axis), Some(tensors)) => {
                cell.set_layer_cell(&self.lattice, &self.positions, &self.types, Some(axis))?;
                cell.set_tensors(&tensors)?;
            }
        }
        Ok(cell)
    }

    pub(crate) fn tensor_rank(&self) -> TensorRank {
        match self.moments {
            None => TensorRank::NoSpin,
            Some(_) => TensorRank::NonCollinear,
        }
    }

    // ── POSCAR parser ───────────────────────────────────────────────────────

    /// Parse a POSCAR-format string into a `Crystal`.
    ///
    /// Format:
    /// ```text
    /// comment line
    /// scale_factor
    /// a1x a1y a1z
    /// a2x a2y a2z
    /// a3x a3y a3z
    /// atom_types  (e.g. "Fe O")
    /// atom_counts (e.g. "2 1")
    /// Direct|Cartesian
    /// x y z [mx my mz]  # positions, optional 3 magnetic moment components
    /// ```
    ///
    /// # Examples
    ///
    /// ```
    /// use cryspglib::Crystal;
    ///
    /// let poscar = "\
    /// Si
    /// 1.0
    ///    5.4300000000    0.0000000000    0.0000000000
    ///    0.0000000000    5.4300000000    0.0000000000
    ///    0.0000000000    0.0000000000    5.4300000000
    /// Si
    /// 2
    /// Direct
    /// 0.00 0.00 0.00
    /// 0.25 0.25 0.25
    /// ";
    /// let cry = Crystal::from_poscar(poscar).unwrap();
    /// assert_eq!(cry.natom(), 2);
    /// assert_eq!(cry.types(), &[14, 14]);
    /// ```
    pub fn from_poscar(data: &str) -> Result<Self, crate::SymError> {
        crate::parser::parse_poscar(data).map(|parsed| Crystal {
            lattice: parsed.lattice,
            positions: parsed.positions,
            types: parsed.types,
            moments: parsed.magnetic_moments,
            aperiodic_axis: None,
        })
    }
}

impl SpaceGroup {
    /// Typed affine map `x_standard = P x_input + p`. The reciprocal map
    /// goes the other way: `k_input = P^T k_standard` (no origin shift).
    /// The dataset fields are public, so validate the current values each time.
    pub fn input_to_standard(&self) -> Result<Transform<InputCell, StandardCell>, FrameError> {
        Transform::try_new(self.transformation_matrix, self.origin_shift)
    }

    /// Symmetry operations in spglib order (time_reversal all `false`).
    pub fn symmetry_ops(&self) -> SymmetryOps {
        let n_op = self.n_operations;
        let mut operations = Vec::with_capacity(n_op);
        for i in 0..n_op {
            operations.push(crate::SymmetryOp {
                rotation: self.rotations[i],
                translation: self.translations[i],
                time_reversal: false,
            });
        }
        SymmetryOps { operations }
    }
}

// ── SymmetryAnalysis ─────────────────────────────────────────────────────────

/// Builder for symmetry analysis of a [`Crystal`].
///
/// Configure analysis parameters, then call a terminal method:
///
/// ```no_run
/// # use cryspglib::Crystal;
/// let cry = Crystal::new([[1.;3];3], vec![[0.;3]], vec![14])?;
/// let ds = cry.analyze()
///     .symprec(1e-5)
///     .angle_tolerance(-0.1)
///     .dataset()?;
/// # Ok::<(), cryspglib::SymError>(())
/// ```
pub struct SymmetryAnalysis<'a> {
    crystal: &'a Crystal,
    symprec: f64,
    angle_tolerance: f64,
    external_fields: ExternalFields,
    field_tolerance: f64,
}

impl<'a> SymmetryAnalysis<'a> {
    /// Set symmetry tolerance (Cartesian distance, default `1e-5`).
    pub fn symprec(mut self, val: f64) -> Self {
        self.symprec = val;
        self
    }

    /// Set angle tolerance in radians (default `-1.0` = auto).
    pub fn angle_tolerance(mut self, val: f64) -> Self {
        self.angle_tolerance = val;
        self
    }

    /// Supply the uniform electric and magnetic fields already present in the
    /// Hamiltonian being analyzed.
    ///
    /// These fields do not modify the crystal structure. They only constrain
    /// the operations returned by [`Self::effective_symmetry`] (and can also
    /// be applied to magnetic operations with
    /// [`SymmetryOps::preserving_fields`]).
    pub fn external_fields(mut self, fields: ExternalFields) -> Self {
        self.external_fields = fields;
        self
    }

    /// Set the Cartesian vector-comparison tolerance used for external fields.
    pub fn field_tolerance(mut self, tolerance: f64) -> Self {
        self.field_tolerance = tolerance;
        self
    }

    // ── Terminal methods ────────────────────────────────────────────────────

    /// Full space group dataset.
    pub fn dataset(&self) -> Result<SpaceGroup, SymError> {
        let cell = self.crystal.to_cell()?;
        get_dataset_inner(&cell, self.symprec, self.angle_tolerance, 0)
    }

    /// Symmetry operations only (rotations + translations).
    pub fn symmetry(&self) -> Result<SymmetryOps, SymError> {
        Ok(self.dataset()?.symmetry_ops())
    }

    /// Structural operations that also preserve the explicitly supplied
    /// uniform external fields.
    ///
    /// [`Self::symmetry`] always returns the symmetry of the atomic crystal.
    /// This method returns the effective subset appropriate for a Hamiltonian
    /// containing the fields configured with [`Self::external_fields`].
    pub fn effective_symmetry(&self) -> Result<SymmetryOps, SymError> {
        self.symmetry()?.preserving_fields(
            &self.crystal.lattice,
            self.external_fields,
            self.field_tolerance,
        )
    }

    /// Primitive cell.
    pub fn primitive_cell(&self) -> Result<Crystal, SymError> {
        let cell = self.crystal.to_cell()?;
        let prim_cell = standardize_primitive_inner(&cell, self.symprec, self.angle_tolerance)?;
        Ok(cell_to_crystal(&prim_cell))
    }

    /// Standardize cell: `to_primitive` returns primitive cell; `no_idealize` skips position idealization.
    pub fn standardize(&self, to_primitive: bool, no_idealize: bool) -> Result<Crystal, SymError> {
        let cell = self.crystal.to_cell()?;
        let cc = standardize_cell_inner(
            &cell,
            to_primitive,
            no_idealize,
            self.symprec,
            self.angle_tolerance,
        )?;
        Ok(cell_to_crystal(&cc))
    }

    /// Space group hall number.
    pub fn hall_number(&self) -> Result<usize, SymError> {
        let ds = self.dataset()?;
        Ok(ds.hall_number)
    }

    /// Space group international symbol.
    pub fn international(&self) -> Result<(usize, String), SymError> {
        let ds = self.dataset()?;
        if ds.spacegroup_number > 0 {
            Ok((ds.spacegroup_number, ds.international_symbol))
        } else {
            Err(SymError::SpacegroupSearchFailed)
        }
    }

    /// Irreducible k-point mesh.
    pub fn irreducible_mesh(
        &self,
        mesh: [i32; 3],
        is_shift: [i32; 3],
        time_reversal: bool,
    ) -> Result<IrMesh, SymError> {
        let total = crate::kgrid::validate_mesh(&mesh)?;
        crate::kgrid::validate_shift(&is_shift)?;
        let ds = self.dataset()?;
        let rot_reciprocal = crate::kpoint::get_point_group_reciprocal(
            &ds.rotations,
            if time_reversal { 1 } else { 0 },
        )?;

        IrMesh::from_reciprocal_actions(mesh, is_shift, total, &rot_reciprocal)
    }

    /// Magnetic space group dataset.
    ///
    /// With magnetic moments set via [`Crystal::with_magnetic`], identifies the
    /// magnetic group. Without moments, returns the corresponding non-magnetic
    /// symmetry result.
    ///
    /// # Errors
    ///
    /// Returns [`crate::SymError::InvalidInput`] for an empty structure or
    /// inconsistent positions/types/moments lengths. Other symmetry and
    /// magnetic-space-group identification errors, including
    /// [`crate::SymError::MagneticUniMatchFailed`], are propagated unchanged.
    pub fn magnetic_dataset(&self) -> Result<MagneticSymmetry, crate::SymError> {
        crate::magnetic_symmetry_from_crystal(
            &self.crystal.lattice,
            &self.crystal.positions,
            &self.crystal.types,
            self.crystal.moments.as_deref(),
            self.symprec,
        )
    }
}

// ── Display impls ────────────────────────────────────────────────────────────

use std::fmt;

impl fmt::Display for MagneticSymmetry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "--- Space group ---")?;
        writeln!(f, "  Number:          {}", self.spacegroup_number)?;
        writeln!(f, "  International:   {}", self.international_short)?;
        writeln!(f, "  Hall number:     {}", self.hall_number)?;
        writeln!(f, "  Hall symbol:     {}", self.hall_symbol)?;

        if self.magnetic_type != crate::MagneticType::NonMagnetic {
            let type_name = match self.magnetic_type {
                crate::MagneticType::Ordinary => "Type-1 (ordinary, no time reversal)",
                crate::MagneticType::Grey => "Type-2 (grey, with pure 1')",
                crate::MagneticType::BlackWhite => "Type-3 (black-white, anti-rotation)",
                crate::MagneticType::AntiTranslation => "Type-4 (black-white, anti-translation)",
                crate::MagneticType::NonMagnetic => "none",
            };
            writeln!(f, "--- Magnetic space group ---")?;
            writeln!(f, "  UNI number:      {}", self.uni_number)?;
            writeln!(
                f,
                "  Magnetic type:   {} ({type_name})",
                self.magnetic_type as i32
            )?;
            writeln!(f, "  BNS symbol:      {}", self.bns_number)?;
            writeln!(f, "  OG number:       {}", self.og_number)?;
        } else {
            writeln!(f, "  (non-magnetic)")?;
        }

        writeln!(f, "--- Symmetry operations ({}) ---", self.num_operations)?;
        for (index, ((rotation, translation), &time_reversal)) in self
            .rotations
            .iter()
            .zip(&self.translations)
            .zip(&self.time_reversals)
            .enumerate()
        {
            let prime = if time_reversal { "'" } else { " " };
            writeln!(
                f,
                "  {}. rot=[{:2},{:2},{:2};{:2},{:2},{:2};{:2},{:2},{:2}] trans=[{:.3},{:.3},{:.3}]{}",
                index + 1,
                rotation[0][0],
                rotation[0][1],
                rotation[0][2],
                rotation[1][0],
                rotation[1][1],
                rotation[1][2],
                rotation[2][0],
                rotation[2][1],
                rotation[2][2],
                translation[0],
                translation[1],
                translation[2],
                prime,
            )?;
        }
        Ok(())
    }
}

// ── New output types ─────────────────────────────────────────────────────────

/// Uniform Cartesian fields that are present in the Hamiltonian but are not
/// encoded by the crystal's atomic positions.
///
/// An electric field is a time-even polar vector. A magnetic field is a
/// time-odd axial vector. `None` means that the corresponding field is absent.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ExternalFields {
    pub electric: Option<Vec3>,
    pub magnetic: Option<Vec3>,
}

impl ExternalFields {
    /// Whether neither external field was supplied.
    pub fn is_empty(self) -> bool {
        self.electric.is_none() && self.magnetic.is_none()
    }

    fn validate(self, tolerance: f64) -> Result<(), SymError> {
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(SymError::InvalidInput);
        }
        if [self.electric, self.magnetic]
            .into_iter()
            .flatten()
            .flatten()
            .any(|component| !component.is_finite())
        {
            return Err(SymError::InvalidInput);
        }
        Ok(())
    }
}

/// Unitary character of a magnetic symmetry operation.
///
/// This is the semantic form of the database time-reversal bit. The explicit
/// variants make magnetic group composition and public call sites readable
/// without relying on the meaning of `true` and `false`.
#[repr(u8)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum OperationKind {
    /// Ordinary unitary Seitz operation.
    #[default]
    Unitary,
    /// Primed antiunitary operation containing time reversal.
    Antiunitary,
}

impl OperationKind {
    /// Convert the raw database bit to its semantic representation.
    pub const fn from_time_reversal(time_reversal: bool) -> Self {
        if time_reversal {
            Self::Antiunitary
        } else {
            Self::Unitary
        }
    }

    /// Whether this operation is unitary.
    pub const fn is_unitary(self) -> bool {
        matches!(self, Self::Unitary)
    }

    /// Whether this operation is antiunitary.
    pub const fn is_antiunitary(self) -> bool {
        matches!(self, Self::Antiunitary)
    }

    /// Raw time-reversal bit used by generated database arrays.
    pub const fn time_reversal(self) -> bool {
        self.is_antiunitary()
    }

    /// Magnetic composition law: antiunitarity combines by XOR.
    pub const fn compose(self, right: Self) -> Self {
        Self::from_time_reversal(self.time_reversal() ^ right.time_reversal())
    }
}

impl From<bool> for OperationKind {
    fn from(value: bool) -> Self {
        Self::from_time_reversal(value)
    }
}

impl From<OperationKind> for bool {
    fn from(value: OperationKind) -> Self {
        value.time_reversal()
    }
}

/// A single symmetry operation `{R|t}[θ]` with optional time reversal.
#[derive(Debug, Clone, Copy)]
pub struct SymmetryOp {
    /// Integer rotation matrix (3×3)
    pub rotation: Mat3I,
    /// Fractional translation vector
    pub translation: Vec3,
    /// Time reversal: false = ordinary, true = primed (anti-unitary)
    pub time_reversal: bool,
}

impl SymmetryOp {
    /// Construct an operation from its semantic unitary character.
    pub const fn new(rotation: Mat3I, translation: Vec3, kind: OperationKind) -> Self {
        Self {
            rotation,
            translation,
            time_reversal: kind.time_reversal(),
        }
    }

    /// Return the semantic unitary/antiunitary character.
    pub const fn kind(self) -> OperationKind {
        OperationKind::from_time_reversal(self.time_reversal)
    }

    /// Return a copy with the requested unitary character.
    pub const fn with_kind(mut self, kind: OperationKind) -> Self {
        self.time_reversal = kind.time_reversal();
        self
    }
}

/// Ordered set of symmetry operations.
#[derive(Debug, Clone, Default)]
pub struct SymmetryOps {
    pub operations: Vec<SymmetryOp>,
}

impl SymmetryOps {
    /// Number of symmetry operations.
    pub fn len(&self) -> usize {
        self.operations.len()
    }

    /// Whether this is an empty set.
    pub fn is_empty(&self) -> bool {
        self.operations.is_empty()
    }

    /// Iterate over symmetry operations.
    pub fn iter(&self) -> impl Iterator<Item = &SymmetryOp> {
        self.operations.iter()
    }

    /// Return the operations compatible with uniform external fields.
    ///
    /// `lattice` follows cryspglib's `[cart][vec]` convention. Fractional
    /// rotations are converted to Cartesian rotations before testing a polar
    /// electric field and an axial, time-odd magnetic field.
    pub fn preserving_fields(
        &self,
        lattice: &Mat3,
        fields: ExternalFields,
        tolerance: f64,
    ) -> Result<Self, SymError> {
        fields.validate(tolerance)?;
        // Field comparison tolerance should not decide whether a perfectly
        // valid, but small-volume, lattice is invertible.
        let inverse_lattice = mat_inverse_matrix_d3(lattice, 1e-14)?;
        let mut operations = Vec::with_capacity(self.operations.len());

        for &operation in &self.operations {
            let fractional_rotation = operation.rotation.map(|row| row.map(f64::from));
            let cartesian_rotation = mat_multiply_matrix_d3(
                &mat_multiply_matrix_d3(lattice, &fractional_rotation),
                &inverse_lattice,
            );
            let determinant = mat_get_determinant_d3(&cartesian_rotation);
            if !determinant.is_finite() {
                return Err(SymError::MathFailed);
            }

            let preserves_electric = fields.electric.is_none_or(|field| {
                vector_close(
                    transform_vector(&cartesian_rotation, field, 1.0),
                    field,
                    tolerance,
                )
            });
            let time_sign = if operation.kind().is_antiunitary() {
                -1.0
            } else {
                1.0
            };
            let magnetic_sign = determinant.signum() * time_sign;
            let preserves_magnetic = fields.magnetic.is_none_or(|field| {
                vector_close(
                    transform_vector(&cartesian_rotation, field, magnetic_sign),
                    field,
                    tolerance,
                )
            });
            if preserves_electric && preserves_magnetic {
                operations.push(operation);
            }
        }

        Ok(Self { operations })
    }

    /// Build the grey-group extension `G + G·1'` of an ordinary operation
    /// set.
    ///
    /// This is useful when a caller explicitly knows that the Hamiltonian is
    /// time-reversal symmetric before external fields are applied. Supplying
    /// operations that are already anti-unitary is rejected to avoid silently
    /// duplicating a magnetic group with the wrong semantics.
    pub fn grey_extension(&self) -> Result<Self, SymError> {
        if self
            .operations
            .iter()
            .any(|operation| operation.kind().is_antiunitary())
        {
            return Err(SymError::InvalidInput);
        }
        let mut operations = Vec::with_capacity(self.operations.len() * 2);
        operations.extend(self.operations.iter().copied());
        operations.extend(
            self.operations
                .iter()
                .copied()
                .map(|operation| operation.with_kind(OperationKind::Antiunitary)),
        );
        Ok(Self { operations })
    }

    /// Reduce a mesh by these operations alone. The active action on fractional
    /// wave vectors is `W⁻ᵀ k` for a unitary operation and `−W⁻ᵀ k` for an
    /// antiunitary one. Only images on the requested grid count.
    ///
    /// No pure time reversal is added. If appropriate, call [`Self::grey_extension`]
    /// on the ordinary operations **before** [`Self::preserving_fields`].
    /// Translations do not move k points and are ignored. Only the distinct
    /// signed point actions are checked for closure, not the magnetic Seitz set.
    ///
    /// # Errors
    /// Returns [`SymError::InvalidInput`] for an empty set, a non-unimodular
    /// rotation, an unrepresentable sign change, a missing action product,
    /// nonpositive mesh dimensions or shifts other than `0` or `1` (half a step).
    /// Meshes exceeding one million points return [`SymError::ArraySizeShortage`].
    ///
    /// ```
    /// use cryspglib::SymmetryOps;
    ///
    /// let ordinary = SymmetryOps::from_database(1)?; // P1
    /// let mesh = [3, 1, 1];
    /// assert_eq!(ordinary.irreducible_mesh(mesh, [0; 3])?.mapping_table, [0, 1, 2]);
    /// let grey = ordinary.grey_extension()?;
    /// assert_eq!(grey.irreducible_mesh(mesh, [0; 3])?.mapping_table, [0, 1, 1]);
    /// # Ok::<(), cryspglib::SymError>(())
    /// ```
    pub fn irreducible_mesh(&self, mesh: [i32; 3], is_shift: [i32; 3]) -> Result<IrMesh, SymError> {
        let total = crate::kgrid::validate_mesh(&mesh)?;
        crate::kgrid::validate_shift(&is_shift)?;
        let actions = self.mesh_actions()?;
        IrMesh::from_reciprocal_actions(mesh, is_shift, total, &actions)
    }

    fn mesh_actions(&self) -> Result<Vec<Mat3I>, SymError> {
        crate::kpoint::checked_mesh_actions(self.iter().map(|operation| {
            let action = mat_transpose_matrix_i3(&operation.rotation);
            if operation.kind().is_antiunitary() {
                crate::kpoint::negate_rotation(action)
            } else {
                Ok(action)
            }
        }))
    }

    /// Build from parallel arrays (structure-of-arrays form).
    ///
    /// # Errors
    /// Returns [`SymError::InvalidInput`] when `rot`, `trans`, and `timerev`
    /// have different lengths.
    pub fn from_parallel(
        rot: &[Mat3I],
        trans: &[Vec3],
        timerev: &[bool],
    ) -> Result<Self, SymError> {
        if rot.len() != trans.len() || rot.len() != timerev.len() {
            return Err(SymError::InvalidInput);
        }
        let operations = rot
            .iter()
            .zip(trans)
            .zip(timerev)
            .map(|((&rotation, &translation), &time_reversal)| SymmetryOp {
                rotation,
                translation,
                time_reversal,
            })
            .collect();
        Ok(SymmetryOps { operations })
    }

    /// Build from parallel arrays with typed unitary/antiunitary characters.
    pub fn from_parallel_kinds(
        rot: &[Mat3I],
        trans: &[Vec3],
        kinds: &[OperationKind],
    ) -> Result<Self, SymError> {
        if rot.len() != trans.len() || rot.len() != kinds.len() {
            return Err(SymError::InvalidInput);
        }
        let operations = rot
            .iter()
            .zip(trans)
            .zip(kinds)
            .map(|((&rotation, &translation), &kind)| SymmetryOp::new(rotation, translation, kind))
            .collect();
        Ok(Self { operations })
    }

    /// Build from owned parallel vectors.
    ///
    /// # Errors
    /// Returns [`SymError::InvalidInput`] when the three vectors have
    /// different lengths.
    pub fn from_parallel_owned(
        rot: Vec<Mat3I>,
        trans: Vec<Vec3>,
        timerev: Vec<bool>,
    ) -> Result<Self, SymError> {
        if rot.len() != trans.len() || rot.len() != timerev.len() {
            return Err(SymError::InvalidInput);
        }
        let operations = rot
            .into_iter()
            .zip(trans)
            .zip(timerev)
            .map(|((rotation, translation), time_reversal)| SymmetryOp {
                rotation,
                translation,
                time_reversal,
            })
            .collect();
        Ok(SymmetryOps { operations })
    }

    /// Look up symmetry operations from the space group database by Hall number.
    ///
    /// Returns all symmetry operations for the given Hall number (1–530).
    ///
    /// # Examples
    ///
    /// ```
    /// use cryspglib::SymmetryOps;
    ///
    /// // Pm-3m (Hall number 517) has 48 symmetry operations
    /// let ops = SymmetryOps::from_database(517).unwrap();
    /// assert_eq!(ops.len(), 48);
    ///
    /// // Invalid Hall number returns an error
    /// assert!(SymmetryOps::from_database(999).is_err());
    /// ```
    pub fn from_database(hall_number: usize) -> Result<Self, crate::SymError> {
        let hall_number = HallNumber::try_from(hall_number)
            .map_err(|_| crate::SymError::SpacegroupSearchFailed)?;
        Self::from_hall_number(hall_number)
    }

    /// Look up ordinary operations with a validated Hall identifier.
    pub fn from_hall_number(hall_number: HallNumber) -> Result<Self, crate::SymError> {
        let sym = crate::spg_database::get_spacegroup_operations(hall_number.get())
            .ok_or(crate::SymError::SpacegroupSearchFailed)?;
        let ops: Vec<SymmetryOp> = (0..sym.len())
            .map(|i| SymmetryOp {
                rotation: sym.rot[i],
                translation: sym.trans[i],
                time_reversal: false,
            })
            .collect();
        Ok(SymmetryOps { operations: ops })
    }

    /// Look up magnetic symmetry operations from the MSG database by UNI number.
    ///
    /// Returns operations with `time_reversal` flags set from the magnetic
    /// space group database (1–1651). When a UNI number has multiple compatible
    /// Hall settings, this convenience method selects the first one. Call
    /// [`Self::from_magnetic_database_with_hall`] when the setting is known.
    pub fn from_magnetic_database(uni_number: usize) -> Result<Self, crate::SymError> {
        let uni_number =
            UniNumber::try_from(uni_number).map_err(|_| crate::SymError::SpacegroupSearchFailed)?;
        Self::from_uni_number(uni_number)
    }

    /// Look up magnetic operations with a validated UNI identifier, selecting
    /// the first database Hall setting.
    pub fn from_uni_number(uni_number: UniNumber) -> Result<Self, crate::SymError> {
        let hall_number = find_first_hall_for_uni_number(uni_number)?;
        Self::from_magnetic_database_with_numbers(uni_number, hall_number)
    }

    /// Look up magnetic operations for an explicit `(UNI, Hall)` setting.
    ///
    /// This form preserves setting context and rejects an incompatible pair,
    /// avoiding the ambiguity of selecting a Hall setting from operations or
    /// from a UNI number alone.
    pub fn from_magnetic_database_with_hall(
        uni_number: usize,
        hall_number: usize,
    ) -> Result<Self, crate::SymError> {
        let uni_number =
            UniNumber::try_from(uni_number).map_err(|_| crate::SymError::SpacegroupSearchFailed)?;
        let hall_number = HallNumber::try_from(hall_number)
            .map_err(|_| crate::SymError::SpacegroupSearchFailed)?;
        Self::from_magnetic_database_with_numbers(uni_number, hall_number)
    }

    /// Look up magnetic operations for validated `(UNI, Hall)` identifiers.
    pub fn from_magnetic_database_with_numbers(
        uni_number: UniNumber,
        hall_number: HallNumber,
    ) -> Result<Self, crate::SymError> {
        let sym =
            crate::msg_database::get_spacegroup_operations(uni_number.get(), hall_number.get())
                .ok_or(crate::SymError::SpacegroupSearchFailed)?;
        let n = sym.len();
        let ops: Vec<SymmetryOp> = (0..n)
            .map(|i| SymmetryOp {
                rotation: sym.rot[i],
                translation: sym.trans[i],
                time_reversal: sym.timerev[i],
            })
            .collect();
        Ok(SymmetryOps { operations: ops })
    }
}

fn transform_vector(rotation: &Mat3, vector: Vec3, sign: f64) -> Vec3 {
    std::array::from_fn(|i| {
        sign * rotation[i]
            .iter()
            .zip(vector)
            .map(|(coefficient, component)| coefficient * component)
            .sum::<f64>()
    })
}

fn vector_close(actual: Vec3, expected: Vec3, tolerance: f64) -> bool {
    actual.into_iter().zip(expected).all(|(actual, expected)| {
        (actual - expected).abs() <= tolerance * actual.abs().max(expected.abs()).max(1.0)
    })
}

impl std::ops::Index<usize> for SymmetryOps {
    type Output = SymmetryOp;

    fn index(&self, index: usize) -> &Self::Output {
        &self.operations[index]
    }
}

impl SymmetryOps {
    /// Convenience: get symmetry operations for a space group number.
    ///
    /// Looks up the first Hall number for the SG and returns its operations.
    pub fn from_sg(sg: u8) -> Result<Self, crate::SymError> {
        let space_group =
            SpaceGroupNumber::new(sg).ok_or(crate::SymError::SpacegroupSearchFailed)?;
        Self::from_space_group_number(space_group)
    }

    /// Look up the first Hall setting for a validated space-group number.
    pub fn from_space_group_number(space_group: SpaceGroupNumber) -> Result<Self, crate::SymError> {
        let hall_number = find_hall_number_typed(space_group)?;
        Self::from_hall_number(hall_number)
    }
}

/// Find the first Hall number whose space group number matches `sg`.
pub fn find_hall_number(sg: u8) -> Result<usize, crate::SymError> {
    let space_group = SpaceGroupNumber::new(sg).ok_or(crate::SymError::SpacegroupSearchFailed)?;
    find_hall_number_typed(space_group).map(HallNumber::get)
}

/// Find the first Hall setting for a validated space-group number.
pub fn find_hall_number_typed(
    space_group: SpaceGroupNumber,
) -> Result<HallNumber, crate::SymError> {
    for hall in 1..=530 {
        let st = crate::spg_database::get_spacegroup_type(hall);
        if st.number == space_group.get() {
            return HallNumber::try_from(hall).map_err(|_| crate::SymError::SpacegroupSearchFailed);
        }
    }
    Err(crate::SymError::SpacegroupSearchFailed)
}

/// Find the first Hall number for a magnetic UNI number.
pub fn find_first_hall_for_uni(uni: usize) -> Result<usize, crate::SymError> {
    let uni = UniNumber::try_from(uni).map_err(|_| crate::SymError::SpacegroupSearchFailed)?;
    find_first_hall_for_uni_number(uni).map(HallNumber::get)
}

/// Find the first Hall setting for a validated UNI number.
pub fn find_first_hall_for_uni_number(uni: UniNumber) -> Result<HallNumber, crate::SymError> {
    for hall in 1..=530 {
        if let Some([lo, hi]) = crate::msg_database::get_uni_candidates(hall)
            && uni.get() >= lo
            && uni.get() <= hi
        {
            return HallNumber::try_from(hall).map_err(|_| crate::SymError::SpacegroupSearchFailed);
        }
    }
    Err(crate::SymError::SpacegroupSearchFailed)
}

/// Irreducible k-point mesh.
#[derive(Debug, Clone)]
pub struct IrMesh {
    /// Integer addresses; fractional coordinates are `(address + is_shift / 2) / mesh`.
    pub grid_addresses: Vec<[i32; 3]>,
    /// Full grid index → representative index in the same full grid.
    pub mapping_table: Vec<usize>,
    /// Number of irreducible points
    pub num_ir: usize,
}

impl IrMesh {
    fn from_reciprocal_actions(
        mesh: [i32; 3],
        is_shift: [i32; 3],
        total: usize,
        actions: &[Mat3I],
    ) -> Result<Self, SymError> {
        let mut grid_addresses = vec![[0; 3]; total];
        let mut mapping_table = vec![0; total];
        let num_ir = crate::kpoint::get_irreducible_reciprocal_mesh(
            &mut grid_addresses,
            &mut mapping_table,
            &mesh,
            &is_shift,
            actions,
        )?;
        Ok(Self {
            grid_addresses,
            mapping_table,
            num_ir,
        })
    }
}

// ── K-point mesh types ────────────────────────────────────────────────────────

/// Result of stabilized reciprocal mesh generation (with q-points).
#[derive(Debug, Clone)]
pub struct StabilizedMesh {
    /// Grid point addresses in fractional coordinates
    pub grid_addresses: Vec<[i32; 3]>,
    /// Full grid index → irreducible grid index mapping
    pub mapping_table: Vec<usize>,
    /// Number of irreducible points
    pub num_ir: usize,
}

/// Result of Brillouin-zone grid address relocation.
#[derive(Debug, Clone)]
pub struct BzMesh {
    /// Grid addresses relocated into first BZ
    pub grid_addresses: Vec<[i32; 3]>,
    /// Mapping table (unmapped entries = `usize::MAX`)
    pub bz_map: Vec<usize>,
    /// Number of BZ grid points
    pub num_bz: usize,
}

// ── K-point free functions ────────────────────────────────────────────────────

/// Convert a 3D grid address to a linear grid index.
///
/// # Examples
///
/// ```
/// use cryspglib::grid_point_from_address;
///
/// // Γ point is always index 0
/// let idx = grid_point_from_address([0, 0, 0], [4, 4, 4]).unwrap();
/// assert_eq!(idx, 0);
/// ```
pub fn grid_point_from_address(grid_address: [i32; 3], mesh: [i32; 3]) -> Result<usize, SymError> {
    let mut address_double = [0i32; 3];
    let is_shift = [0i32; 3];
    crate::kgrid::get_grid_address_double_mesh(
        &mut address_double,
        &grid_address,
        &mesh,
        &is_shift,
    )?;
    crate::kgrid::get_dense_grid_point_double_mesh(&address_double, &mesh)
}

/// Generate a stabilized irreducible reciprocal mesh for given q-points.
/// With nonempty `qpoints`, each image must match a supplied point modulo
/// integers with component errors `< 0.01 / sum(mesh)`. Returns [`SymError::InvalidInput`]
/// if the surviving actions do not form a nonempty unimodular group. With
/// empty `qpoints`, the caller is responsible for providing a complete group.
///
/// # Examples
///
/// ```
/// use cryspglib::{Crystal, stabilized_reciprocal_mesh};
///
/// // Get symmetry operations from a cubic crystal
/// let cry = Crystal::new(
///     [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
///     vec![[0.0, 0.0, 0.0]],
///     vec![14],
/// )?;
/// let ds = cry.analyze().symprec(1e-5).dataset().unwrap();
///
/// // 2x2x2 mesh, no q-point distortion
/// let sm = stabilized_reciprocal_mesh(
///     [2, 2, 2],
///     [0, 0, 0],
///     true,  // time-reversal symmetry
///     &ds.rotations,
///     &[[0.0, 0.0, 0.0]],  // q-points (Γ only)
/// ).unwrap();
/// assert!(sm.num_ir > 0);
/// assert!(sm.num_ir <= 8); // 8 total points in 2x2x2 mesh
/// # Ok::<(), cryspglib::SymError>(())
/// ```
pub fn stabilized_reciprocal_mesh(
    mesh: [i32; 3],
    is_shift: [i32; 3],
    is_time_reversal: bool,
    rotations: &[Mat3I],
    qpoints: &[[f64; 3]],
) -> Result<StabilizedMesh, SymError> {
    let total = crate::kgrid::validate_mesh(&mesh)?;
    crate::kgrid::validate_shift(&is_shift)?;
    let mut grid_address = vec![[0i32; 3]; total];
    let mut mapping_table = vec![0usize; total];
    let num_ir = crate::kpoint::get_stabilized_reciprocal_mesh(
        &mut grid_address,
        &mut mapping_table,
        &mesh,
        &is_shift,
        if is_time_reversal { 1 } else { 0 },
        rotations,
        qpoints,
    )?;
    Ok(StabilizedMesh {
        grid_addresses: grid_address,
        mapping_table,
        num_ir,
    })
}

/// Apply rotations to a grid address, returning rotated grid point indices.
///
/// # Examples
///
/// ```
/// use cryspglib::{SymmetryOps, dense_grid_points_by_rotations};
///
/// let ops = SymmetryOps::from_database(517).unwrap(); // Pm-3m
/// let rots: Vec<_> = ops.operations.iter().map(|op| op.rotation).collect();
///
/// let points = dense_grid_points_by_rotations(
///     [0, 0, 0],     // Γ point
///     &rots,
///     [4, 4, 4],
///     [0, 0, 0],
/// ).unwrap();
/// // All rotations of Γ point map to index 0
/// for p in &points {
///     assert_eq!(*p, 0);
/// }
/// ```
pub fn dense_grid_points_by_rotations(
    address_orig: [i32; 3],
    rot_reciprocal: &[Mat3I],
    mesh: [i32; 3],
    is_shift: [i32; 3],
) -> Result<Vec<usize>, SymError> {
    crate::kgrid::validate_mesh(&mesh)?;
    crate::kgrid::validate_shift(&is_shift)?;
    let mut rot_grid_points = vec![0usize; rot_reciprocal.len()];
    crate::kpoint::get_dense_grid_points_by_rotations(
        &mut rot_grid_points,
        &address_orig,
        rot_reciprocal,
        &mesh,
        &is_shift,
    )?;
    Ok(rot_grid_points)
}

/// Apply rotations to a grid address, returning BZ-mapped grid point indices.
///
/// # Examples
///
/// ```no_run
/// use cryspglib::{SymmetryOps, dense_bz_grid_points_by_rotations};
///
/// let ops = SymmetryOps::from_database(517).unwrap();
/// let rots: Vec<_> = ops.operations.iter().map(|op| op.rotation).collect();
/// // BZ map for 2x2x2 mesh (8 points → 64 double-mesh points)
/// let bz_map: Vec<usize> = (0..64).map(|i| i % 8).collect();
///
/// let points = dense_bz_grid_points_by_rotations(
///     [0, 0, 0],
///     &rots,
///     [2, 2, 2],
///     [0, 0, 0],
///     &bz_map,
/// ).unwrap();
/// assert_eq!(points.len(), rots.len());
/// ```
pub fn dense_bz_grid_points_by_rotations(
    address_orig: [i32; 3],
    rot_reciprocal: &[Mat3I],
    mesh: [i32; 3],
    is_shift: [i32; 3],
    bz_map: &[usize],
) -> Result<Vec<usize>, SymError> {
    crate::kgrid::validate_mesh(&mesh)?;
    crate::kgrid::validate_shift(&is_shift)?;
    let mut rot_grid_points = vec![0usize; rot_reciprocal.len()];
    crate::kpoint::get_dense_bz_grid_points_by_rotations(
        &mut rot_grid_points,
        &address_orig,
        rot_reciprocal,
        &mesh,
        &is_shift,
        bz_map,
    )?;
    Ok(rot_grid_points)
}

/// Relocate grid addresses into the first Brillouin zone.
///
/// # Examples
///
/// ```
/// use cryspglib::{Crystal, relocate_bz_grid_address};
///
/// // Γ-centered 2x2x2 mesh in a cubic lattice
/// let cry = Crystal::new(
///     [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
///     vec![[0.0, 0.0, 0.0]],
///     vec![14],
/// )?;
/// let ds = cry.analyze().symprec(1e-5).dataset().unwrap();
/// let im = cry.analyze().irreducible_mesh([2, 2, 2], [0, 0, 0], true).unwrap();
///
/// // Relocate all mesh addresses into the first BZ
/// let reciprocal_lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
/// let bz = relocate_bz_grid_address(
///     &im.grid_addresses,
///     [2, 2, 2],
///     &reciprocal_lattice,
///     [0, 0, 0],
/// ).unwrap();
/// assert!(bz.num_bz > 0);
/// # Ok::<(), cryspglib::SymError>(())
/// ```
pub fn relocate_bz_grid_address(
    grid_address: &[[i32; 3]],
    mesh: [i32; 3],
    rec_lattice: &Mat3,
    is_shift: [i32; 3],
) -> Result<BzMesh, SymError> {
    let total = crate::kgrid::validate_mesh(&mesh)?;
    crate::kgrid::validate_shift(&is_shift)?;
    let num_bz_map = total.checked_mul(8).ok_or(SymError::ArraySizeShortage)?;
    let mut bz_grid_address = vec![[0i32; 3]; num_bz_map];
    let mut bz_map = vec![0usize; num_bz_map];
    let num_bz = crate::kpoint::relocate_bz_grid_address(
        &mut bz_grid_address,
        &mut bz_map,
        grid_address,
        &mesh,
        rec_lattice,
        &is_shift,
    )?;
    Ok(BzMesh {
        grid_addresses: bz_grid_address,
        bz_map,
        num_bz,
    })
}

// ── Internal helpers ─────────────────────────────────────────────────────────

fn cell_to_crystal(cell: &Cell) -> Crystal {
    Crystal {
        lattice: cell.lattice,
        positions: cell.position.clone(),
        types: cell.types.clone(),
        moments: None,
        aperiodic_axis: cell.aperiodic_axis,
    }
}

fn get_dataset_inner(
    cell: &Cell,
    symprec: f64,
    angle_tolerance: f64,
    hall_number: i32,
) -> Result<SpaceGroup, SymError> {
    let container = determine_all(cell, hall_number, symprec, angle_tolerance)?;

    let spacegroup = container
        .spacegroup
        .as_ref()
        .ok_or(SymError::SpacegroupSearchFailed)?;
    let primitive = container
        .primitive
        .as_ref()
        .ok_or(SymError::SpacegroupSearchFailed)?;
    let exstr = container
        .exact_structure
        .as_ref()
        .ok_or(SymError::SpacegroupSearchFailed)?;

    let dataset = build_dataset(cell, primitive, spacegroup, exstr)
        .ok_or(SymError::SpacegroupSearchFailed)?;
    Ok(dataset)
}

fn build_dataset(
    cell: &Cell,
    primitive: &Primitive,
    spacegroup: &Spacegroup,
    exstr: &crate::refinement::ExactStructure,
) -> Option<SpaceGroup> {
    let n_atoms = cell.len();
    let n_operations = exstr.symmetry.len();

    let mut dataset = SpaceGroup {
        spacegroup_number: spacegroup.number,
        hall_number: spacegroup.hall_number,
        international_symbol: spacegroup.international_short.clone(),
        hall_symbol: spacegroup.hall_symbol.clone(),
        choice: spacegroup.choice.clone(),
        transformation_matrix: [[0.0; 3]; 3],
        origin_shift: spacegroup.origin_shift,
        n_operations,
        rotations: vec![[[0; 3]; 3]; n_operations],
        translations: vec![[0.0; 3]; n_operations],
        n_atoms,
        wyckoffs: vec![crate::WyckoffLetter::default(); n_atoms],
        site_symmetry_symbols: vec![String::new(); n_atoms],
        equivalent_atoms: vec![0; n_atoms],
        crystallographic_orbits: vec![0; n_atoms],
        mapping_to_primitive: vec![None; n_atoms],
        n_std_atoms: exstr.bravais.len(),
        std_lattice: exstr.bravais.lattice,
        std_positions: exstr.bravais.position.clone(),
        std_types: exstr.bravais.types.clone(),
        std_rotation_matrix: [[0.0; 3]; 3],
        std_mapping_to_primitive: vec![0; exstr.bravais.len()],
        primitive_lattice: [[0.0; 3]; 3],
        pointgroup_symbol: String::new(),
    };

    let inv_lat = crate::mathfunc::mat_inverse_matrix_d3(&spacegroup.bravais_lattice, 0.0).ok()?;
    dataset.transformation_matrix =
        crate::mathfunc::mat_multiply_matrix_d3(&inv_lat, &cell.lattice);

    for i in 0..n_operations {
        dataset.rotations[i] = exstr.symmetry.rot[i];
        dataset.translations[i] = exstr.symmetry.trans[i];
    }

    for i in 0..n_atoms {
        dataset.wyckoffs[i] = exstr.wyckoffs[i];
        dataset.site_symmetry_symbols[i] = exstr.site_symmetry_symbols[i].clone();
        dataset.equivalent_atoms[i] = exstr.equivalent_atoms[i];
        dataset.crystallographic_orbits[i] = exstr.crystallographic_orbits[i];
    }

    if let Some(prim_cell) = &primitive.cell {
        dataset.primitive_lattice = prim_cell.lattice;
    }
    for i in 0..n_atoms {
        dataset.mapping_to_primitive[i] = primitive.mapping_table[i];
    }

    for i in 0..dataset.n_std_atoms {
        dataset.std_mapping_to_primitive[i] = exstr.std_mapping_to_primitive[i];
    }
    dataset.std_rotation_matrix = exstr.rotation;

    let pointgroup = get_pointgroup(spacegroup.pointgroup_number).ok()?;
    dataset.pointgroup_symbol = pointgroup.symbol.to_string();

    Some(dataset)
}

fn standardize_primitive_inner(
    cell: &Cell,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Cell, SymError> {
    let dataset = get_dataset_inner(cell, symprec, angle_tolerance, 0)?;
    let centering = get_spacegroup_type(dataset.hall_number).centering;

    let mut bravais = Cell::new(dataset.n_std_atoms, TensorRank::NoSpin);
    bravais.lattice = dataset.std_lattice;
    for i in 0..dataset.n_std_atoms {
        bravais.types[i] = dataset.std_types[i];
        bravais.position[i] = dataset.std_positions[i];
    }

    let mut mapping_table = vec![0usize; bravais.len()];
    let identity: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let primitive = crate::spacegroup::transform_to_primitive(
        &mut mapping_table,
        &bravais,
        &identity,
        centering,
        symprec,
    )
    .ok_or(SymError::CellStandardizationFailed)?;

    for (i, &mapped) in mapping_table.iter().take(primitive.len()).enumerate() {
        if mapped != i {
            debug::warning_print(format_args!(
                "spglib: transform_to_primitive failed ({} != {})\n",
                mapped, i
            ));
            return Err(SymError::CellStandardizationFailed);
        }
    }
    Ok(primitive)
}

fn validate_primitive_mapping(
    mapping_table: &[usize],
    expected: &[Option<usize>],
) -> Result<(), SymError> {
    for (&mapped, &expected) in mapping_table.iter().zip(expected) {
        let Some(expected) = expected else {
            debug::warning_print(format_args!(
                "spglib: transform_to_primitive failed (missing mapping)\n"
            ));
            return Err(SymError::CellStandardizationFailed);
        };
        if mapped != expected {
            debug::warning_print(format_args!(
                "spglib: transform_to_primitive failed ({} != {})\n",
                mapped, expected
            ));
            return Err(SymError::CellStandardizationFailed);
        }
    }
    Ok(())
}

fn standardize_cell_inner(
    cell: &Cell,
    to_primitive: bool,
    no_idealize: bool,
    symprec: f64,
    angle_tolerance: f64,
) -> Result<Cell, SymError> {
    if to_primitive && !no_idealize {
        return standardize_primitive_inner(cell, symprec, angle_tolerance);
    }

    let dataset = get_dataset_inner(cell, symprec, angle_tolerance, 0)?;

    if to_primitive && no_idealize {
        // Use existing standardize logic with dataset
        let centering = get_spacegroup_type(dataset.hall_number).centering;
        let num_atom = cell.len();
        let mut work_cell = Cell::new(num_atom, TensorRank::NoSpin);
        work_cell.lattice = cell.lattice;
        for i in 0..num_atom {
            work_cell.types[i] = cell.types[i];
            work_cell.position[i] = cell.position[i];
        }
        let mut mapping_table = vec![0usize; num_atom];
        let primitive = crate::spacegroup::transform_to_primitive(
            &mut mapping_table,
            &work_cell,
            &dataset.transformation_matrix,
            centering,
            symprec,
        )
        .ok_or(SymError::CellStandardizationFailed)?;

        validate_primitive_mapping(&mapping_table, &dataset.mapping_to_primitive)?;
        Ok(primitive)
    } else if no_idealize {
        // no_idealize, not to_primitive
        let centering = get_spacegroup_type(dataset.hall_number).centering;
        let num_atom = cell.len();
        let mut work_cell = Cell::new(num_atom, TensorRank::NoSpin);
        work_cell.lattice = cell.lattice;
        for i in 0..num_atom {
            work_cell.types[i] = cell.types[i];
            work_cell.position[i] = cell.position[i];
        }
        let mut mapping_table = vec![0usize; num_atom];
        let primitive = crate::spacegroup::transform_to_primitive(
            &mut mapping_table,
            &work_cell,
            &dataset.transformation_matrix,
            centering,
            symprec,
        )
        .ok_or(SymError::CellStandardizationFailed)?;

        validate_primitive_mapping(&mapping_table, &dataset.mapping_to_primitive)?;
        if matches!(centering, Centering::Primitive) {
            return Ok(primitive);
        }
        crate::spacegroup::transform_from_primitive(&primitive, centering, symprec)
            .ok_or(SymError::CellStandardizationFailed)
    } else {
        // Standard refinement
        let n_std = dataset.n_std_atoms;
        let mut cc = Cell::new(n_std, TensorRank::NoSpin);
        cc.lattice = dataset.std_lattice;
        for i in 0..n_std {
            cc.types[i] = dataset.std_types[i];
            cc.position[i] = dataset.std_positions[i];
        }
        Ok(cc)
    }
}

#[cfg(test)]
mod ordinary_input_contract_tests {
    use super::*;

    fn cubic_lattice() -> Mat3 {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    }

    #[test]
    fn crystal_constructor_rejects_mismatched_lengths() {
        assert!(matches!(
            Crystal::new(cubic_lattice(), vec![[0.0; 3]], vec![14, 14]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            Crystal::new(cubic_lattice(), vec![[0.0; 3]], vec![14])
                .unwrap()
                .with_magnetic(vec![[0.0; 3]; 2]),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn layer_with_magnetic_moments_keeps_aperiodic_coordinate_unwrapped() {
        let crystal = Crystal::new(cubic_lattice(), vec![[0.1, 0.2, 1.3]], vec![14])
            .unwrap()
            .with_magnetic(vec![[0.0, 0.0, 1.0]])
            .unwrap()
            .with_layer(AperiodicAxis::Z);
        let cell = crystal.to_cell().unwrap();
        assert_eq!(cell.position[0][2], 1.3);
        assert!((cell.position[0][0] - 0.1).abs() < 1e-12);
        assert_eq!(cell.tensors, vec![0.0, 0.0, 1.0]);
    }

    #[test]
    fn symmetry_ops_from_parallel_rejects_mismatched_lengths() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let translation = [0.0; 3];
        assert!(matches!(
            SymmetryOps::from_parallel(&[identity], &[], &[false]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            SymmetryOps::from_parallel(&[identity], &[translation], &[]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            SymmetryOps::from_parallel_owned(vec![identity], vec![translation], vec![]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            SymmetryOps::from_parallel_owned(vec![identity; 2], vec![translation], vec![false; 2]),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn ordinary_analysis_rejects_empty_crystal_across_terminal_methods() {
        let empty = Crystal::new(cubic_lattice(), vec![], vec![]).unwrap();
        let analysis = empty.analyze();

        assert!(matches!(analysis.dataset(), Err(SymError::InvalidInput)));
        assert!(matches!(analysis.symmetry(), Err(SymError::InvalidInput)));
        assert!(matches!(
            analysis.primitive_cell(),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            analysis.standardize(true, false),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            analysis.hall_number(),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            analysis.international(),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            analysis.irreducible_mesh([2, 2, 2], [0, 0, 0], true),
            Err(SymError::InvalidInput)
        ));

        let empty_layer = Crystal::new(cubic_lattice(), vec![], vec![])
            .unwrap()
            .with_layer(AperiodicAxis::Z);
        assert!(matches!(
            empty_layer.analyze().dataset(),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn crystal_accessors_reflect_constructor_input() {
        let lattice = cubic_lattice();
        let crystal = Crystal::new(
            lattice,
            vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            vec![14, 14],
        )
        .unwrap()
        .with_magnetic(vec![[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]])
        .unwrap()
        .with_layer(AperiodicAxis::Z);

        assert_eq!(crystal.lattice(), lattice);
        assert_eq!(crystal.positions(), &[[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]);
        assert_eq!(crystal.types(), &[14, 14]);
        assert_eq!(
            crystal.moments(),
            Some(&[[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]][..])
        );
        assert_eq!(crystal.aperiodic_axis(), Some(AperiodicAxis::Z));
    }

    #[test]
    fn ordinary_analysis_valid_control_still_succeeds() {
        let crystal = Crystal::new(cubic_lattice(), vec![[0.0, 0.0, 0.0]], vec![14]).unwrap();
        let dataset = crystal.analyze().dataset().unwrap();
        assert_eq!(dataset.spacegroup_number, 221);
    }

    #[test]
    fn external_fields_filter_structural_operations_without_changing_dataset() {
        let crystal = Crystal::new(cubic_lattice(), vec![[0.0, 0.0, 0.0]], vec![14]).unwrap();
        let fields = ExternalFields {
            electric: Some([0.0, 0.0, 1.0]),
            magnetic: None,
        };
        let analysis = crystal.analyze().external_fields(fields);
        let dataset = analysis.dataset().unwrap();
        let effective = analysis.effective_symmetry().unwrap();
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];

        assert_eq!(dataset.spacegroup_number, 221);
        assert_eq!(dataset.n_operations, 48);
        let structural = dataset.symmetry_ops();
        assert_eq!(structural.len(), dataset.n_operations);
        for (i, op) in structural.iter().enumerate() {
            assert_eq!(op.rotation, dataset.rotations[i]);
            assert_eq!(op.translation, dataset.translations[i]);
            assert!(!op.time_reversal);
        }
        assert!(effective.len() < dataset.n_operations);
        assert!(
            !effective
                .iter()
                .any(|operation| operation.rotation == inversion)
        );
    }

    #[test]
    fn magnetic_field_is_axial_and_time_odd() {
        let inversion = SymmetryOp {
            rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
            translation: [0.0; 3],
            time_reversal: false,
        };
        let pure_time_reversal = SymmetryOp {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0.0; 3],
            time_reversal: true,
        };
        let fields = ExternalFields {
            electric: None,
            magnetic: Some([0.0, 0.0, 1.0]),
        };
        let effective = SymmetryOps {
            operations: vec![inversion, pure_time_reversal],
        }
        .preserving_fields(&cubic_lattice(), fields, 1e-10)
        .unwrap();

        assert_eq!(effective.len(), 1);
        assert!(!effective[0].time_reversal);
        assert_eq!(effective[0].rotation, inversion.rotation);
    }

    #[test]
    fn grey_extension_can_keep_combined_antiunitary_field_symmetries() {
        let ordinary = SymmetryOps {
            operations: vec![
                SymmetryOp {
                    rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                    translation: [0.0; 3],
                    time_reversal: false,
                },
                SymmetryOp {
                    rotation: [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
                    translation: [0.0; 3],
                    time_reversal: false,
                },
            ],
        };
        let fields = ExternalFields {
            electric: None,
            magnetic: Some([0.0, 0.0, 1.0]),
        };
        let effective = ordinary
            .grey_extension()
            .unwrap()
            .preserving_fields(&cubic_lattice(), fields, 1e-10)
            .unwrap();

        assert!(effective.iter().any(|operation| operation.time_reversal));
        assert!(!effective.iter().any(|operation| {
            operation.time_reversal && operation.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        }));
    }

    #[test]
    fn invalid_field_context_is_rejected() {
        let ops = SymmetryOps::default();
        assert!(matches!(
            ops.preserving_fields(
                &cubic_lattice(),
                ExternalFields {
                    electric: Some([f64::NAN, 0.0, 0.0]),
                    magnetic: None,
                },
                1e-10,
            ),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            ops.preserving_fields(&cubic_lattice(), ExternalFields::default(), 0.0),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn explicit_magnetic_database_setting_rejects_incompatible_hall() {
        let hall = find_first_hall_for_uni(1).unwrap();
        let implicit = SymmetryOps::from_magnetic_database(1).unwrap();
        let explicit = SymmetryOps::from_magnetic_database_with_hall(1, hall).unwrap();
        assert_eq!(implicit.len(), explicit.len());
        assert!(matches!(
            SymmetryOps::from_magnetic_database_with_hall(1, 530),
            Err(SymError::SpacegroupSearchFailed)
        ));
    }

    #[test]
    fn operation_mesh_uses_the_surviving_antiunitary_not_pure_time_reversal() {
        let fields = ExternalFields {
            electric: Some([1.0, 2.0, 0.0]),
            magnetic: Some([1.0, 0.0, 0.0]),
        };
        let effective = SymmetryOps::from_database(517)
            .unwrap()
            .grey_extension()
            .unwrap()
            .preserving_fields(&cubic_lattice(), fields, 1e-10)
            .unwrap();
        assert_eq!(effective.len(), 2);
        assert!(
            effective.iter().any(|op| {
                op.time_reversal && op.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, -1]]
            })
        );

        // The primed mirror sends (kx, ky, kz) to (-kx, -ky, kz), not to -k.
        let reduced = effective.irreducible_mesh([4, 3, 5], [1, 0, 1]).unwrap();
        assert_eq!(reduced.num_ir, 30);
        for (i, &representative) in reduced.mapping_table.iter().enumerate() {
            let (x, y, z) = (i % 4, i / 4 % 3, i / 12);
            let image = 3 - x + 4 * ((3 - y) % 3 + 3 * z);
            assert_eq!(representative, i.min(image));
        }
    }

    const HEXAGONAL_C3: [Mat3I; 3] = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, -1, 0], [1, -1, 0], [0, 0, 1]],
        [[-1, 1, 0], [-1, 0, 0], [0, 0, 1]],
    ];

    #[test]
    fn stabilized_mesh_rejects_a_tolerance_split_inverse_pair() {
        let reduce = |x| {
            stabilized_reciprocal_mesh([3, 3, 1], [0; 3], false, &HEXAGONAL_C3, &[[x, 0.0, 0.0]])
        };
        // The two nonidentity residuals are x and 2x, straddling the cutoff 0.01/7.
        assert!(matches!(reduce(0.001), Err(SymError::InvalidInput)));
        let all = reduce(0.0005).unwrap();
        assert_eq!(all.num_ir, 5);
        assert_eq!(all.mapping_table, [0, 1, 2, 2, 4, 1, 1, 2, 8]);
        let identity = reduce(0.01 / 7.0).unwrap();
        assert_eq!(identity.mapping_table, [0, 1, 2, 3, 4, 5, 6, 7, 8]);
    }

    #[test]
    fn stabilized_mesh_checks_only_the_actions_retained_by_nonempty_q() {
        let mesh = [3, 3, 1];
        let star = [[0.25, 0.0, 0.0], [0.0, 0.75, 0.0], [0.75, 0.25, 0.0]];
        let reduced = stabilized_reciprocal_mesh(mesh, [0; 3], true, &HEXAGONAL_C3, &star).unwrap();
        assert_eq!(reduced.mapping_table, [0, 1, 2, 2, 4, 1, 1, 2, 8]);

        let incomplete = &HEXAGONAL_C3[..2];
        let filtered =
            stabilized_reciprocal_mesh(mesh, [0; 3], false, incomplete, &star[..1]).unwrap();
        assert_eq!(filtered.num_ir, 9);
        assert!(stabilized_reciprocal_mesh(mesh, [0; 3], false, incomplete, &[]).is_ok());
        assert!(matches!(
            stabilized_reciprocal_mesh(mesh, [0; 3], false, &[], &star),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn operation_mesh_uses_dual_hexagonal_orbits() {
        let rotations = HEXAGONAL_C3;
        let ops = SymmetryOps::from_parallel(&rotations, &[[0.0; 3]; 3], &[false; 3]).unwrap();
        let mesh = [5, 5, 1];
        let reduced = ops.irreducible_mesh(mesh, [0; 3]).unwrap();
        assert_eq!(reduced.num_ir, 9);
        for (i, &representative) in reduced.mapping_table.iter().enumerate() {
            let (x, y) = (i % 5, i / 5);
            let t = (10 - x - y) % 5;
            assert_eq!(representative, i.min(t + 5 * x).min(y + 5 * t));
        }
        let grey = ops
            .grey_extension()
            .unwrap()
            .irreducible_mesh(mesh, [0; 3])
            .unwrap();
        assert_eq!(grey.num_ir, 5);
        for (result, tr) in [(reduced, false), (grey, true)] {
            let legacy = stabilized_reciprocal_mesh(mesh, [0; 3], tr, &rotations, &[]).unwrap();
            assert_eq!(result.grid_addresses, legacy.grid_addresses);
            assert_eq!(result.mapping_table, legacy.mapping_table);
            assert_eq!(result.num_ir, legacy.num_ir);
        }
    }

    #[test]
    fn operation_mesh_deduplicates_signed_actions_and_skips_off_grid_images() {
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let inversion = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
        let swap = [[0, 1, 0], [1, 0, 0], [0, 0, 1]];
        let negative_swap = [[0, -1, 0], [-1, 0, 0], [0, 0, -1]];
        let ops = SymmetryOps::from_parallel(
            &[swap, negative_swap, identity, inversion],
            &[[0.1, 0.2, 0.3]; 4],
            &[true, false, false, true],
        )
        .unwrap();
        assert_eq!(ops.mesh_actions().unwrap(), [negative_swap, identity]);
        let shifted = ops.irreducible_mesh([3, 3, 1], [1, 0, 0]).unwrap();
        assert_eq!(shifted.mapping_table, [0, 1, 2, 3, 4, 5, 6, 7, 8]);
        let uneven = ops.irreducible_mesh([4, 2, 1], [0; 3]).unwrap();
        assert_eq!(uneven.mapping_table, [0, 1, 2, 3, 2, 5, 6, 7]);
    }

    #[test]
    fn operation_mesh_reduces_wide_integer_images_before_narrowing() {
        let a = i32::MAX - 1;
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let involution = [[a, a + 1, 0], [1 - a, -a, 0], [0, 0, 1]];
        let ops = SymmetryOps::from_parallel(&[identity, involution], &[[0.0; 3]; 2], &[false; 2])
            .unwrap();
        let reduced = ops.irreducible_mesh([5, 5, 1], [0; 3]).unwrap();
        assert_eq!(reduced.num_ir, 15);
        // W² = I and a ≡ 1 (mod 5), hence W⁻ᵀ(x, y) ≡ (x, 2x - y).
        for (i, &representative) in reduced.mapping_table.iter().enumerate() {
            let (x, y) = (i % 5, i / 5);
            assert_eq!(representative, i.min(x + 5 * ((2 * x + 5 - y) % 5)));
        }
    }

    #[test]
    fn operation_mesh_rejects_invalid_or_incomplete_point_actions() {
        assert!(matches!(
            SymmetryOps::default().irreducible_mesh([1; 3], [0; 3]),
            Err(SymError::InvalidInput)
        ));
        let identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let unnegatable = [[1, i32::MIN, 0], [0, -1, 0], [0, 0, 1]];
        assert!(matches!(
            stabilized_reciprocal_mesh([1; 3], [0; 3], true, &[identity, unnegatable], &[]),
            Err(SymError::InvalidInput)
        ));
        for (rotation, primed) in [
            ([[0; 3]; 3], false),
            ([[0, -1, 0], [1, -1, 0], [0, 0, 1]], false),
            (unnegatable, true),
            ([[1, i32::MAX, 0], [0, 1, 0], [0, 0, 1]], false),
        ] {
            let ops =
                SymmetryOps::from_parallel(&[identity, rotation], &[[0.0; 3]; 2], &[false, primed])
                    .unwrap();
            assert!(matches!(
                ops.irreducible_mesh([1; 3], [0; 3]),
                Err(SymError::InvalidInput)
            ));
        }
    }

    #[test]
    fn mesh_apis_reject_invalid_meshes_and_shifts() {
        let identity = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
        let ops = SymmetryOps::from_parallel(&identity, &[[0.0; 3]], &[false]).unwrap();
        assert!(matches!(
            ops.irreducible_mesh([2; 3], [0, 0, 2]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            ops.irreducible_mesh([1_000_001, 1, 1], [0; 3]),
            Err(SymError::ArraySizeShortage)
        ));
        for mesh in [[0, 2, 2], [-1, 2, 2], [i32::MIN, 1, 1]] {
            assert!(matches!(
                ops.irreducible_mesh(mesh, [0; 3]),
                Err(SymError::InvalidInput)
            ));
            assert!(matches!(
                grid_point_from_address([0, 0, 0], mesh),
                Err(SymError::InvalidInput)
            ));
            assert!(matches!(
                stabilized_reciprocal_mesh(mesh, [0, 0, 0], true, &identity, &[]),
                Err(SymError::InvalidInput)
            ));
        }

        assert!(matches!(
            stabilized_reciprocal_mesh([2, 2, 2], [0, 0, 2], true, &identity, &[]),
            Err(SymError::InvalidInput)
        ));
        assert!(matches!(
            dense_grid_points_by_rotations([0, 0, 0], &identity, [2, 2, 2], [0, -1, 0],),
            Err(SymError::InvalidInput)
        ));
    }

    #[test]
    fn allocating_mesh_apis_reject_unsafe_sizes_and_short_buffers() {
        let identity = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
        assert!(matches!(
            stabilized_reciprocal_mesh([1291, 1291, 1291], [0, 0, 0], true, &identity, &[],),
            Err(SymError::ArraySizeShortage)
        ));
        assert!(matches!(
            dense_bz_grid_points_by_rotations([0, 0, 0], &identity, [2, 2, 2], [0, 0, 0], &[],),
            Err(SymError::ArraySizeShortage)
        ));
        assert!(matches!(
            relocate_bz_grid_address(&[], [2, 2, 2], &cubic_lattice(), [0, 0, 0],),
            Err(SymError::ArraySizeShortage)
        ));
    }

    #[test]
    fn mesh_valid_controls_keep_existing_results() {
        let identity = [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]];
        assert_eq!(grid_point_from_address([1, 2, 3], [4, 4, 4]).unwrap(), 57);
        assert_eq!(grid_point_from_address([-1, 0, 0], [4, 4, 4]).unwrap(), 3);
        assert_eq!(
            grid_point_from_address([i32::MIN, 0, 0], [4, 4, 4]).unwrap(),
            0
        );

        let points =
            dense_grid_points_by_rotations([0, 0, 0], &identity, [4, 4, 4], [0, 0, 0]).unwrap();
        assert_eq!(points, vec![0]);

        let stabilized =
            stabilized_reciprocal_mesh([2, 2, 2], [0, 0, 0], true, &identity, &[[0.0, 0.0, 0.0]])
                .unwrap();
        assert_eq!(stabilized.num_ir, 8);
        assert_eq!(stabilized.grid_addresses.len(), 8);
    }

    #[test]
    fn operation_kind_is_compact_and_composes_magnetically() {
        use std::mem::size_of;

        assert_eq!(size_of::<OperationKind>(), 1);
        assert_eq!(size_of::<Option<OperationKind>>(), 1);
        assert!(OperationKind::Unitary.is_unitary());
        assert!(OperationKind::Antiunitary.is_antiunitary());
        assert_eq!(
            OperationKind::Antiunitary.compose(OperationKind::Antiunitary),
            OperationKind::Unitary
        );
        assert_eq!(
            OperationKind::Unitary.compose(OperationKind::Antiunitary),
            OperationKind::Antiunitary
        );

        let operations = SymmetryOps::from_parallel_kinds(
            &[[[1, 0, 0], [0, 1, 0], [0, 0, 1]]],
            &[[0.0, 0.0, 0.0]],
            &[OperationKind::Antiunitary],
        )
        .unwrap();
        assert_eq!(operations.operations[0].kind(), OperationKind::Antiunitary);
    }

    #[test]
    fn typed_database_identifiers_match_integer_compatibility_entry_points() {
        let hall = HallNumber::try_from(517).unwrap();
        let uni = UniNumber::try_from(2).unwrap();
        let space_group = SpaceGroupNumber::try_from(221).unwrap();

        assert_eq!(
            SymmetryOps::from_hall_number(hall).unwrap().len(),
            SymmetryOps::from_database(517).unwrap().len()
        );
        assert_eq!(
            SymmetryOps::from_uni_number(uni).unwrap().len(),
            SymmetryOps::from_magnetic_database(2).unwrap().len()
        );
        assert_eq!(
            SymmetryOps::from_space_group_number(space_group)
                .unwrap()
                .len(),
            SymmetryOps::from_sg(221).unwrap().len()
        );
    }
}
