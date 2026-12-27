use super::{Coefficient, Element, Gamma, GammaError, Rep};
use crate::SpaceGroupNumber;
use crate::irrep::BoundEmbedding;
use crate::irrep::subduction::{Mat3R, SeitzTransform, SubgroupEmbedding, Vec3R};

/// The injective map H/L_H → G/L_G of a specific subgroup embedding.
pub struct Inclusion<'h, 'g> {
    parent: Gamma<'g>,
    child: Gamma<'h>,
    image: Vec<Element<'g>>,
    ordinal: usize,
    same_lattice: bool,
}

/// An inclusion with equal primitive translation lattices and a transversal of G/H.
pub struct SameLattice<'h, 'g> {
    parent: Gamma<'g>,
    representatives: Vec<Element<'g>>,
    factors: Vec<(usize, Element<'h>)>,
}

impl BoundEmbedding {
    /// Open parent and child Γ quotients with distinct identities, even for equal SG numbers.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, isotropy::IsotropyDirection::Label}};
    /// let db = SpaceGroupNumber::try_from(2)?.catalog(Cdml);
    /// let path = db.embedding("GM1-", Label("P1"))?;
    /// let answer = path.with_gamma(|g,h,i| {
    ///     let odd = g.rep("GM1-")?;
    ///     let one = h.trivial();
    ///     let down = i.restrict(&odd)?;
    ///     let up = i.same_lattice()?.induce(&one)?;
    ///     assert_eq!(g.hom_dim(&up, &odd)?, h.hom_dim(&one, &down)?);
    ///     up.content()
    /// })?;
    /// assert_eq!(answer.to_string(), "GM1+ ⊕ GM1-");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::BoundEmbedding;
    /// fn wrong_way(path: &BoundEmbedding) {
    ///     let _ = path.with_gamma(|_,h,i| i.restrict(&h.trivial())?.content());
    /// }
    /// ```
    /// ```compile_fail
    /// use cryspglib::irrep::BoundEmbedding;
    /// fn wrong_way(path: &BoundEmbedding) {
    ///     let _ = path.with_gamma(|g,_,i| i.same_lattice()?.induce(&g.trivial())?.content());
    /// }
    /// ```
    pub fn with_gamma<T>(
        &self,
        run: impl for<'g, 'h> FnOnce(Gamma<'g>, Gamma<'h>, Inclusion<'h, 'g>) -> Result<T, GammaError>,
    ) -> Result<T, GammaError> {
        self.catalog()
            .with_gamma(|g| g.with_subgroup(self, |h, i| run(g, h, i)))
    }
}

impl<'g, C: Coefficient> Gamma<'g, C> {
    /// Keep the current parent basis across several embeddings. Only the child gets a fresh brand.
    /// The child uses the embedding's label convention.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::{BoundEmbedding, Catalog};
    /// fn leak(c: Catalog, path: &BoundEmbedding) {
    ///     let _ = c.with_gamma(|g| {
    ///         let child = g.with_subgroup(path, |h,_| Ok(h.trivial()))?;
    ///         child.content()
    ///     });
    /// }
    /// ```
    pub fn with_subgroup<T>(
        self,
        path: &BoundEmbedding,
        run: impl for<'h> FnOnce(Gamma<'h, C>, Inclusion<'h, 'g>) -> Result<T, GammaError>,
    ) -> Result<T, GammaError> {
        let e = path.embedding();
        let invalid = || GammaError::InvalidInclusion {
            ordinal: e.ordinal(),
        };
        if path.catalog().group() != self.group() {
            return Err(invalid());
        }
        SpaceGroupNumber::new(e.subgroup_sg())
            .ok_or_else(invalid)?
            .catalog(path.catalog().convention())
            .with_gamma(|h| run(C::select(h)?, Inclusion::new(self.numerical(), h, e)?))
    }
}

impl<'h, 'g> Inclusion<'h, 'g> {
    fn new(parent: Gamma<'g>, child: Gamma<'h>, e: &SubgroupEmbedding) -> Result<Self, GammaError> {
        let ordinal = e.ordinal();
        let invalid = || GammaError::InvalidInclusion { ordinal };
        let shift = SeitzTransform::new(Mat3R::identity(), *e.child_shift());
        let transform = e.transform().compose(&shift)?;
        let mut image = Vec::with_capacity(child.elements().len());
        for x in child.elements() {
            let mapped = transform.map_operation(child.operation(x))?;
            if !e
                .representatives()
                .contains(&mapped.reduce(e.subgroup_lattice())?)
            {
                return Err(invalid());
            }
            let reduced = mapped.reduce(e.parent_lattice())?;
            let y = parent
                .elements()
                .find(|&y| *parent.operation(y) == reduced)
                .ok_or_else(invalid)?;
            if image.contains(&y) {
                return Err(invalid());
            }
            image.push(y);
        }
        for x in child.elements() {
            for y in child.elements() {
                if image[child.product(x, y).index]
                    != parent.product(image[x.index], image[y.index])
                {
                    return Err(invalid());
                }
            }
        }
        // The embedding has already checked L_H ⊆ L_G. Conventional determinants ignore centring.
        let mut same_lattice = true;
        for &row in e.parent_lattice().rows().rows() {
            if !e.subgroup_lattice().contains(&Vec3R::new(row))? {
                same_lattice = false;
                break;
            }
        }
        Ok(Self {
            parent,
            child,
            image,
            ordinal,
            same_lattice,
        })
    }

    /// Image of one child class in the parent quotient.
    pub fn embed(&self, x: Element<'h>) -> Element<'g> {
        self.image[x.index]
    }

    /// Pull back the parent matrices without changing their basis or decomposing them.
    pub fn restrict<C: Coefficient>(&self, parent: &Rep<'g, C>) -> Result<Rep<'h, C>, GammaError> {
        Rep::build(C::select(self.child)?, parent.dimension, |x, out| {
            out.copy_from_slice(parent.matrix(self.embed(x)));
            Ok(())
        })
    }

    /// Prove that space-group induction stays at Γ, then enumerate left cosets.
    ///
    /// ```compile_fail,E0599
    /// use cryspglib::irrep::BoundEmbedding;
    /// fn missing_proof(path: &BoundEmbedding) {
    ///     let _ = path.with_gamma(|_,h,i| i.induce(&h.trivial())?.content());
    /// }
    /// ```
    pub fn same_lattice(&self) -> Result<SameLattice<'h, 'g>, GammaError> {
        let ordinal = self.ordinal;
        if !self.same_lattice {
            return Err(GammaError::LatticeChanged { ordinal });
        }
        let mut representatives = Vec::new();
        let mut factors = vec![None; self.parent.elements().len()];
        for x in self.parent.elements() {
            if factors[x.index].is_some() {
                continue;
            }
            for h in self.child.elements() {
                let y = self.parent.product(x, self.embed(h));
                if factors[y.index]
                    .replace((representatives.len(), h))
                    .is_some()
                {
                    return Err(GammaError::InvalidInclusion { ordinal });
                }
            }
            representatives.push(x);
        }
        let factors = factors
            .into_iter()
            .collect::<Option<_>>()
            .ok_or(GammaError::InvalidInclusion { ordinal })?;
        Ok(SameLattice {
            parent: self.parent,
            representatives,
            factors,
        })
    }
}

impl<'h, 'g> SameLattice<'h, 'g> {
    /// Left coset representatives, in the order of the induced basis blocks.
    pub fn representatives(&self) -> &[Element<'g>] {
        &self.representatives
    }

    /// Unique factorization `x = r i(h)` into a chosen representative and a child class.
    pub fn factor(&self, x: Element<'g>) -> (Element<'g>, Element<'h>) {
        let (j, h) = self.factors[x.index];
        (self.representatives[j], h)
    }

    /// For `g r_j = r_k i(h)`, block `(k,j)` is the child matrix of `h`.
    pub fn induce<C: Coefficient>(&self, child: &Rep<'h, C>) -> Result<Rep<'g, C>, GammaError> {
        let d = child.dimension;
        let n = self.representatives.len() * d;
        Rep::build(C::select(self.parent)?, n, |g, out| {
            for (j, &r) in self.representatives.iter().enumerate() {
                let (k, h) = self.factors[self.parent.product(g, r).index];
                let block = child.matrix(h);
                for i in 0..d {
                    let start = (k * d + i) * n + j * d;
                    out[start..start + d].copy_from_slice(&block[i * d..(i + 1) * d]);
                }
            }
            Ok(())
        })
    }
}
